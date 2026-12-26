"""Focused tests for Step-1a/Step-2 barcode parity and rejection replay.

The whitelists come from synthetic barcode layouts (tracked custom barcode sets
under references/barcode_sets/custom); nothing here needs Parse. The replica
decoder tests keep their fixed expected numbers from the Parse-era version.
"""

import gzip
import json
import random
import tempfile
import unittest
from collections import Counter
from pathlib import Path

import pandas as pd
import yaml

from scripts import barcode_contract as bc
from scripts import barcode_layout as bl
from scripts import barcode_rejection_qc as qc
from scripts import pipeline_config as pc
from scripts.barcode_rejection_qc import (
    AuditWhitelist,
    _assert_public_privacy,
    _policy_acceptance,
    classify_native_read,
    make_policy_corrector,
    parse_windows,
    read_r2_windows,
)

ROOT = Path(__file__).resolve().parents[1]
CUSTOM_DIR = ROOT / "references" / "barcode_sets" / "custom"
STOCK_DIR = ROOT / "references" / "barcode_sets" / "stock"
V3_AMPLICON = "NNNNNNNNNN33333333ATGAGGGGTCAG22222222TCCAACCACCTC11111111"
V2_AMPLICON = (
    "NNNNNNNNNN33333333GTGGCCGATGTTTCGCATCGGCGTACGACT22222222"
    "ATCCACGTGCTTGAGACTGTGG11111111"
)


def synthetic_contract():
    """A six-nucleotide whitelist with a linker-free read structure."""
    rows = [
        (1, "AAAAAA", 1, "01", "A1"),
        (1, "AAAACC", 2, "02", "A2"),
        (1, "CCCCCC", 25, "25", "C1"),
        (2, "GGGGGG", 1, "01", "A1"),
        (2, "TTTTTT", 2, "02", "A2"),
        (3, "ACACAC", 1, "01", "A1"),
        (3, "TGTGTG", 2, "02", "A2"),
    ]
    frame = pd.DataFrame(rows, columns=["bc_round", "sequence", "bci", "wind", "well"])
    return AuditWhitelist(
        library="L1",
        kit="WT",
        chemistry=3,
        barcode_table=frame,
        sample_wells=("A1", "A2"),
        allowed_bc1_winds=frozenset({1, 2}),
        amplicon_sequence="NN333333222222111111",
        barcode_spans=((0, 2), (14, 20), (8, 14), (2, 8)),
        artifact_sha256="digest",
    )


def make_read(bc1="AAAAAA", bc2="GGGGGG", bc3="ACACAC"):
    return "AA" + bc3 + bc2 + bc1


def make_config(root, *, samples=None, excluded=None, round3="csm-B-L-rank3"):
    """A v3 config with one library S1 over the tracked custom sets."""
    library = {"sublibrary_name": "S1", "gex_prefix": "GEX_S1", "grna_prefix": "GUIDE_S1"}
    if excluded:
        library["excluded_round1_wells"] = {"wells": excluded, "reason": "other cell type"}
    return {
        "paths": {
            "output_dir": str(Path(root) / "output"),
            "fastq_dir": str(Path(root) / "fastq"),
            "barcode_set_dirs": [str(CUSTOM_DIR)],
        },
        "barcode_layout": {
            "schema": 1,
            "read_structure": "v3",
            "round1": {"sets": ["csm-B-R1-rank2"]},
            "round2": {"sets": ["csm-B-L-rank2"]},
            "round3": {"sets": [round3]},
            "samples": samples or {"ctrl": "A1:B12"},
        },
        "libraries": [library],
    }


def load(cfg, library="S1"):
    return bl.load_layout(cfg, None, library, quiet=True)


def write_native_step1a(cfg, library="S1"):
    """A native Step-1a process directory made from ``cfg`` (run definition only)."""
    layout = load(cfg, library)
    folder = Path(cfg["paths"]["output_dir"]) / f"gex_{library}" / "process"
    folder.mkdir(parents=True, exist_ok=True)
    bl.write_run_definition(
        folder,
        layout,
        pipeline_version="3.0-test",
        arm="gex",
        decoder_profile=pc.decoder_profile(cfg, "gex"),
        calibration={
            "n_sampled": 1, "n_perfect": 1, "threshold": 5,
            "window_used": "short", "first_record": 0, "short_input": True,
        },
        genome_dir="/medpop/rgupta/Jiahao/test_genome",
        reference_identity="test",
        fastq_pairs=[],
        fastq_identity="test",
        chunk_pairs=1,
        detection={"verdict": "ok", "enabled": True, "on_mismatch": "error",
                   "overrides": {}, "report": None},
        settings_identity="test",
    )
    bl.write_barcode_data_csv(folder, layout)
    return folder, layout


class BarcodeRejectionTest(unittest.TestCase):
    def setUp(self):
        self.contract = synthetic_contract()
        self.calibration = Counter(
            {
                ("AAAAAA", "GGGGGG", "ACACAC"): 20,
                ("AAAACC", "GGGGGG", "ACACAC"): 20,
            }
            | {(f"dummy{index}", "dummy", "dummy"): 1 for index in range(10)}
        )
        self.native = make_policy_corrector(
            self.contract, maximum_edits=1, calibration_counts=self.calibration
        )
        self.diagnostic = make_policy_corrector(
            self.contract, maximum_edits=2, calibration_counts=self.calibration
        )

    def category(self, sequence):
        return classify_native_read(
            sequence,
            self.native,
            native_maximum_edits=1,
            allowed_bc1_winds=self.contract.allowed_bc1_winds,
            diagnostic_corrector=self.diagnostic,
        )["category"]

    def test_exclusive_rejection_categories(self):
        self.assertEqual(self.category(make_read()), "valid_native")
        self.assertEqual(self.category("AAAA"), "too_short")
        self.assertEqual(self.category(make_read(bc2="GGNGGG")), "ambiguous_bases")
        self.assertEqual(
            self.category(make_read(bc2="AGCTAG")), "no_whitelist_neighbor_d2"
        )
        self.assertEqual(
            self.category(make_read(bc1="AAAAAC")), "ambiguous_nearest_whitelist"
        )
        self.assertEqual(
            self.category(make_read(bc2="GGGGAA")),
            "unique_only_beyond_native_distance",
        )
        self.assertEqual(
            self.category(make_read(bc1="CCCCCC", bc2="GGGGGA")),
            "unsupported_corrected_combination",
        )
        self.assertEqual(
            self.category(make_read(bc1="CCCCCC")), "outside_allowed_bc1_namespace"
        )

    def test_namespace_accepts_integer_and_padded_well_indices(self):
        self.assertTrue(qc.in_bc1_namespace("01", {1, 2}))
        self.assertTrue(qc.in_bc1_namespace(2, {1, 2}))
        self.assertTrue(qc.in_bc1_namespace("001", {1}))
        self.assertFalse(qc.in_bc1_namespace("25", {1, 2}))

    def test_policy_acceptance_is_monotone_by_edit_distance(self):
        reads = [make_read(), make_read(bc2="GGGGGA"), make_read(bc2="GGGGAA")]
        accepted = []
        for maximum in (0, 1, 2):
            corrector = make_policy_corrector(self.contract, maximum, self.calibration)
            accepted.append(
                sum(
                    _policy_acceptance(
                        sequence, corrector, self.contract.allowed_bc1_winds
                    )[1]
                    for sequence in reads
                )
            )
        self.assertEqual(accepted, sorted(accepted))
        self.assertEqual(accepted, [1, 2, 3])

    def test_calibration_transfer_changes_corrected_combination_support(self):
        supported = make_policy_corrector(self.contract, 1, self.calibration)
        unrelated_calibration = Counter(
            {
                ("AAAACC", "TTTTTT", "TGTGTG"): 20,
                ("CCCCCC", "TTTTTT", "TGTGTG"): 20,
            }
            | {(f"unrelated{index}", "dummy", "dummy"): 1 for index in range(10)}
        )
        unsupported = make_policy_corrector(self.contract, 1, unrelated_calibration)
        corrected_read = make_read(bc2="GGGGGA")
        self.assertTrue(supported.call(corrected_read).valid)
        self.assertFalse(unsupported.call(corrected_read).valid)

    def test_published_schema_rejects_identifiers(self):
        _assert_public_privacy(pd.DataFrame({"category": ["valid"]}), "safe")
        with self.assertRaisesRegex(AssertionError, "forbidden"):
            _assert_public_privacy(pd.DataFrame({"read_id": ["read1"]}), "unsafe")


class LayoutWhitelistTest(unittest.TestCase):
    """The audit whitelist is built from a barcode layout, not from Parse."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)

    def test_amplicon_of_the_presets_is_parse_notation(self):
        self.assertEqual(
            qc.layout_amplicon(type("L", (), {"read_structure": bl.READ_STRUCTURE_PRESETS["v3"]})),
            V3_AMPLICON,
        )
        self.assertEqual(
            qc.layout_amplicon(type("L", (), {"read_structure": bl.READ_STRUCTURE_PRESETS["v2"]})),
            V2_AMPLICON,
        )

    def test_audit_whitelist_of_a_custom_layout(self):
        layout = load(make_config(self.root, samples={"ctrl": "A2:A12,B1:B12"}, excluded="A1"))
        whitelist = qc.audit_whitelist(layout, kit="k", chemistry="c")
        table = whitelist.barcode_table
        self.assertEqual(
            {rnd: int((table["bc_round"] == rnd).sum()) for rnd in (1, 2, 3)},
            {1: 192, 2: 96, 3: 96},
        )
        self.assertEqual(set(table["stype"][table["bc_round"] == 1]), {"T", "R"})
        self.assertEqual(set(table["stype"][table["bc_round"] > 1]), {"L"})
        self.assertEqual(len(whitelist.sample_wells), 23)
        self.assertNotIn("A1", whitelist.sample_wells)
        # The kept namespace holds the sample wells and the excluded well.
        self.assertEqual(whitelist.allowed_bc1_winds, frozenset(range(1, 25)))
        self.assertEqual(whitelist.artifact_sha256, layout.whitelist_identity)
        self.assertEqual(whitelist.amplicon_sequence, V3_AMPLICON)
        self.assertEqual(whitelist.barcode_spans, ((0, 10), (50, 58), (30, 38), (10, 18)))
        # The replica decoder accepts the table as it is.
        corrector = make_policy_corrector(whitelist, 2, {})
        self.assertEqual(len(corrector.sequences_by_round[1]), 192)

    def test_labels_of_a_barcode_layout_config(self):
        cfg = make_config(self.root)
        layout = load(cfg)
        self.assertEqual(qc.layout_labels(cfg, None, layout), ("barcode_layout", "v3"))
        self.assertIsNone(qc.legacy_sample_well_spec(cfg))

    @unittest.skipUnless(
        (STOCK_DIR / "parse-n141_R1_v3_8.tsv").exists(),
        "stock barcode sets not imported (scripts/import_stock_barcode_sets.py)",
    )
    def test_labels_of_a_legacy_kit_config(self):
        cfg = {
            "paths": {"output_dir": str(self.root / "output"), "fastq_dir": str(self.root)},
            "splitpipe": {"kit": "WT", "chemistry": "v3", "sample_wells": "A1-B12"},
            "libraries": [{"sublibrary_name": "C1", "gex_prefix": "C1", "sample_name": "Control"}],
        }
        layout = qc.config_layout(cfg, None, "C1")
        self.assertEqual(qc.layout_labels(cfg, None, layout), ("WT", 3))
        self.assertEqual(qc.legacy_sample_well_spec(cfg), "A1-B12")
        whitelist = qc.audit_whitelist(layout)
        self.assertEqual(len(whitelist.sample_wells), 24)
        self.assertEqual(whitelist.amplicon_sequence, V3_AMPLICON)

    @unittest.skipUnless(
        (STOCK_DIR / "parse-n141_R1_v3_8.tsv").exists(),
        "stock barcode sets not imported (scripts/import_stock_barcode_sets.py)",
    )
    def test_well_spec_of_a_legacy_library_with_an_excluded_well(self):
        """An excluded well inside A1-B12 makes the spec the explicit list."""
        cfg = {
            "paths": {"output_dir": str(self.root / "output"), "fastq_dir": str(self.root)},
            "splitpipe": {"kit": "WT", "chemistry": "v3", "sample_wells": "A1-B12"},
            "libraries": [
                {
                    "sublibrary_name": "C1",
                    "gex_prefix": "C1",
                    "sample_name": "Control",
                    "excluded_round1_wells": {"wells": "A1", "reason": "other cell type"},
                },
                {"sublibrary_name": "C2", "gex_prefix": "C2", "sample_name": "Control"},
            ],
        }
        explicit = qc.legacy_sample_well_spec(cfg, None, "C1")
        self.assertNotEqual(explicit, "A1-B12")
        wells = explicit.split(",")
        self.assertEqual(len(wells), 23)
        self.assertNotIn("A1", wells)
        self.assertEqual(wells[0], "A2")
        self.assertEqual(wells[-1], "B12")
        # It is the sample the layout holds for the library.
        layout = qc.config_layout(cfg, None, "C1")
        self.assertEqual(len(qc.audit_whitelist(layout).sample_wells), 23)
        # The library without exclusions keeps the configured text.
        self.assertEqual(qc.legacy_sample_well_spec(cfg, None, "C2"), "A1-B12")
        # Without a library the libraries disagree: no single text.
        self.assertIsNone(qc.legacy_sample_well_spec(cfg))
        # One library with the exclusion: unambiguous without a name.
        single = {**cfg, "libraries": cfg["libraries"][:1]}
        self.assertEqual(qc.legacy_sample_well_spec(single), explicit)
        # An excluded well outside the sample range leaves the text unchanged.
        outside = {
            **cfg,
            "libraries": [
                {**cfg["libraries"][0], "excluded_round1_wells": {"wells": "H12", "reason": "x"}}
            ],
        }
        self.assertEqual(qc.legacy_sample_well_spec(outside, None, "C1"), "A1-B12")
        with self.assertRaises(KeyError):
            qc.legacy_sample_well_spec(cfg, None, "C9")


class AuditLibraryTest(unittest.TestCase):
    """End to end on synthetic reads: native Step-1a directory, config layout."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)

    def _reads(self, layout, n, rng):
        round1 = [s for s, row in layout.rounds[1].by_sequence.items() if row.wind <= 24]
        round2 = list(layout.rounds[2].by_sequence)
        round3 = list(layout.rounds[3].by_sequence)
        linkers = {linker.span[0]: linker.sequence for linker in layout.read_structure.linkers}
        reads = []
        for index in range(n):
            umi = "".join(rng.choice("ACGT") for _ in range(10))
            bc1, bc2, bc3 = rng.choice(round1[:4]), rng.choice(round2[:3]), rng.choice(round3[:3])
            if index % 5 == 4:
                bc2 = ("A" if bc2[0] != "A" else "C") + bc2[1:]  # one substitution
            reads.append(umi + bc3 + linkers[18] + bc2 + linkers[38] + bc1)
        return reads

    def _write_fastq(self, path, sequences):
        with gzip.open(path, "wt") as handle:
            for index, sequence in enumerate(sequences):
                handle.write(f"@r{index}\n{sequence}\n+\n{'I' * len(sequence)}\n")

    def test_audit_library_writes_every_product(self):
        cfg = make_config(self.root)
        config_path = self.root / "config.yaml"
        config_path.write_text(yaml.safe_dump(cfg))
        _folder, layout = write_native_step1a(cfg)
        rng = random.Random(7)
        fastq = self.root / "fastq"
        fastq.mkdir()
        for prefix in ("GEX_S1", "GUIDE_S1"):
            reads = self._reads(layout, 60, rng)
            self._write_fastq(fastq / f"{prefix}_L001_R2_001.fastq.gz", reads)
            self._write_fastq(fastq / f"{prefix}_L001_R1_001.fastq.gz", ["ACGT" * 15] * 60)
        output = Path(cfg["paths"]["output_dir"])
        pd.DataFrame(
            {"statistic": ["number_of_reads", "reads_valid_barcode"], "value": [100, 80]}
        ).to_csv(output / "gex_S1" / "process" / "pre_align_stats.csv", index=False)
        (output / "grna_barcodes").mkdir(parents=True)
        (output / "grna_barcodes" / "S1_extraction_stats.yaml").write_text(
            yaml.safe_dump({"S1": {"total_reads": 100, "reads_valid_barcode": 90}})
        )
        work = self.root / "work"
        task_dir = qc.audit_library(
            config_path, output, work, "S1", windows=((0, 20), (30, 60))
        )
        parity = pd.read_csv(task_dir / "barcode_contract_parity.csv")
        self.assertEqual(list(parity.columns), list(bc.LAYOUT_PARITY_COLUMNS))
        self.assertTrue(parity["sequence_mapping_match"].all())
        self.assertEqual(set(parity["contract_stage"]), {"pilot_step2_runtime"})
        summary = pd.read_csv(task_dir / "barcode_rejection_summary.csv")
        self.assertEqual(int(summary["read_count"].sum()), 100)  # 2 arms x 50 records
        self.assertIn("valid_native", set(summary["category"]))
        policy = pd.read_csv(task_dir / "barcode_policy_grid.csv")
        self.assertEqual(set(policy["whitelist_source"]), {"Step1a", "Step2_runtime"})
        wells = pd.read_csv(task_dir / "barcode_well_balance.csv", dtype={"bc1_wind": str})
        self.assertTrue(wells["in_allowed_namespace"].all())
        manifest = json.loads((task_dir / "manifest.json").read_text())
        self.assertEqual(manifest["contract_sha256"], layout.whitelist_identity)
        self.assertEqual(manifest["allowed_bc1_winds"], 24)
        for name in qc.FAILURE_ORDER[:1]:
            self.assertIn(name, set(summary["category"]))


class BarcodeWindowTest(unittest.TestCase):
    def test_windows_are_deterministic(self):
        self.assertEqual(parse_windows("0:2,4:6"), ((0, 2), (4, 6)))
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "r2.fastq.gz"
            with gzip.open(path, "wt") as handle:
                for index in range(6):
                    handle.write(f"@read{index}\nAAAA{index % 4}\n+\nIIIII\n")
            first = read_r2_windows([path], ((0, 2), (4, 6)))
            second = read_r2_windows([path], ((0, 2), (4, 6)))
            self.assertEqual(first, second)
            self.assertEqual([row[0] for row in first], ["0:2", "0:2", "4:6", "4:6"])

    def test_r2_paths_come_from_the_fastq_resolver(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            cfg = make_config(root)
            fastq = root / "fastq"
            fastq.mkdir()
            for name in ("GEX_S1_L001_R1_001.fastq.gz", "GEX_S1_L001_R2_001.fastq.gz"):
                (fastq / name).write_bytes(b"")
            paths = qc.resolve_r2_paths(cfg, "S1", "GEX")
            self.assertEqual([path.name for path in paths], ["GEX_S1_L001_R2_001.fastq.gz"])
            with self.assertRaises(ValueError):
                qc.resolve_r2_paths(cfg, "S1", "other")


if __name__ == "__main__":
    unittest.main()
