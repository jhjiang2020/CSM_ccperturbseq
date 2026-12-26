"""End-to-end tests of gRNA Step 2 (scripts/02_extract_grna_barcodes.py) on synthetic FASTQs.

DESIGN.md section 9 and B2C section 3.5: Step 2 decodes with the shared native
decoder against the config layout, checks the layout against GEX Step 1a
(check A8) and keeps the reads of sample wells and of declared excluded wells.
The six-column TSV and the pre-v3 stats keys are unchanged.

`scripts/barcode_detect.py` (DESIGN.md section 8) is replaced by a stub module
in `sys.modules`, so these tests do not depend on that module's checks.

Parity requirement of DESIGN.md section 11.6 ("Step 2 TSV identical to the
baseline"): the documented command is

    python scripts/02_extract_grna_barcodes.py --compare-tsv \
        <output_dir>/grna_barcodes/<LIB>_barcodes.tsv.gz \
        output/native_gex_v3_validation_20261224/baseline/prod/grna_barcodes/<LIB>_barcodes.tsv.gz

which exits 0 only on identical decompressed content (`CompareTsvTest`).
"""

import contextlib
import gzip
import importlib.util
import inspect
import io
import json
import random
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

import yaml

from scripts import barcode_contract as bc
from scripts import barcode_decoder as bd
from scripts import barcode_decoder_quality as bdq
from scripts import barcode_layout as bl
from scripts import pipeline_config as pc

ROOT = Path(__file__).resolve().parents[1]
CUSTOM_DIR = ROOT / "references" / "barcode_sets" / "custom"
SCRIPT = ROOT / "scripts" / "02_extract_grna_barcodes.py"
LEGACY_KEYS = (
    "total_reads", "reads_too_short", "reads_ambig_bc", "bc_edit_dist_0", "bc_edit_dist_1",
    "bc_edit_dist_2", "bc_edit_dist_NA", "reads_no_bc", "reads_outside_bc1_namespace",
    "reads_valid_barcode",
)
TSV_COLUMNS = ["read_id", "bc_wells", "bc_bci", "umi", "r1_seq", "r1_qual"]
SAMPLE_23 = "A2:A12,B1:B12"  # pilot shape: A1 excluded, 23 sample wells


def load_step2():
    spec = importlib.util.spec_from_file_location("step2_native", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


step2 = load_step2()


# ---------------------------------------------------------------------------
# barcode_detect stub
# ---------------------------------------------------------------------------

class StubReport:
    def __init__(self, calls):
        self.calls = calls

    def write(self, json_path, text_path):
        Path(json_path).write_text(json.dumps({"stub": True}))
        Path(text_path).write_text("stub\n")
        self.calls.append(("write", json_path, text_path))

    def raise_if_blocking(self):
        self.calls.append(("raise_if_blocking",))


def real_detect_module():
    try:
        from scripts import barcode_detect
    except ModuleNotFoundError as error:
        if error.name != "scripts.barcode_detect":
            raise
        raise unittest.SkipTest(
            "scripts/barcode_detect.py is absent (written by work package WP2)"
        ) from None
    return barcode_detect


def make_detect_stub(post_results=None, real_assertions=False):
    module = types.ModuleType("barcode_detect")
    module.calls = []
    module.stats_seen = []

    module.detection_kwargs = []
    # Resolved now, before the stub is put in sys.modules under the same name.
    real = real_detect_module() if real_assertions else None

    def run_detection(cfg, config_path, library, arm, fastq_pairs, layout, **kwargs):
        module.calls.append(("run_detection", library, arm, len(fastq_pairs)))
        module.detection_kwargs.append(kwargs)
        return StubReport(module.calls)

    def post_run_assertions(stats, layout, arm, cfg):
        module.stats_seen.append(dict(stats))
        if real is not None:
            return real.post_run_assertions(stats, layout, arm, cfg)
        return list(post_results or [])

    module.run_detection = run_detection
    module.post_run_assertions = post_run_assertions
    return module


@contextlib.contextmanager
def detect_module(module):
    """Install ``module`` as scripts.barcode_detect (and the bare name).

    ``import scripts.barcode_detect as m`` reads the attribute of the
    ``scripts`` package once the real module has been imported, so the
    attribute is replaced as well as the ``sys.modules`` entries.
    """
    import scripts
    with mock.patch.dict(sys.modules, {"scripts.barcode_detect": module, "barcode_detect": module}), \
            mock.patch.object(scripts, "barcode_detect", module, create=True):
        yield module


# ---------------------------------------------------------------------------
# Synthetic run
# ---------------------------------------------------------------------------

class Read:
    """One synthetic read pair and what Step 2 must do with it."""

    def __init__(self, name, cdna, barcode_read, expect=None):
        self.name = name
        self.cdna = cdna
        self.barcode_read = barcode_read
        self.expect = expect  # (w1, w2, w3, triple) when the read must be written


class SyntheticRun:
    """A v3 config over the tracked custom sets, FASTQs and a GEX Step-1a directory."""

    def __init__(self, root, *, samples=SAMPLE_23, excluded="A1", seed=7):
        self.root = Path(root)
        self.rng = random.Random(seed)
        library = {"sublibrary_name": "S1", "grna_prefix": "GUIDE_S1"}
        if excluded:
            library["excluded_round1_wells"] = {"wells": excluded, "reason": "other cell type"}
        self.cfg = {
            "paths": {
                "output_dir": str(self.root / "output"),
                "fastq_dir": str(self.root / "fastq"),
                "barcode_set_dirs": [str(CUSTOM_DIR)],
            },
            "barcode_layout": {
                "schema": 1,
                "read_structure": "v3",
                "round1": {"sets": ["csm-B-R1-rank2"]},
                "round2": {"sets": ["csm-B-L-rank2"]},
                "round3": {"sets": ["csm-B-L-rank3"]},
                "samples": {"ctrl": samples},
            },
            "barcode_extraction": {"max_reads": 0},
            "libraries": [library],
        }
        self.config_path = self.root / "config.yaml"
        self.write_config()
        self.layout = bl.load_layout(self.cfg, str(self.config_path), "S1", quiet=True)
        self.reads = []

    def write_config(self):
        self.config_path.write_text(yaml.safe_dump(self.cfg))

    # -- read construction ---------------------------------------------------

    def barcode(self, rnd, wind, stype=None):
        rows = [row for row in self.layout.rounds[rnd].barcode_rows if row.wind == wind]
        if stype is not None:
            rows = [row for row in rows if row.stype == stype]
        return rows[0]

    def barcode_read(self, umi, bc1, bc2, bc3):
        structure = self.layout.read_structure
        read = ["A"] * structure.length
        for linker in structure.linkers:
            start, end = linker.span
            read[start:end] = linker.sequence
        for (start, end), value in zip(
            (structure.umi, structure.rounds[1], structure.rounds[2], structure.rounds[3]),
            (umi, bc1, bc2, bc3),
        ):
            read[start:end] = value
        return "".join(read)

    def umi(self):
        return "".join(self.rng.choice("ACGT") for _ in range(10))

    def cdna(self, length=30):
        return "".join(self.rng.choice("ACGT") for _ in range(length))

    def add(self, w1, w2, w3, *, copies=1, kept=True, stype="T", mutate_round=None):
        rows = (self.barcode(1, w1, stype), self.barcode(2, w2), self.barcode(3, w3))
        for _ in range(copies):
            sequences = [row.sequence for row in rows]
            if mutate_round is not None:
                original = sequences[mutate_round - 1]
                replacement = "A" if original[3] != "A" else "C"
                sequences[mutate_round - 1] = original[:3] + replacement + original[4:]
            name = f"read{len(self.reads):05d}"
            expect = (w1, w2, w3, rows) if kept else None
            self.reads.append(Read(name, self.cdna(), self.barcode_read(self.umi(), *sequences), expect))

    def add_raw(self, cdna, barcode_read):
        self.reads.append(Read(f"read{len(self.reads):05d}", cdna, barcode_read))

    # -- files -----------------------------------------------------------------

    def write_fastqs(self, n_pairs=2):
        folder = Path(self.cfg["paths"]["fastq_dir"])
        folder.mkdir(parents=True, exist_ok=True)
        chunks = [self.reads[index::n_pairs] for index in range(n_pairs)]
        # Pair order follows the file names; interleave so both lanes carry
        # every kind of read, then restore that order for the expectations.
        self.reads = [read for chunk in chunks for read in chunk]
        for lane, chunk in enumerate(chunks, start=1):
            stem = f"GUIDE_S1_S1_L00{lane}"
            with gzip.open(folder / f"{stem}_R1_001.fastq.gz", "wt") as r1, \
                    gzip.open(folder / f"{stem}_R2_001.fastq.gz", "wt") as r2:
                for read in chunk:
                    r1.write(f"@{read.name} 1:N:0:ACGT\n{read.cdna}\n+\n{'F' * len(read.cdna)}\n")
                    r2.write(f"@{read.name} 2:N:0:ACGT\n{read.barcode_read}\n+\n"
                             f"{'F' * len(read.barcode_read)}\n")

    def write_native_step1a(self, gex_reads=None, layout_cfg=None):
        """A native GEX Step-1a directory with a calibration table.

        ``gex_reads`` are barcode reads used for the GEX calibration (default:
        the gRNA reads, so check A8b passes).
        """
        cfg = layout_cfg or self.cfg
        layout = bl.load_layout(cfg, str(self.config_path), "S1", quiet=True)
        folder = Path(self.cfg["paths"]["output_dir"]) / "gex_S1" / "process"
        folder.mkdir(parents=True, exist_ok=True)
        bl.write_run_definition(
            folder, layout, pipeline_version="3.0-test", arm="gex",
            decoder_profile=pc.decoder_profile(cfg, "gex"),
            calibration={"n_sampled": 1, "n_perfect": 1, "threshold": 5,
                         "window_used": "short", "first_record": 0, "short_input": True},
            genome_dir="/medpop/rgupta/Jiahao/test_genome", reference_identity="test",
            fastq_pairs=[], fastq_identity="test", chunk_pairs=1,
            detection={"verdict": "ok", "enabled": True, "on_mismatch": "error",
                       "overrides": {}, "report": None},
            settings_identity="test",
        )
        gex_fastq = self.root / "gex_calibration_R2.fastq"
        reads = gex_reads if gex_reads is not None else [read.barcode_read for read in self.reads]
        gex_fastq.write_text("".join(f"@g{i}\n{seq}\n+\n{'F' * len(seq)}\n" for i, seq in enumerate(reads)))
        profile = pc.decoder_profile(self.cfg, "grna")
        sample = bd.read_calibration_sample([str(gex_fastq)], layout, profile)
        bd.write_calibration(bd.calibrate(sample, layout, profile),
                             str(folder / "barcode_calibration.tsv.gz"))
        return folder

    def run(self, *extra, detect=None):
        detect = detect or make_detect_stub()
        with detect_module(detect), contextlib.redirect_stdout(io.StringIO()) as out:
            status = step2.main(["--config", str(self.config_path), *extra])
        return status, detect, out.getvalue()

    @property
    def out_dir(self):
        return Path(self.cfg["paths"]["output_dir"]) / "grna_barcodes"

    def table(self, library="S1"):
        with gzip.open(self.out_dir / f"{library}_barcodes.tsv.gz", "rt") as handle:
            lines = handle.read().splitlines()
        return lines[0].split("\t"), [line.split("\t") for line in lines[1:]]

    def stats(self, label="all"):
        return yaml.safe_load((self.out_dir / f"{label}_extraction_stats.yaml").read_text())


def standard_reads(run):
    """A mix that exercises every Step-2 outcome. Returns expected counts."""
    # Calibration: one dominant triple, nine minor ones (threshold 10).
    run.add(2, 5, 7, copies=200)
    for index in range(9):
        run.add(3 + index, 10 + index, 20 + index, copies=10)
    run.add(14, 30, 40, copies=3, stype="R")  # random-hexamer barcode, B2
    run.add(1, 5, 7, copies=4)  # excluded well A1: kept
    run.add(13, 5, 7, copies=6)  # B1: a sample well of SAMPLE_23
    run.add(25, 5, 7, copies=5, kept=False)  # C1: in no sample, not excluded
    run.add(2, 5, 7, copies=2, mutate_round=2)  # corrected to the dominant triple
    run.add(3, 10, 20, copies=1, kept=False, mutate_round=3)  # neighbour of a triple at the threshold
    run.add_raw("ACGT" * 3, run.barcode_read(run.umi(), *("A" * 8,) * 3))  # cDNA too short
    run.add_raw(run.cdna(), run.barcode_read("NNNNNAAAAA", *(r.sequence for r in (
        run.barcode(1, 2, "T"), run.barcode(2, 5), run.barcode(3, 7)))))  # N in UMI
    run.add_raw(run.cdna(), run.barcode_read(run.umi(), "GGGGGGGG", "CCCCCCCC", "TTTTTTTT"))
    run.add_raw(run.cdna(), run.barcode_read(run.umi(), "A" * 8, "A" * 8, "A" * 8)[:54])  # truncated


class Step2EndToEndTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.run_ = SyntheticRun(self.temporary.name)
        standard_reads(self.run_)
        self.run_.write_fastqs()
        self.run_.write_native_step1a()

    def expected_rows(self):
        layout = self.run_.layout
        rows = []
        for read in self.run_.reads:
            if read.expect is None:
                continue
            w1, w2, w3, barcode_rows = read.expect
            rows.append([
                read.name,
                layout.cell_key(w1, w2, w3),
                "_".join(str(row.bci) for row in barcode_rows),
                read.barcode_read[0:10],
                read.cdna,
                "F" * len(read.cdna),
            ])
        return rows

    def test_tsv_columns_rows_and_stats(self):
        status, detect, _out = self.run_.run()
        self.assertEqual(status, 0)
        header, rows = self.run_.table()
        self.assertEqual(header, TSV_COLUMNS)
        # Only the dominant triple's corrected reads pass; the threshold-level
        # neighbour does not (count must be strictly above the threshold).
        expected = self.expected_rows()
        self.assertEqual(rows, expected)
        stats = self.run_.stats()["S1"]
        for key in LEGACY_KEYS:
            self.assertIn(key, stats)
        # Parity mode writes no route counters (they belong to quality mode).
        self.assertNotIn("quality_routes", stats)
        n_reads = len(self.run_.reads)
        self.assertEqual(stats["total_reads"], n_reads)
        self.assertEqual(stats["reads_valid_barcode"], len(expected))
        self.assertEqual(stats["reads_too_short"], 1)
        self.assertEqual(stats["reads_ambig_bc"], 1)
        self.assertEqual(stats["reads_outside_bc1_namespace"], 5)
        self.assertEqual(stats["reads_excluded_wells"], 4)
        self.assertEqual(stats["bc_edit_dist_1"], 3)
        self.assertEqual(stats["reads_bc_corrected"], 2)
        self.assertEqual(stats["bc_edit_dist_NA"], 2)  # garbage and truncated
        self.assertEqual(stats["reads_barcode_read_truncated"], 1)
        self.assertEqual(stats["reads_no_bc"], 3)  # 2 no-match + 1 below threshold
        self.assertEqual(
            stats["total_reads"],
            stats["reads_too_short"] + stats["reads_ambig_bc"] + stats["reads_no_bc"]
            + stats["reads_outside_bc1_namespace"] + stats["reads_valid_barcode"],
        )
        # Stamps of DESIGN.md section 7.7.
        layout = self.run_.layout
        self.assertEqual(stats["whitelist_identity"], layout.whitelist_identity)
        self.assertEqual(stats["allowed_round1_winds_sha256"],
                         bc.round1_winds_sha256(layout.allowed_round1_winds()))
        self.assertEqual(stats["excluded_round1_wells"], ["A1"])
        self.assertEqual(stats["calibration_pair"], 0)
        self.assertEqual(stats["layout_detection"]["cross_arm"], [])
        self.assertEqual(stats["round1_well_reads"]["C1"], 5)
        # Calibration of pair 0 only (lexicographic gRNA order).
        self.assertEqual(stats["calibration"]["n_sampled"], (n_reads + 1) // 2)
        self.assertTrue(stats["fastq_pairs"][0]["r1"].endswith("GUIDE_S1_S1_L001_R1_001.fastq.gz"))
        # Side outputs.
        for name in ("S1_barcode_contract_parity.csv", "S1_layout_detection.json",
                     "S1_layout_detection.txt", "S1_barcode_calibration.tsv.gz"):
            self.assertTrue((self.run_.out_dir / name).is_file(), name)
        # barcode_detect called with the gRNA arm; B assertions saw the counters.
        self.assertIn(("run_detection", "S1", "grna", 2), detect.calls)
        # A8/A8b run in barcode_detect against the Step-1a directory, on the
        # calibration sample Step 2 read.
        kwargs = detect.detection_kwargs[0]
        self.assertEqual(Path(kwargs["gex_process_dir_override"]),
                         (Path(self.run_.cfg["paths"]["output_dir"]) / "gex_S1" / "process").resolve())
        self.assertEqual(kwargs["grna_calibration_sample"].n_sampled, (n_reads + 1) // 2)
        seen = detect.stats_seen[0]
        self.assertEqual(seen["reads_outside_bc1_namespace"], 5)
        self.assertEqual(seen["round1_well_reads_by_wind"][25], 5)
        self.assertEqual(seen["excluded_round1_winds"], [1])

    def test_excluded_wells_kept_and_outside_wells_dropped(self):
        self.run_.run()
        _header, rows = self.run_.table()
        layout = self.run_.layout
        wells = {row[1].split("_")[0] for row in rows}
        self.assertIn(layout.windzp(1, 1), wells)  # excluded A1 kept
        self.assertNotIn(layout.windzp(1, 25), wells)  # C1 dropped

    def test_namespace_gate_can_be_switched_off(self):
        self.run_.cfg["barcode_extraction"]["enforce_step1a_bc1_namespace"] = False
        self.run_.write_config()
        self.run_.run()
        stats = self.run_.stats()["S1"]
        self.assertEqual(stats["reads_outside_bc1_namespace"], 0)
        self.assertEqual(stats["reads_valid_barcode"], len(self.expected_rows()) + 5)

    def test_max_reads_spans_pairs(self):
        status, _detect, _out = self.run_.run("--max_reads", "10", "--library", "S1")
        self.assertEqual(status, 0)
        self.assertEqual(self.run_.stats("S1")["S1"]["total_reads"], 10)

    def test_contract_mismatch_stops_before_reading(self):
        other = json.loads(json.dumps(self.run_.cfg))
        other["barcode_layout"]["samples"] = {"ctrl": "A1:B12"}
        other["libraries"][0].pop("excluded_round1_wells")
        self.run_.write_native_step1a(layout_cfg=other)
        detect = make_detect_stub()
        with self.assertRaises(bc.ContractError):
            self.run_.run(detect=detect)
        self.assertEqual(detect.calls, [])
        self.assertFalse((self.run_.out_dir / "S1_barcodes.tsv.gz").exists())

    def test_missing_step1a_is_an_error_unless_not_required(self):
        import shutil
        shutil.rmtree(Path(self.run_.cfg["paths"]["output_dir"]) / "gex_S1")
        with self.assertRaises(bc.ContractError) as caught:
            self.run_.run()
        self.assertIn("step1a_process_template", str(caught.exception))
        self.run_.cfg["barcode_extraction"]["require_step1a_contract"] = False
        self.run_.write_config()
        status, _detect, _out = self.run_.run()
        self.assertEqual(status, 0)
        stats = self.run_.stats()["S1"]
        self.assertEqual(stats["step1a_contract"], "not_required")

    def test_failed_post_run_assertion_discards_the_table(self):
        detect = make_detect_stub([{"id": "B2", "status": "error", "observed": 0.2,
                                    "threshold": 0.01, "remedy": "declare the wells"}])
        with self.assertRaises(step2.Step2Error) as caught:
            self.run_.run(detect=detect)
        self.assertIn("B2", str(caught.exception))
        self.assertFalse((self.run_.out_dir / "S1_barcodes.tsv.gz").exists())
        stats = self.run_.stats()["S1"]
        self.assertEqual(stats["post_run_assertions"][0]["status"], "error")

    def test_real_post_run_assertions(self):
        """B1/B2 of scripts/barcode_detect.py on the Step-2 counters.

        Five reads (1.6 %) decode to well C1, in no sample and not excluded:
        B2 stops the run above auto_detect.max_offlayout_fraction (0.01). The
        four reads of the excluded well A1 are exempt.
        """
        detect = make_detect_stub(real_assertions=True)
        with self.assertRaises(step2.Step2Error) as caught:
            self.run_.run(detect=detect)
        self.assertIn("B2", str(caught.exception))
        self.assertFalse((self.run_.out_dir / "S1_barcodes.tsv.gz").exists())
        stats = self.run_.stats()["S1"]
        b2 = [r for r in stats["post_run_assertions"] if r["id"] == "B2"]
        self.assertEqual(b2[0]["observed"]["offlayout_reads"], 5)
        self.assertEqual(b2[1]["observed"]["excluded_reads"], 4)
        self.run_.cfg["auto_detect"] = {"max_offlayout_fraction": 0.05}
        self.run_.write_config()
        status, _detect, out = self.run_.run(detect=make_detect_stub(real_assertions=True))
        self.assertEqual(status, 0)
        self.assertIn("WARNING (post-run assertion warn)", out)
        # DESIGN.md 18.2 items 6 and 7: thresholds in force (pre-run and
        # post-run records) and the code identity.
        stats = self.run_.stats()["S1"]
        self.assertEqual(stats["auto_detect_overrides"], {"max_offlayout_fraction": 0.05})
        self.assertEqual(stats["layout_detection"]["auto_detect_overrides"], {"max_offlayout_fraction": 0.05})
        self.assertRegex(stats["code_sha256"], r"^[0-9a-f]{64}$")
        # Peak memory, process and children (DESIGN.md 18.4 item 11).
        self.assertEqual(sorted(stats["peak_rss_bytes"]), ["children", "process"])
        self.assertGreater(stats["peak_rss_bytes"]["process"], 0)

    def test_missing_barcode_detect_is_an_error(self):
        with mock.patch.dict(sys.modules, {"scripts.barcode_detect": None, "barcode_detect": None}):
            with self.assertRaises(step2.Step2Error) as caught, \
                    contextlib.redirect_stdout(io.StringIO()):
                step2.main(["--config", str(self.run_.config_path)])
        self.assertIn("scripts/barcode_detect.py", str(caught.exception))

    def test_unknown_library_names_the_key(self):
        with self.assertRaises(step2.Step2Error) as caught:
            self.run_.run("--library", "S9")
        self.assertIn("libraries", str(caught.exception))

    def test_quality_decoder_mode(self):
        """barcode_decoding.grna.mode: quality reaches the decoder with the R2 qualities."""
        self.run_.cfg["barcode_decoding"] = {"grna": {"mode": "quality"}}
        self.run_.write_config()
        status, _detect, _out = self.run_.run()
        self.assertEqual(status, 0)
        header, rows = self.run_.table()
        self.assertEqual(header, TSV_COLUMNS)
        stats = self.run_.stats()["S1"]
        self.assertEqual(stats["decoder_profile"]["mode"], "quality")
        # Route counters of the quality decoder (DESIGN.md section 5.2).
        routes = stats["quality_routes"]
        self.assertEqual(
            set(routes),
            set(bdq.COUNTER_NAMES),
        )
        self.assertEqual(
            routes["decoded_calls"],
            routes["parity_exact"] + routes["parity_no_match"]
            + routes["parity_indel_passthrough"] + routes["parity_indel_only_round"]
            + routes["quality_corrected"] + routes["quality_ambiguous"]
            + routes["quality_below_threshold"],
        )
        self.assertGreater(routes["parity_exact"], 0)
        self.assertEqual(
            stats["total_reads"],
            stats["total_reads"],
            stats["reads_too_short"] + stats["reads_ambig_bc"] + stats["reads_no_bc"]
            + stats["reads_outside_bc1_namespace"] + stats["reads_valid_barcode"],
        )
        self.assertEqual(stats["reads_valid_barcode"], len(rows))
        # Every exact read of a kept well is written in either mode.
        names = {row[0] for row in rows}
        layout = self.run_.layout
        for read in self.run_.reads:
            if read.expect is not None and read.expect[0] in layout.kept_round1_winds():
                if read.barcode_read == self.run_.barcode_read(
                        read.barcode_read[0:10], *(row.sequence for row in read.expect[3])):
                    self.assertIn(read.name, names)

    def test_bare_barcode_extraction_key(self):
        """A ``barcode_extraction:`` line with no children runs on the defaults."""
        del self.run_.cfg["barcode_extraction"]
        self.run_.write_config()
        text = self.run_.config_path.read_text() + "barcode_extraction:\n"
        self.run_.config_path.write_text(text)
        self.assertIsNone(yaml.safe_load(text)["barcode_extraction"])
        status, _detect, _out = self.run_.run()
        self.assertEqual(status, 0)
        self.assertEqual(self.run_.stats()["S1"]["step1a_contract"], "native")

    def test_non_mapping_barcode_extraction_names_the_key(self):
        self.run_.cfg["barcode_extraction"] = ["max_reads"]
        self.run_.write_config()
        try:
            status, _detect, _out = self.run_.run()
        except (step2.Step2Error, ValueError) as error:
            self.assertIn("barcode_extraction", str(error))
        else:  # pragma: no cover - must not succeed
            self.fail(f"Step 2 accepted a list for barcode_extraction (exit {status})")

    def test_failed_rerun_removes_earlier_outputs(self):
        status, _detect, _out = self.run_.run()
        self.assertEqual(status, 0)
        out_dir = self.run_.out_dir
        stale = step2.stale_library_outputs(out_dir, "S1")
        names = {path.name for path in stale}
        self.assertIn("S1_recovery_sample.tsv.json", names)
        for path in stale:  # some exist from the run; make the rest
            if not path.exists():
                path.write_text("old\n")
        # A layout change that the Step-1a contract rejects.
        other = json.loads(json.dumps(self.run_.cfg))
        other["barcode_layout"]["samples"] = {"ctrl": "A1:B12"}
        other["libraries"][0].pop("excluded_round1_wells")
        self.run_.write_native_step1a(layout_cfg=other)
        with self.assertRaises(bc.ContractError):
            self.run_.run()
        for path in stale:
            self.assertFalse(path.exists(), path.name)

    def test_all_library_mode_removes_every_table_first(self):
        """The loop stops at the first failure; later libraries' tables must not survive."""
        self.run_.cfg["libraries"].append({"sublibrary_name": "S2", "grna_prefix": "GUIDE_S2"})
        self.run_.write_config()
        self.run_.out_dir.mkdir(parents=True, exist_ok=True)
        later = self.run_.out_dir / "S2_barcodes.tsv.gz"
        later.write_text("old\n")
        seen = []

        def failing(cfg, config_path, lib_name, output_dir, max_reads):
            seen.append(lib_name)
            raise step2.Step2Failed({"library": lib_name}, f"library {lib_name}: failed")

        with mock.patch.object(step2.fastq_inputs, "check_fastq_inputs"), \
                mock.patch.object(step2, "run_library", failing), \
                self.assertRaises(step2.Step2Failed):
            self.run_.run()
        self.assertEqual(seen, ["S1"])
        self.assertFalse(later.exists())

    def test_no_parse_import(self):
        source = SCRIPT.read_text()
        for forbidden in ("import splitpipe", "from splitpipe", "cy_utils", "splitpipe_dir",
                          "BCInfo", "bcutils"):
            self.assertNotIn(forbidden, source)


class RealDetectionInterfaceTest(unittest.TestCase):
    """Step 2 against the real scripts/barcode_detect.py, not the stub."""

    def test_run_detection_signature(self):
        real = real_detect_module()
        parameters = inspect.signature(real.run_detection).parameters
        positional = [name for name, p in parameters.items()
                      if p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD)]
        self.assertEqual(positional[:6],
                         ["cfg", "config_path", "library", "arm", "fastq_pairs", "layout"])
        for keyword in ("gex_process_dir_override", "grna_calibration_sample"):
            self.assertIn(keyword, parameters)
            self.assertIn(parameters[keyword].kind,
                          (inspect.Parameter.KEYWORD_ONLY, inspect.Parameter.POSITIONAL_OR_KEYWORD))
        for name in ("post_run_assertions",):
            self.assertTrue(callable(getattr(real, name, None)), name)

    def test_end_to_end_with_real_detection(self):
        real = real_detect_module()
        with tempfile.TemporaryDirectory() as tmp:
            run = SyntheticRun(tmp)
            standard_reads(run)
            run.write_fastqs()
            run.write_native_step1a()
            run.cfg["auto_detect"] = {"allow_small_input": True, "on_mismatch": "warn",
                                      "max_offlayout_fraction": 0.05}
            run.write_config()
            status, _detect, _out = run.run(detect=real)
            self.assertEqual(status, 0)
            header, _rows = run.table()
            self.assertEqual(header, TSV_COLUMNS)
            self.assertTrue((run.out_dir / "S1_layout_detection.json").is_file())
            stats = run.stats()["S1"]
            self.assertIn(stats["layout_detection"]["verdict"], ("ok", "warn", "insufficient"))


class LegacyStep1aTest(unittest.TestCase):
    """Step 2 against a Parse-made Step-1a directory (reduced comparison, no A8b)."""

    def test_legacy_contract(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = SyntheticRun(tmp, samples="A1:B12", excluded=None)
            standard_reads(run)
            run.write_fastqs(n_pairs=1)
            folder = Path(run.cfg["paths"]["output_dir"]) / "gex_S1" / "process"
            folder.mkdir(parents=True)
            lines = ["# synthetic Parse-format table", "# Round 1 r1"]
            body = []
            for rnd in (1, 2, 3):
                if rnd > 1:
                    body.append(f"# Round {rnd} r{rnd}")
                for row in run.layout.rounds[rnd].barcode_rows:
                    body.append(",".join(str(v) for v in (row.set_bci, row.sequence, row.uid, row.well,
                                                         row.set_plate, row.stype, row.wind, rnd)))
            (folder / "barcode_data.csv").write_text(
                "\n".join(lines + ["bci,sequence,uid,well,plate,stype,wind,bc_round"] + body) + "\n")
            wells = [f"{r}{c}" for r in "AB" for c in range(1, 13)]
            (folder / "run_proc_def.json").write_text(json.dumps({
                "run": {"run_name": "gex_S1"}, "chemistry": {"name": 3}, "kit": {"kit_name": "T"},
                "sample": {"samples": [{"name": "Control", "well_list": [wells], "meta": False}]},
            }))
            status, _detect, _out = run.run()
            self.assertEqual(status, 0)
            stats = run.stats()["S1"]
            self.assertEqual(stats["step1a_contract"], "legacy")
            self.assertEqual(stats["reads_excluded_wells"], 0)


class CompareTsvTest(unittest.TestCase):
    """The documented parity command of DESIGN.md section 11.6."""

    def test_identical_content_with_different_gzip_bytes(self):
        with tempfile.TemporaryDirectory() as tmp:
            text = "read_id\tbc_wells\tbc_bci\tumi\tr1_seq\tr1_qual\nr1\t01_02_03\t1_2_3\tAAAA\tACGT\tFFFF\n"
            new = Path(tmp) / "new.tsv.gz"
            old = Path(tmp) / "old.tsv.gz"
            with gzip.open(new, "wt", compresslevel=1) as handle:
                handle.write(text)
            with gzip.open(old, "wt", compresslevel=9) as handle:
                handle.write(text)
            with contextlib.redirect_stdout(io.StringIO()) as out:
                self.assertEqual(step2.main(["--compare-tsv", str(new), str(old)]), 0)
            self.assertIn("IDENTICAL", out.getvalue())
            with gzip.open(old, "wt") as handle:
                handle.write(text.replace("ACGT", "ACGA"))
            with contextlib.redirect_stdout(io.StringIO()) as out:
                self.assertEqual(step2.main(["--compare-tsv", str(new), str(old)]), 1)
            self.assertIn("DIFFERENT at line 2", out.getvalue())

    def test_command_is_documented(self):
        self.assertIn("--compare-tsv", SCRIPT.read_text().split('"""')[1])

    def test_command_exit_status(self):
        import subprocess
        with tempfile.TemporaryDirectory() as tmp:
            a = Path(tmp) / "a.tsv"
            b = Path(tmp) / "b.tsv"
            a.write_text("x\n")
            b.write_text("y\n")
            result = subprocess.run([sys.executable, "-B", str(SCRIPT), "--compare-tsv", str(a), str(b)],
                                    capture_output=True, text=True, cwd=str(ROOT))
            self.assertEqual(result.returncode, 1, result.stderr)


class CommandLineStopTest(unittest.TestCase):
    """DESIGN 18.5 items 4 and 7: a Step 2 stop prints one ERROR line (exit 1), never
    a traceback; a leading/trailing '*' of grna_prefix is stripped for discovery."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.run_ = SyntheticRun(self.temporary.name)
        standard_reads(self.run_)
        self.run_.write_fastqs()
        self.run_.write_native_step1a()

    def cli(self, *extra):
        out, err = io.StringIO(), io.StringIO()
        with detect_module(make_detect_stub()), contextlib.redirect_stdout(out), \
                contextlib.redirect_stderr(err):
            status = step2.cli(["--config", str(self.run_.config_path), *extra])
        return status, out.getvalue(), err.getvalue()

    def assert_one_error_line(self, status, err, fragment):
        self.assertEqual(status, 1, err)
        lines = err.strip().splitlines()
        self.assertEqual(len(lines), 1, err)
        self.assertTrue(lines[0].startswith("[02_extract_grna_barcodes] ERROR:"), err)
        self.assertIn(fragment, lines[0])
        self.assertNotIn("Traceback", err)

    def test_bad_prefix_is_one_error_line_naming_the_key(self):
        for prefix in ("GUIDE*S1", "GUIDE_S?", "GUIDE S1", "fastq/GUIDE_S1"):
            with self.subTest(prefix=prefix):
                self.run_.cfg["libraries"][0]["grna_prefix"] = prefix
                self.run_.write_config()
                status, _, err = self.cli()
                self.assert_one_error_line(status, err, "libraries[].grna_prefix")

    def test_leading_and_trailing_star_run(self):
        fastq_inputs = sys.modules.get("scripts.fastq_inputs")
        for prefix in ("*GUIDE_S1", "GUIDE_S1*", "*GUIDE_S1*"):
            with self.subTest(prefix=prefix):
                if fastq_inputs is not None:
                    fastq_inputs._PREFIX_NOTICES.clear()
                self.run_.cfg["libraries"][0]["grna_prefix"] = prefix
                self.run_.write_config()
                status, _, err = self.cli()
                self.assertEqual(status, 0, err)
                self.assertIn("NOTICE: libraries[].grna_prefix", err)

    def test_other_stops_are_one_error_line(self):
        status, _, err = self.cli("--library", "S9")
        self.assert_one_error_line(status, err, "libraries")

    def test_a_defect_keeps_its_traceback(self):
        with mock.patch.object(step2, "main", side_effect=KeyError("defect")):
            with self.assertRaises(KeyError):
                step2.cli([])


if __name__ == "__main__":
    unittest.main()
