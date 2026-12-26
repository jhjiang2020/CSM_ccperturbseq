"""Tests of scripts/gex_preprocess.py (DESIGN.md section 6; B2C section 3.5).

Run from the repository root:
    PYTHONDONTWRITEBYTECODE=1 python3 -B -m unittest discover -s tests -p test_gex_preprocess.py

Synthetic read pairs are built on the tracked custom barcode sets
(references/barcode_sets/custom) through the real layout loader, so every
decode outcome, gate, statistic, the completion file, restarts, excluded
wells, the decontamination hook and determinism across worker counts are
exercised end to end on the workstation.
"""

import ast
import contextlib
import gzip
import importlib.util
import io
import json
import os
import random
import re
import signal
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import yaml

from scripts import barcode_decoder as bd
from scripts import barcode_detect
from scripts import barcode_layout as bl
from scripts import gex_preprocess as gp
from scripts import gex_stats

ROOT = Path(__file__).resolve().parents[1]
CUSTOM_DIR = ROOT / "references" / "barcode_sets" / "custom"
HOOK_PATH = ROOT / "scripts" / "gex_grna_preprocess_hook.py"

LINKER_23 = "ATGAGGGGTCAG"
LINKER_12 = "TCCAACCACCTC"
TSO17 = "AACGCAGAGTGAATGGG"
HOOK_TSO = "AAGCAGTGGTATCAACGCAGAGTGAATGGG"  # 30 nt; ends with TSO17
GUIDE = "ACGTACGTACGTACGTACGT"
INDEX = "ACGTAC"

# Preprocess rows read downstream (maps/downstream_contract.md section 4.1 and the
# readers pilot_screen_audit.py, gex_grna_bam_filter.py, 01c_process_gex_grna.py,
# barcode_rejection_qc.py), plus the new keys of DESIGN.md section 6 item 7 and
# B2C section 3.5. Rows owned by the STAR driver and the counter are not listed.
REQUIRED_PREPROCESS_KEYS = (
    "number_of_reads",
    "reads_valid_barcode",
    "reads_too_short",
    "reads_ambig_bc",
    "reads_tso_trim",
    "bc_edit_dist_0",
    "bc_edit_dist_1",
    "bc_edit_dist_2",
    "bc_edit_dist_NA",
    "bc1_perfrac",
    "bc2_perfrac",
    "bc3_perfrac",
    "bc1_Q30",
    "bc2_Q30",
    "bc3_Q30",
    "reads_bc_no_match",
    "reads_bc_ambiguous",
    "reads_bc_below_threshold",
    "reads_round1_unassigned_well",
    "reads_excluded_wells",
    "csm_gex_filter_reads_examined",
    "csm_gex_filter_positive_reads",
    "csm_gex_filter_positive_valid_barcode_reads",
    "csm_gex_survivor_full_tso_trimmed_reads",
    "csm_gex_survivor_parse_17mer_trimmed_reads",
    "csm_gex_survivor_untrimmed_reads",
)
TOKEN = re.compile(r"[0-9]{6}[A-Za-z]{2}")


def load_hook(name):
    spec = importlib.util.spec_from_file_location(name, HOOK_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _kill_worker(task):
    """Stand-in for process_chunk: the worker dies as under a scheduler memory kill."""
    os.kill(os.getpid(), signal.SIGKILL)


def masked(path):
    """Decompressed survivor FASTQ with the per-run token masked."""
    with gzip.open(path, "rb") as handle:
        return re.sub(rb"__[0-9]{6}[A-Za-z]{2}__", b"__TOKEN__", handle.read())


def barcode_read(umi, bc1, bc2, bc3):
    return umi + bc3 + LINKER_23 + bc2 + LINKER_12 + bc1


def read_fastq(path):
    records = []
    with gzip.open(path, "rt") as handle:
        lines = handle.read().splitlines()
    for index in range(0, len(lines), 4):
        records.append((lines[index], lines[index + 1], lines[index + 3]))
    return records


class Barcodes:
    """Sequences of the custom sets by well, and the reads that test each outcome."""

    def __init__(self, layout):
        self.layout = layout
        self.r1 = {
            row.well: row.sequence for row in layout.rounds[1].barcode_rows if row.stype == "T"
        }
        self.r2 = {row.well: row.sequence for row in layout.rounds[2].barcode_rows}
        self.r3 = {row.well: row.sequence for row in layout.rounds[3].barcode_rows}
        self.index = {
            rnd: bd.RoundIndex.build(list(layout.rounds[rnd].by_sequence), 2) for rnd in (1, 2, 3)
        }

    def substituted(self, rnd, sequence, changes=1):
        """`sequence` with `changes` substitutions whose only nearest barcode is itself."""
        index = self.index[rnd]
        positions = range(len(sequence))
        for first in positions:
            for base in "ACGT":
                if base == sequence[first]:
                    continue
                raw = sequence[:first] + base + sequence[first + 1:]
                if changes == 1:
                    if index.candidates(raw) == (1, (sequence,)):
                        return raw
                    continue
                for second in range(first + 1, len(sequence)):
                    for other in "ACGT":
                        if other == raw[second]:
                            continue
                        twice = raw[:second] + other + raw[second + 1:]
                        if index.candidates(twice) == (2, (sequence,)):
                            return twice
        raise AssertionError(f"no {changes}-substitution of {sequence} decodes uniquely")

    def equidistant_round2(self):
        """A raw Round-2 window with two nearest barcodes: (raw, first, second, distance)."""
        table = self.index[2].nearest_table()
        for raw in sorted(table):
            distance, nearest = table[raw]
            if distance > 0 and len(nearest) >= 2:
                return raw, nearest[0], nearest[1], distance
        raise AssertionError("no Round-2 window with two nearest barcodes")


class PreprocessCase(unittest.TestCase):
    """A scratch project: config, FASTQ pairs of two lanes, genome directory."""

    decontamination = False

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.fastq_dir = self.root / "fastq"
        self.fastq_dir.mkdir()
        self.config_path = self.root / "config.yaml"
        self.cfg = self.make_config()
        self.write_config()
        self.layout = bl.load_layout(self.cfg, str(self.config_path), "S1", quiet=True)
        self.codes = Barcodes(self.layout)
        self.rng = random.Random(7)
        self.lanes = self.build_reads()
        self.write_fastqs(self.lanes)

    # -- config ----------------------------------------------------------
    def make_config(self):
        cfg = {
            "paths": {
                "fastq_dir": str(self.fastq_dir),
                "barcode_set_dirs": [str(CUSTOM_DIR)],
                "output_dir": str(self.root / "output"),
                "genome_dir": str(self.root / "genome"),
            },
            "barcode_layout": {
                "schema": 1,
                "read_structure": "v3",
                "round1": {"sets": ["csm-B-R1-rank2"]},
                "round2": {"sets": ["csm-B-L-rank2"]},
                "round3": {"sets": ["csm-B-L-rank3"]},
                "samples": {"ctrl": "A1:A6", "drugA": "A7:A12"},
            },
            "libraries": [
                {
                    "sublibrary_name": "S1",
                    "gex_prefix": "GEX_S1",
                    "excluded_round1_wells": {"wells": "B1", "reason": "other cell type"},
                }
            ],
            "auto_detect": {"enabled": False},
        }
        if self.decontamination:
            reference = self.root / "guides.csv"
            reference.write_text("grna_seq,grna_name\n" f"{GUIDE},anonymous\n")
            cfg["paths"]["grna_reference"] = str(reference)
            cfg["grna_structure"] = {
                "fixed_seq_1": HOOK_TSO,
                "grna_lengths": [20],
                "tso_max_edit_dist": 3,
            }
            cfg["gex_decontamination"] = {
                "enabled": True,
                "tso_max_edit_dist": 1,
                "max_tso_start": 2,
                "tso_matching": {"backend": "myers"},
                "filter_matching": {
                    "backend": "packed_inline",
                    "guide_distance": "hamming",
                    "max_guide_mismatches": 1,
                    "allow_guide_indels": False,
                    "full_guide_required": True,
                    "remove_reference_supported_ambiguous_hits": True,
                },
                "io": {"write_rejected_raw_pairs": "auto"},
                "step1c": {"enabled": True},
                "existing_alignment": {"enabled": False},
            }
        return cfg

    def write_config(self):
        self.config_path.write_text(yaml.safe_dump(self.cfg))

    # -- reads -----------------------------------------------------------
    def cdna(self, length=60, prefix=""):
        body = "".join(self.rng.choice("ACGT") for _ in range(length - len(prefix)))
        return prefix + body

    def umi(self):
        return "".join(self.rng.choice("ACGT") for _ in range(10))

    def build_reads(self):
        """Two lanes of read specs: (r1, r2, expectation)."""
        c = self.codes
        raw_ambiguous, second_a, second_b, ambiguous_distance = c.equidistant_round2()
        cells = {
            "c1": (c.r1["A1"], c.r2["A1"], c.r3["A1"]),
            "c2": (c.r1["A7"], c.r2["B2"], c.r3["C3"]),
            "c3": (c.r1["A3"], second_a, c.r3["D4"]),
            "c4": (c.r1["A3"], second_b, c.r3["D4"]),
        }
        self.cells = cells
        noise_wells = ["A4", "A5", "A6", "A9", "A10", "A11", "A12", "B1", "C1", "C2"]
        noise = []
        for number in range(40):
            well1 = noise_wells[number % len(noise_wells)]
            well2 = f"{'EF'[number % 2]}{1 + number % 12}"
            well3 = f"{'GH'[number // 20]}{1 + number % 12}"
            noise.append((c.r1[well1], c.r2[well2], c.r3[well3]))
        self.noise = noise

        lane0 = []

        def add(lane, triple, expect, *, umi=None, cdna=None, r2=None, name_tail=f"1:N:0:{INDEX}"):
            r1 = cdna if cdna is not None else self.cdna()
            read2 = r2 if r2 is not None else barcode_read(umi or self.umi(), *triple)
            lane.append((r1, read2, dict(expect), name_tail))

        exact = {"status": "exact", "edit": "0"}
        for name, triple in cells.items():
            for _ in range(50):
                add(lane0, triple, {**exact, "triple": triple})
        for triple in noise:
            for _ in range(2):
                add(lane0, triple, {**exact, "triple": triple})

        c1 = cells["c1"]
        # corrected: one substitution in Round 2 (distance 1)
        add(lane0, (c1[0], c.substituted(2, c1[1]), c1[2]),
            {"status": "corrected", "edit": "1", "triple": c1})
        # corrected: one substitution in Round 1 and one in Round 3 (largest distance 1)
        add(lane0, (c.substituted(1, c1[0]), c1[1], c.substituted(3, c1[2])),
            {"status": "corrected", "edit": "1", "triple": c1})
        # corrected: two substitutions in Round 3 (distance 2)
        add(lane0, (c1[0], c1[1], c.substituted(3, c1[2], changes=2)),
            {"status": "corrected", "edit": "2", "triple": c1})
        # below threshold: a noise triple (count 2) with one substitution
        n0 = noise[0]
        add(lane0, (n0[0], n0[1], c.substituted(3, n0[2])),
            {"status": "below_threshold", "edit": "1"})
        # ambiguous: two supported triples at the same distance
        add(lane0, (cells["c3"][0], raw_ambiguous, cells["c3"][2]),
            {"status": "ambiguous", "edit": str(ambiguous_distance)})
        # no match: a window with characters other than A, C, G, T
        add(lane0, (c1[0].lower(), c1[1], c1[2]), {"status": "no_match", "edit": "NA"})
        # N gate: in the UMI and in a barcode window
        add(lane0, c1, {"status": "ambig"}, umi="ACGTNACGTA")
        add(lane0, (c1[0], "ACGTNACG", c1[2]), {"status": "ambig"})
        # length gates: short cDNA, short barcode read, empty cDNA record
        add(lane0, c1, {"status": "too_short"}, cdna=self.cdna(44))
        add(lane0, None, {"status": "too_short"}, r2=barcode_read(self.umi(), *c1)[:57])
        add(lane0, c1, {"status": "too_short"}, cdna="")
        # TSO trimming: start 3 and 15 trimmed, start 16 kept
        add(lane0, c1, {**exact, "triple": c1, "trim": 3 + 17}, cdna=self.cdna(60, "GGG" + TSO17))
        add(lane0, c1, {**exact, "triple": c1, "trim": 15 + 17},
            cdna=self.cdna(60, "A" * 15 + TSO17))
        add(lane0, c1, {**exact, "triple": c1, "trim": 0}, cdna=self.cdna(60, "A" * 16 + TSO17))
        # dual-index header: no __SI_ field
        add(lane0, c1, {**exact, "triple": c1, "no_index": True}, name_tail="1:N:0:AAAA+CCCC")

        lane1 = []
        for _ in range(20):
            add(lane1, cells["c2"], {**exact, "triple": cells["c2"]})
        for _ in range(3):
            add(lane1, noise[7], {**exact, "triple": noise[7]})  # excluded well B1
        add(lane1, c1, {"status": "too_short"}, cdna=self.cdna(30))
        if self.decontamination:
            self.add_hook_reads(lane0, add)
        return [lane0, lane1]

    def add_hook_reads(self, lane, add):
        c1 = self.cells["c1"]
        positive = HOOK_TSO + GUIDE + "GTTTAAAAAAAAAAAA"
        add(lane, c1, {"status": "exact", "edit": "0", "triple": c1, "positive": True},
            cdna=positive)
        add(lane, (c1[0].lower(), c1[1], c1[2]),
            {"status": "no_match", "edit": "NA", "positive": True}, cdna=positive)
        add(lane, c1, {"status": "exact", "edit": "0", "triple": c1, "trim": len(HOOK_TSO)},
            cdna=HOOK_TSO + self.cdna(30))

    def write_fastqs(self, lanes, *, truncate_r2_of=None, newline="\n", foreign_r2=()):
        """Write the lanes; `foreign_r2` holds (lane number, record) whose R2 name differs."""
        for lane_number, reads in enumerate(lanes, start=1):
            r1_path = self.fastq_dir / f"GEX_S1_L00{lane_number}_R1_001.fastq.gz"
            r2_path = self.fastq_dir / f"GEX_S1_L00{lane_number}_R2_001.fastq.gz"
            with gzip.open(r1_path, "wb") as r1, gzip.open(r2_path, "wb") as r2:
                for number, (cdna, read2, _expect, tail) in enumerate(reads):
                    name = f"L{lane_number}r{number}"
                    lines1 = (f"@{name} {tail}", cdna, "+", "I" * len(cdna))
                    r1.write("".join(line + newline for line in lines1).encode("ascii"))
                    if truncate_r2_of == lane_number and number == len(reads) - 1:
                        continue
                    name2 = f"X{name}" if (lane_number, number) in foreign_r2 else name
                    lines2 = (f"@{name2} 2{tail[1:]}", read2, "+", "I" * len(read2))
                    r2.write("".join(line + newline for line in lines2).encode("ascii"))

    # -- running ---------------------------------------------------------
    def environment(self, filter_dir="S1"):
        if not self.decontamination:
            return contextlib.nullcontext()
        return mock.patch.dict(
            os.environ,
            {
                "CSM_GEX_DECONTAM_CONFIG": str(self.config_path),
                "CSM_GEX_DECONTAM_LIBRARY": "S1",
                "CSM_GEX_DECONTAM_OUTPUT_DIR": str(self.root / "filter" / filter_dir),
                "CSM_GEX_DECONTAM_RUN_ID": "run1",
            },
        )

    def run_pre(self, out_name="out", *, workers=1, chunk_pairs=1000, settings="settings-A",
                detector=None, reuse=True, hook_name=None, hook=None, filter_dir="S1"):
        if hook is None and self.decontamination:
            hook = load_hook(hook_name or f"hook_{self.id()}_{out_name}_{workers}")
        with self.environment(filter_dir), contextlib.redirect_stdout(io.StringIO()), \
                contextlib.redirect_stderr(io.StringIO()):
            return gp.run_preprocess(
                self.cfg,
                str(self.config_path),
                "S1",
                self.root / out_name,
                settings_identity=settings,
                genome_dir=str(self.root / "genome"),
                reference_identity="reference-1",
                workers=workers,
                reuse=reuse,
                detector=detector,
                hook_module=hook,
                chunk_pairs=chunk_pairs,
            )

    def expected_statistics(self):
        counts = {key: 0 for key in (
            "number_of_reads", "reads_too_short", "reads_ambig_bc", "bc_edit_dist_0",
            "bc_edit_dist_1", "bc_edit_dist_2", "bc_edit_dist_NA", "reads_bc_exact",
            "reads_bc_corrected", "reads_bc_no_match", "reads_bc_ambiguous",
            "reads_bc_below_threshold", "reads_valid_barcode", "reads_tso_trim",
            "reads_excluded_wells", "reads_round1_unassigned_well",
        )}
        for lane in self.lanes:
            for _cdna, _read2, expect, _tail in lane:
                counts["number_of_reads"] += 1
                status = expect["status"]
                if status == "too_short":
                    counts["reads_too_short"] += 1
                    continue
                if status == "ambig":
                    counts["reads_ambig_bc"] += 1
                    continue
                counts[f"bc_edit_dist_{expect['edit']}"] += 1
                counts[f"reads_bc_{status}"] += 1
                if status not in ("exact", "corrected") or expect.get("positive"):
                    continue
                counts["reads_valid_barcode"] += 1
                if expect.get("trim"):
                    counts["reads_tso_trim"] += 1
                well = self.layout.rounds[1].by_sequence[expect["triple"][0]].wind
                state = self.layout.round1_well_state(well)
                if state == "excluded":
                    counts["reads_excluded_wells"] += 1
                elif state == "undeclared":
                    counts["reads_round1_unassigned_well"] += 1
        return counts


class DecodeOutcomesTest(PreprocessCase):
    def test_statistics_match_every_decode_outcome_and_gate(self):
        result = self.run_pre()
        self.assertFalse(result.reused)
        stats = gex_stats.read_pre_align_stats(result.process_dir)
        for key, value in self.expected_statistics().items():
            self.assertEqual(stats[key], value, key)
        self.assertEqual(
            stats["number_of_reads"],
            stats["reads_too_short"] + stats["reads_ambig_bc"]
            + sum(stats[f"bc_edit_dist_{k}"] for k in ("0", "1", "2", "NA")),
        )
        for key in ("bc1_Q30", "bc2_Q30", "bc3_Q30"):
            self.assertEqual(stats[key], 1.0)
        calibration = bd.read_calibration(Path(result.process_dir) / gp.CALIBRATION_NAME)
        for rnd, fraction in zip((1, 2, 3), calibration.perfect_fractions()):
            self.assertAlmostEqual(stats[f"bc{rnd}_perfrac"], fraction)
        for key in gp.HOOK_STATISTIC_KEYS:
            self.assertEqual(stats[key], 0, key)
        # every statistic is always present and counts are written as integers
        self.assertTrue(set(REQUIRED_PREPROCESS_KEYS) <= set(stats))
        text = Path(result.process_dir, "pre_align_stats.csv").read_text()
        self.assertTrue(text.startswith("statistic,value\n"))
        self.assertIn("\nreads_valid_barcode,", text)
        self.assertNotRegex(text, r"\nnumber_of_reads,\d+\.0\n")

    def test_survivor_fastq_names_trim_and_order(self):
        result = self.run_pre()
        records = read_fastq(result.barcode_head)
        expected = [
            (lane_number, number, cdna, expect)
            for lane_number, lane in enumerate(self.lanes, start=1)
            for number, (cdna, _r2, expect, _tail) in enumerate(lane)
            if expect["status"] in ("exact", "corrected")
        ]
        self.assertEqual(len(records), len(expected))
        tokens = set()
        for (name, sequence, quality), (lane_number, number, cdna, expect) in zip(records, expected):
            fields = name[1:].split("__")
            triple = expect["triple"]
            rows = [self.layout.rounds[rnd].by_sequence[seq] for rnd, seq in zip((1, 2, 3), triple)]
            self.assertEqual(fields[0], "_".join(row.windzp for row in rows))
            self.assertEqual(fields[1], rows[0].stype)
            self.assertEqual(fields[2], "_".join(str(row.bci) for row in rows))
            self.assertEqual(fields[3], "_".join(triple))  # corrected sequences, not raw
            self.assertRegex(fields[4], r"\A[ACGT]{10}\Z")
            self.assertRegex(fields[5], TOKEN)
            tokens.add(fields[5])
            original = f"@L{lane_number}r{number}"
            if expect.get("no_index"):
                self.assertEqual(fields[6], f"OH_{original} 1:N:0:AAAA+CCCC")
            else:
                self.assertEqual(fields[6], f"SI_{INDEX}")
                self.assertEqual(fields[7], f"OH_{original} 1:N:0:{INDEX}")
            trim = expect.get("trim", 0)
            self.assertEqual(sequence, cdna[trim:])
            self.assertEqual(len(quality), len(sequence))
        self.assertEqual(len(tokens), 1)

    def test_excluded_and_unassigned_wells_are_kept_and_counted_apart(self):
        result = self.run_pre()
        stats = gex_stats.read_pre_align_stats(result.process_dir)
        self.assertGreater(stats["reads_excluded_wells"], 0)
        self.assertGreater(stats["reads_round1_unassigned_well"], 0)
        payload = json.loads(Path(result.process_dir, gp.DECODE_STATS_NAME).read_text())
        states = payload["round1_well_states"]
        self.assertEqual(states["excluded"], stats["reads_excluded_wells"])
        self.assertEqual(states["undeclared"], stats["reads_round1_unassigned_well"])
        self.assertEqual(sum(states.values()), stats["reads_valid_barcode"])
        wells = {row["well"]: row for row in payload["wells"]["1"]}
        self.assertEqual(wells["B1"]["state"], "excluded")
        self.assertIsNone(wells["B1"]["sample"])
        self.assertEqual(wells["C1"]["state"], "undeclared")
        self.assertEqual(wells["A1"]["sample"], "ctrl")
        excluded_seq = self.codes.r1["B1"]
        names = [name for name, _s, _q in read_fastq(result.barcode_head)]
        self.assertTrue(any(f"__{excluded_seq}_" in name for name in names))
        self.assertEqual(
            sum(1 for name in names if name[1:].split("__")[3].startswith(excluded_seq + "_")),
            stats["reads_excluded_wells"],
        )

    def test_decode_stats_and_contract_files(self):
        result = self.run_pre()
        process = Path(result.process_dir)
        payload = json.loads((process / gp.DECODE_STATS_NAME).read_text())
        self.assertEqual(payload["counts"]["reads_bc_exact"],
                         self.expected_statistics()["reads_bc_exact"])
        self.assertEqual([lane["pair_index"] for lane in payload["per_lane"]], [0, 1])
        self.assertEqual(sum(lane["number_of_reads"] for lane in payload["per_lane"]),
                         payload["counts"]["number_of_reads"])
        self.assertEqual(payload["decoder_profile"]["arm"], "gex")
        a1 = next(row for row in payload["wells"]["1"] if row["well"] == "A1")
        self.assertGreater(a1["total"], a1["exact"])  # a corrected Round-1 read
        definition = bl.read_run_definition(process)
        self.assertEqual(definition["preprocess"], {"chunk_pairs": 1000})
        self.assertEqual(definition["settings_identity"], "settings-A")
        self.assertEqual(definition["detection"]["verdict"], "not_run")
        self.assertEqual(len(definition["inputs"]["pairs"]), 2)
        self.assertEqual(definition["layout"]["excluded_round1_wells"]["wells"], ["B1"])
        self.assertEqual(bl.process_vintage(process), "native")
        self.assertTrue((process / "barcode_data.csv").is_file())
        self.assertFalse(list(process.glob(".barcode_head*")))

    def test_completion_file(self):
        result = self.run_pre()
        marker = json.loads(Path(result.complete_path).read_text())
        self.assertTrue(marker["complete"])
        self.assertEqual(marker["settings_identity"], "settings-A")
        self.assertEqual(marker["layout_identity"], self.layout.layout_identity)
        self.assertEqual(marker["input_identity"]["pair_count"], 2)
        head = Path(result.barcode_head)
        self.assertEqual(marker["barcode_head"]["sha256"], gp._sha256_file(head))
        with gzip.open(head, "rb") as handle:
            content = handle.read()
        import hashlib
        self.assertEqual(marker["barcode_head"]["decompressed_sha256"],
                         hashlib.sha256(content).hexdigest())
        self.assertEqual(marker["barcode_head"]["records"], content.count(b"\n") // 4)
        self.assertEqual(marker["statistics"], result.statistics)
        for name, digest in marker["artifacts"].items():
            self.assertEqual(gp._sha256_file(Path(result.process_dir) / name), digest)


class DeterminismTest(PreprocessCase):
    def test_outputs_are_byte_identical_for_any_worker_count(self):
        names = ("barcode_head.fastq.gz", "pre_align_stats.csv", "barcode_decode_stats.json")
        runs = {}
        for workers in (1, 2, 3):
            result = self.run_pre(f"w{workers}", workers=workers, chunk_pairs=7)
            runs[workers] = {name: Path(result.process_dir, name).read_bytes() for name in names}
        for workers in (2, 3):
            for name in names:
                self.assertEqual(runs[workers][name], runs[1][name], f"{name} with {workers} workers")
        payload = json.loads(runs[1]["barcode_decode_stats.json"])
        self.assertGreater(payload["preprocess"]["chunks"], 3)

    def test_chunk_size_changes_gzip_members_not_content(self):
        small = self.run_pre("small", chunk_pairs=5)
        large = self.run_pre("large", chunk_pairs=100000)
        with gzip.open(small.barcode_head, "rb") as a, gzip.open(large.barcode_head, "rb") as b:
            self.assertEqual(a.read(), b.read())
        self.assertEqual(small.statistics, large.statistics)

    def test_token_is_derived_from_identities_only(self):
        token = gp.run_token("s", "i")
        self.assertRegex(token, TOKEN)
        self.assertEqual(token, gp.run_token("s", "i"))
        self.assertNotEqual(token, gp.run_token("s2", "i"))


class QualityRoutesTest(PreprocessCase):
    """barcode_decoding.gex.mode: quality adds merged route counters (DESIGN.md 5.2)."""

    def test_parity_mode_has_no_route_counters(self):
        result = self.run_pre()
        payload = json.loads(Path(result.process_dir, gp.DECODE_STATS_NAME).read_text())
        self.assertNotIn("quality_routes", payload)
        self.assertNotIn("quality_routes", result.statistics)

    def test_quality_mode_merges_route_counters_over_chunks_and_workers(self):
        self.cfg["barcode_decoding"] = {"gex": {"mode": "quality"}}
        self.write_config()
        from scripts import barcode_decoder_quality as bdq
        payloads = {}
        for workers in (1, 3):
            result = self.run_pre(f"q{workers}", workers=workers, chunk_pairs=7)
            payloads[workers] = json.loads(
                Path(result.process_dir, gp.DECODE_STATS_NAME).read_text()
            )
        routes = payloads[1]["quality_routes"]
        self.assertEqual(payloads[3]["quality_routes"], routes)
        self.assertEqual(set(routes), set(bdq.COUNTER_NAMES))
        counts = payloads[1]["counts"]
        # Every read that reached the decoder took exactly one route.
        self.assertEqual(
            routes["decoded_calls"],
            sum(value for name, value in routes.items() if name != "decoded_calls"),
        )
        self.assertEqual(routes["parity_exact"], counts["reads_bc_exact"])
        self.assertEqual(routes["parity_no_match"], counts["reads_bc_no_match"])
        self.assertGreater(payloads[1]["preprocess"]["chunks"], 3)
        self.assertEqual(payloads[1]["decoder_profile"]["mode"], "quality")


class DeadWorkerTest(PreprocessCase):
    def test_killed_worker_names_the_chunk_and_the_memory_limit(self):
        with mock.patch.object(gp, "process_chunk", _kill_worker), \
                self.assertRaises(gp.PreprocessError) as caught:
            self.run_pre(workers=2, chunk_pairs=7)
        message = str(caught.exception)
        self.assertIn("chunk", message)
        self.assertIn("GEX_S1_L001_R1_001.fastq.gz", message)
        self.assertIn("memory", message)
        process = self.root / "out" / "process"
        self.assertFalse((process / gp.COMPLETE_NAME).exists())
        self.assertFalse(list(process.glob(".barcode_head*")))


class RestartTest(PreprocessCase):
    def test_matching_completion_is_reused(self):
        first = self.run_pre()
        head = Path(first.barcode_head)
        before = head.stat().st_mtime_ns
        Path(first.process_dir, "pre_align_stats.csv").unlink()
        second = self.run_pre()
        self.assertTrue(second.reused)
        self.assertEqual(head.stat().st_mtime_ns, before)
        self.assertEqual(second.statistics, first.statistics)
        self.assertEqual(gex_stats.read_pre_align_stats(second.process_dir), first.statistics)

    def test_code_identity_is_recorded_and_never_blocks_reuse(self):
        """DESIGN.md 18.2 items 6 and 7: preprocess.complete.json and
        run_definition.json record code_sha256 and auto_detect_overrides; a
        changed source file (another code identity) does not invalidate the step."""
        first = self.run_pre()
        process = Path(first.process_dir)
        marker = json.loads((process / gp.COMPLETE_NAME).read_text())
        self.assertRegex(marker["code_sha256"], r"^[0-9a-f]{64}$")
        self.assertEqual(marker["auto_detect_overrides"], gp.pipeline_config.auto_detect_overrides(self.cfg))
        definition = json.loads((process / "run_definition.json").read_text())
        self.assertRegex(definition["code_sha256"], r"^[0-9a-f]{64}$")
        self.assertIn("auto_detect_overrides", definition["detection"])
        with mock.patch.object(gp.grna_io, "code_sha256", return_value="0" * 64):
            self.assertTrue(self.run_pre().reused)

    def test_peak_memory_is_recorded_and_never_affects_reuse(self):
        """DESIGN.md 18.4 item 11: preprocess.complete.json and run_definition.json
        record peak_rss_bytes (process and children) outside any identity; another
        value, or a marker without the field, still reuses the step."""
        first = self.run_pre()
        process = Path(first.process_dir)
        for name in (gp.COMPLETE_NAME, "run_definition.json"):
            record = json.loads((process / name).read_text())
            self.assertEqual(sorted(record["peak_rss_bytes"]), ["children", "process"])
            self.assertGreater(record["peak_rss_bytes"]["process"], 0)
        with mock.patch.object(gp.grna_io, "peak_rss_bytes", return_value={"process": 1, "children": 2}):
            self.assertTrue(self.run_pre().reused)
        marker_path = process / gp.COMPLETE_NAME
        marker = json.loads(marker_path.read_text())
        marker["peak_rss_bytes"] = {"process": 10 ** 12, "children": 10 ** 12}
        marker_path.write_text(json.dumps(marker))
        self.assertTrue(self.run_pre().reused)
        marker.pop("peak_rss_bytes")
        marker_path.write_text(json.dumps(marker))
        self.assertTrue(self.run_pre().reused)

    def test_changed_settings_inputs_or_outputs_rerun(self):
        first = self.run_pre()
        self.assertFalse(self.run_pre(settings="settings-B").reused)
        self.assertTrue(self.run_pre(settings="settings-B").reused)
        r1 = next(self.fastq_dir.glob("*L002_R1_*"))
        stat = r1.stat()
        os.utime(r1, ns=(stat.st_atime_ns, stat.st_mtime_ns + 10_000_000_000))
        self.assertFalse(self.run_pre(settings="settings-B").reused)
        Path(first.barcode_head).write_bytes(b"damaged")
        rerun = self.run_pre(settings="settings-B")
        self.assertFalse(rerun.reused)
        self.assertEqual(rerun.statistics, first.statistics)
        self.assertFalse(self.run_pre(settings="settings-B", reuse=False).reused)

    def test_failure_leaves_no_completion_and_no_partial_outputs(self):
        first = self.run_pre()
        self.assertTrue(Path(first.complete_path).exists())
        self.write_fastqs(self.lanes, truncate_r2_of=2)
        for workers in (1, 3):
            with self.assertRaises(gp.PreprocessError) as caught:
                self.run_pre(workers=workers, chunk_pairs=4)
            self.assertIn("differ in length", str(caught.exception))
            process = Path(first.process_dir)
            self.assertFalse((process / gp.COMPLETE_NAME).exists())
            self.assertFalse((process / gp.BARCODE_HEAD_NAME).exists())
            self.assertFalse(list(process.glob(".barcode_head*")))

    def test_malformed_record_names_the_file(self):
        r1 = next(self.fastq_dir.glob("*L002_R1_*"))
        with gzip.open(r1, "rt") as handle:
            lines = handle.read().splitlines()
        lines[6] = "-"  # the '+' line of record 1
        with gzip.open(r1, "wt") as handle:
            handle.write("\n".join(lines) + "\n")
        with self.assertRaises(gp.PreprocessError) as caught:
            self.run_pre()
        self.assertIn(str(r1), str(caught.exception))
        self.assertIn("record 1", str(caught.exception))

    def test_read_names_are_checked_on_first_and_last_record_of_a_chunk(self):
        # chunk_pairs=4: record 4 opens the second chunk of lane 2, record 7 closes it
        for record in (4, 7):
            with self.subTest(record=record):
                self.write_fastqs(self.lanes, foreign_r2={(2, record)})
                with self.assertRaises(gp.PreprocessError) as caught:
                    self.run_pre(chunk_pairs=4, reuse=False)
                message = str(caught.exception)
                self.assertIn("read names differ", message)
                self.assertIn(f"record {record}", message)
                self.assertIn("GEX_S1_L002_R2_001.fastq.gz", message)
                self.assertFalse((self.root / "out" / "process" / gp.COMPLETE_NAME).exists())

    def test_crlf_input_gives_the_same_survivors_and_statistics(self):
        lf = self.run_pre("lf")
        self.write_fastqs(self.lanes, newline="\r\n")
        crlf = self.run_pre("crlf")
        self.assertEqual(masked(crlf.barcode_head), masked(lf.barcode_head))
        self.assertNotIn(b"\r", masked(crlf.barcode_head))
        self.assertEqual(crlf.statistics, lf.statistics)

    def test_legacy_process_directory_is_refused(self):
        process = self.root / "out" / "process"
        process.mkdir(parents=True)
        (process / "run_proc_def.json").write_text("{}")
        with self.assertRaises(gp.PreprocessError) as caught:
            self.run_pre()
        self.assertIn("paths.output_dir", str(caught.exception))


class FakeDetector:
    """Duck-typed detector without assertion_report (the fallback blocking rule)."""

    def __init__(self, a_status="ok", b_status="ok"):
        self.a_status = a_status
        self.b_status = b_status
        self.seen_stats = None

    def run_detection(self, cfg, config_path, library, arm, fastq_pairs, layout):
        detector = self

        class Report:
            results = [SimpleNamespace(id="A5", status=detector.a_status)]
            summary = {}

            def write(self, json_path, text_path):
                Path(json_path).write_text('{"fake": true}\n')
                Path(text_path).write_text("fake\n")

            def raise_if_blocking(self):
                if detector.a_status == "error":
                    raise ValueError("A5 failed: occupied Round-1 well in no sample")

        return Report()

    def post_run_assertions(self, stats, layout, arm, cfg):
        self.seen_stats = stats
        return [SimpleNamespace(id="B2", status=self.b_status, observed=0.2,
                                threshold=0.01, remedy="declare excluded_round1_wells")]


class RealReportDetector:
    """Real DetectionReport / CheckResult objects from scripts/barcode_detect.py."""

    def __init__(self, a_status="ok", b_status="ok"):
        self.a_status = a_status
        self.b_status = b_status

    def run_detection(self, cfg, config_path, library, arm, fastq_pairs, layout):
        options = barcode_detect._options(cfg)
        return barcode_detect.DetectionReport(
            results=[barcode_detect.CheckResult(
                "A5", self.a_status, 3, 0, remedy="declare the well", message="occupied well",
                scope="round1")],
            summary={}, library=library, arm=arm, kind="detection",
            enabled=options["enabled"], on_mismatch=options["on_mismatch"],
            allow_small_input=options["allow_small_input"],
        )

    def post_run_assertions(self, stats, layout, arm, cfg):
        return [
            barcode_detect.CheckResult("B1", "ok", 0.9, 0.5, message="valid", scope="round1"),
            barcode_detect.CheckResult("B1", self.b_status, 0.2, 0.5, message="valid",
                                       scope="round2", remedy="check the round-2 set"),
        ]

    assertion_report = staticmethod(barcode_detect.assertion_report)


class DetectionTest(PreprocessCase):
    def setUp(self):
        super().setUp()
        self.cfg["auto_detect"] = {"enabled": True}
        self.write_config()

    def assertStops(self, detector, text):
        with self.assertRaises(gp.PreprocessError) as caught:
            self.run_pre(detector=detector)
        self.assertIn(text, str(caught.exception))
        return str(caught.exception)

    def test_verdict_is_recorded(self):
        detector = FakeDetector()
        result = self.run_pre(detector=detector)
        definition = bl.read_run_definition(result.process_dir)
        self.assertEqual(definition["detection"]["verdict"], "ok")
        self.assertEqual(definition["detection"]["report"], gp.DETECTION_JSON_NAME)
        self.assertEqual(detector.seen_stats["reads_excluded_wells"],
                         result.statistics["reads_excluded_wells"])
        self.assertIn("barcode_decode_stats", detector.seen_stats)

    def test_blocking_a_check_stops_before_decoding(self):
        with self.assertRaises(ValueError):
            self.run_pre(detector=FakeDetector(a_status="error"))
        self.assertFalse((self.root / "out" / "process" / gp.BARCODE_HEAD_NAME).exists())

    def test_failed_b_assertion_stops_without_completion(self):
        with self.assertRaises(gp.PreprocessError) as caught:
            self.run_pre(detector=FakeDetector(b_status="error"))
        self.assertIn("B2", str(caught.exception))
        self.assertFalse((self.root / "out" / "process" / gp.COMPLETE_NAME).exists())

    def test_on_mismatch_warn_does_not_let_a_b_error_through(self):
        self.cfg["auto_detect"]["on_mismatch"] = "warn"
        for detector in (FakeDetector(b_status="error"), RealReportDetector(b_status="error")):
            with self.subTest(detector=type(detector).__name__):
                message = self.assertStops(detector, "B")
                self.assertNotIn("on_mismatch: warn", message)
                self.assertFalse((self.root / "out" / "process" / gp.COMPLETE_NAME).exists())

    def test_on_mismatch_warn_does_not_let_a_b_error_through_on_reuse(self):
        """A reused completion is re-checked; on_mismatch: warn cannot pass a B error."""
        for index, detector_class in enumerate((FakeDetector, RealReportDetector)):
            with self.subTest(detector=detector_class.__name__):
                self.cfg["auto_detect"] = {"enabled": True}
                out_name = f"reuse{index}"
                first = self.run_pre(out_name, detector=detector_class())
                self.assertFalse(first.reused)
                self.cfg["auto_detect"]["on_mismatch"] = "warn"
                with self.assertRaises(gp.PreprocessError) as caught:
                    self.run_pre(out_name, detector=detector_class(b_status="error"))
                self.assertIn("B", str(caught.exception))
                self.assertIn("on_mismatch does not apply", str(caught.exception))
                # The valid completion stays; a later passing check reuses it.
                again = self.run_pre(out_name, detector=detector_class())
                self.assertTrue(again.reused)

    def test_insufficient_b_finding_blocks_unless_small_input_is_allowed(self):
        for detector in (FakeDetector(b_status="insufficient"),
                         RealReportDetector(b_status="insufficient")):
            with self.subTest(detector=type(detector).__name__):
                # The second pass starts from the first pass's completion file:
                # auto_detect is outside the settings identity, so a reused
                # completion must be re-checked under the current config.
                self.cfg["auto_detect"].pop("allow_small_input", None)
                self.assertStops(detector, "allow_small_input")
                self.cfg["auto_detect"]["allow_small_input"] = True
                result = self.run_pre(detector=detector)
                marker = json.loads(Path(result.complete_path).read_text())
                self.assertIn("insufficient",
                              [row["status"] for row in marker["post_run_assertions"]])

    def test_records_follow_the_detector_report(self):
        self.cfg["auto_detect"]["on_mismatch"] = "warn"
        result = self.run_pre(detector=RealReportDetector(a_status="error", b_status="warn"))
        definition = bl.read_run_definition(result.process_dir)
        self.assertEqual(definition["detection"]["overrides"], ["A5:round1 (auto_detect.on_mismatch)"])
        self.assertEqual(definition["detection"]["report"], gp.DETECTION_JSON_NAME)
        marker = json.loads(Path(result.complete_path).read_text())
        rows = marker["post_run_assertions"]
        self.assertEqual([(row["id"], row["scope"]) for row in rows],
                         [("B1", "round1"), ("B1", "round2")])
        self.assertEqual(rows[1]["message"], "valid")

    def test_a_checks_run_before_calibration(self):
        with mock.patch.object(gp.barcode_decoder, "calibrate",
                               side_effect=AssertionError("calibrate ran before the A checks")):
            with self.assertRaises(barcode_detect.DetectionError) as caught:
                self.run_pre(detector=RealReportDetector(a_status="error"))
        self.assertIn("A5", str(caught.exception))
        self.assertTrue((self.root / "out" / "process" / gp.DETECTION_JSON_NAME).is_file())


class DecontaminationTest(PreprocessCase):
    decontamination = True

    def test_hook_statistic_keys_follow_the_hook(self):
        hook = load_hook("hook_keys")
        self.assertEqual(gp.HOOK_STATISTIC_KEYS, hook._STAT_KEYS)

    def test_filter_positive_pairs_are_withheld_and_recorded(self):
        result = self.run_pre()
        stats = gex_stats.read_pre_align_stats(result.process_dir)
        expected = self.expected_statistics()
        for key in ("number_of_reads", "reads_valid_barcode", "reads_tso_trim", "bc_edit_dist_NA"):
            self.assertEqual(stats[key], expected[key], key)
        self.assertEqual(stats["csm_gex_filter_positive_reads"], 2)
        self.assertEqual(stats["csm_gex_filter_positive_valid_barcode_reads"], 1)
        self.assertEqual(stats["csm_gex_filter_positive_invalid_barcode_reads"], 1)
        self.assertEqual(stats["csm_gex_filter_reads_examined"],
                         stats["number_of_reads"] - stats["reads_too_short"])
        self.assertEqual(
            stats["csm_gex_survivor_full_tso_trimmed_reads"]
            + stats["csm_gex_survivor_parse_17mer_trimmed_reads"]
            + stats["csm_gex_survivor_untrimmed_reads"],
            stats["reads_valid_barcode"],
        )
        self.assertEqual(stats["csm_gex_survivor_full_tso_trimmed_reads"], 1)
        self.assertEqual(stats["csm_gex_survivor_parse_17mer_trimmed_reads"], 2)
        names = [name for name, _s, _q in read_fastq(result.barcode_head)]
        self.assertEqual(len(names), stats["reads_valid_barcode"])
        manifest_path = self.root / "filter" / "S1" / "rejected_pairs.complete.json"
        manifest = json.loads(manifest_path.read_text())
        self.assertEqual(manifest["rejected_pair_count"], 2)
        self.assertEqual(manifest["barcode_evidence_rows"], 1)
        for key, value in manifest["statistics"].items():
            self.assertEqual(stats[key], value, key)
        with gzip.open(manifest["barcode_evidence"], "rt") as handle:
            rows = handle.read().splitlines()
        c1 = self.cells["c1"]
        bc_wells = "_".join(
            self.layout.rounds[rnd].by_sequence[seq].windzp for rnd, seq in zip((1, 2, 3), c1)
        )
        self.assertEqual(rows[1].split("\t")[1], bc_wells)
        marker = json.loads(Path(result.complete_path).read_text())
        self.assertEqual(Path(marker["decontamination"]["manifest"]).resolve(),
                         manifest_path.resolve())
        # a second run reuses outputs while the manifest is compatible
        self.assertTrue(self.run_pre(hook_name="hook_second").reused)

    def test_hook_outputs_do_not_depend_on_worker_count(self):
        contents = {}
        for workers in (1, 3):
            result = self.run_pre(f"w{workers}", workers=workers, chunk_pairs=9, reuse=False)
            manifest = json.loads(
                (self.root / "filter" / "S1" / "rejected_pairs.complete.json").read_text()
            )
            with gzip.open(manifest["rejected_r1"], "rb") as handle:
                rejected = handle.read()
            with gzip.open(manifest["barcode_evidence"], "rb") as handle:
                evidence = handle.read()
            contents[workers] = (
                Path(result.barcode_head).read_bytes(),
                Path(result.process_dir, "pre_align_stats.csv").read_bytes(),
                manifest["statistics"],
                manifest["ordered_read_id_sha256"],
                rejected,
                evidence,
            )
        self.assertEqual(contents[1], contents[3])

    def test_decision_logging_route_matches_the_compact_route(self):
        compact = self.run_pre("compact")
        compact_head = masked(compact.barcode_head)
        self.cfg["gex_decontamination"]["io"]["write_read_decisions"] = True
        self.write_config()
        logged = self.run_pre("logged")
        self.assertEqual(masked(logged.barcode_head), compact_head)
        self.assertEqual(logged.statistics, compact.statistics)
        manifest = json.loads(
            (self.root / "filter" / "S1" / "rejected_pairs.complete.json").read_text()
        )
        with gzip.open(manifest["filter_decisions"], "rt") as handle:
            decisions = handle.read().splitlines()
        examined = logged.statistics["csm_gex_filter_reads_examined"]
        self.assertGreaterEqual(len(decisions), examined)

    def test_hook_bound_to_another_output_directory_is_refused(self):
        hook = load_hook("hook_bound")
        self.run_pre("first", hook=hook)
        with self.assertRaises(gp.PreprocessError) as caught:
            self.run_pre("second", hook=hook, filter_dir="S2")
        self.assertIn("CSM_GEX_DECONTAM_OUTPUT_DIR", str(caught.exception))
        self.assertFalse((self.root / "filter" / "S2").exists())

    def test_hook_binding_and_manifest_checks(self):
        with mock.patch.dict(os.environ, {"CSM_GEX_DECONTAM_OUTPUT_DIR": str(self.root),
                                          "CSM_GEX_DECONTAM_RUN_ID": "run1"}):
            bound = SimpleNamespace(_LIBRARY="S1", _OUTPUT_DIR=self.root, _RUN_ID="run1")
            gp.check_hook_binding(bound, "S1")
            with self.assertRaisesRegex(gp.PreprocessError, "CSM_GEX_DECONTAM_LIBRARY"):
                gp.check_hook_binding(bound, "S2")
            with self.assertRaisesRegex(gp.PreprocessError, "CSM_GEX_DECONTAM_RUN_ID"):
                gp.check_hook_binding(SimpleNamespace(_RUN_ID="run0"), "S1")
            manifest = str(self.root / "rejected_pairs.complete.json")
            gp.check_hook_manifest(manifest, {"library": "S1"}, "S1")
            with self.assertRaisesRegex(gp.PreprocessError, "CSM_GEX_DECONTAM_LIBRARY"):
                gp.check_hook_manifest(manifest, {"library": "S1"}, "S2")
            with self.assertRaisesRegex(gp.PreprocessError, "CSM_GEX_DECONTAM_OUTPUT_DIR"):
                gp.check_hook_manifest(str(self.root / "x" / "m.json"), {"library": "S1"}, "S1")

    def test_environment_contract_is_checked(self):
        hook = load_hook("hook_env")
        with self.assertRaises(gp.PreprocessError) as caught:
            gp.run_preprocess(
                self.cfg, str(self.config_path), "S1", self.root / "out",
                settings_identity="s", genome_dir="g", reference_identity="r",
                detector=None, hook_module=hook,
            )
        self.assertIn("CSM_GEX_DECONTAM_CONFIG", str(caught.exception))
        self.cfg["gex_decontamination"]["existing_alignment"]["enabled"] = True
        with self.environment(), self.assertRaises(gp.PreprocessError) as caught:
            gp.run_preprocess(
                self.cfg, str(self.config_path), "S1", self.root / "out",
                settings_identity="s", genome_dir="g", reference_identity="r",
                detector=None, hook_module=hook,
            )
        self.assertIn("gex_decontamination.existing_alignment.enabled", str(caught.exception))


class CommandLineTest(PreprocessCase):
    def test_main_runs_and_reports_errors_with_exit_status(self):
        genome = self.root / "genome"
        genome.mkdir()
        (genome / "all_genes.csv").write_text("gene_id,gene_name,genome\n")
        (genome / "gene_info.json").write_text("{}\n")
        arguments = ["--config", str(self.config_path), "--library", "S1",
                     "--settings-identity", "cli", "--threads", "2"]
        with mock.patch.object(gp, "load_detector", return_value=None), \
                contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(gp.main(arguments), 0)
        self.assertTrue((self.root / "output" / "gex_S1" / "process" / gp.COMPLETE_NAME).is_file())
        stderr = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(stderr):
            self.assertEqual(gp.main(arguments[:2] + ["--library", "nope",
                                                       "--settings-identity", "x"]), 1)
        self.assertIn("nope", stderr.getvalue())

    def test_default_settings_identity_is_gex_alignment_s(self):
        from scripts import gex_alignment
        genome = self.root / "genome"
        genome.mkdir()
        (genome / "all_genes.csv").write_text("gene_id,gene_name,genome\n")
        (genome / "gene_info.json").write_text("{}\n")
        arguments = ["--config", str(self.config_path), "--library", "S1", "--threads", "1"]
        stderr = io.StringIO()
        with mock.patch.object(gp, "load_detector", return_value=None), \
                contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(stderr):
            self.assertEqual(gp.main(arguments), 0, stderr.getvalue())
        process = gex_alignment.library_output_dir(self.cfg, str(self.config_path), "S1") / "process"
        marker = json.loads((process / gp.COMPLETE_NAME).read_text())
        expected = gex_alignment.settings_identity(self.cfg, str(self.config_path), "S1")
        self.assertEqual(marker["settings_identity"], expected)
        definition = bl.read_run_definition(process)
        self.assertEqual(definition["settings_identity"], expected)


class ImportTest(unittest.TestCase):
    def test_sibling_imports_are_literal_statements(self):
        tree = ast.parse((ROOT / "scripts" / "gex_preprocess.py").read_text())
        names = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                names.update(alias.name for alias in node.names)
            elif isinstance(node, ast.ImportFrom) and node.module:
                names.add(node.module)
        for sibling in ("barcode_decoder", "barcode_layout", "fastq_inputs", "gex_stats",
                        "pipeline_config", "barcode_detect", "gex_grna_preprocess_hook",
                        "gex_alignment"):
            self.assertIn(f"scripts.{sibling}", names)
            self.assertIn(sibling, names)
        self.assertNotIn("importlib", names)

    def test_user_visible_text_cites_no_internal_document(self):
        """Verifier finding (wave 3b): help and runtime messages point to the shipped
        docs, not to the internal DESIGN.md."""
        out = io.StringIO()
        with contextlib.redirect_stdout(out), self.assertRaises(SystemExit):
            gp.main(["--help"])
        self.assertIn("--settings-identity", out.getvalue())
        self.assertNotIn("DESIGN.md", out.getvalue())
        self.assertIn("docs/MIGRATING_TO_V3.md", out.getvalue())
        with self.assertRaises(gp.PreprocessError) as caught:
            gp.run_preprocess({}, None, "C1", "out", settings_identity="", genome_dir="g",
                              reference_identity="r")
        self.assertIn("settings identity", str(caught.exception))
        self.assertNotIn("DESIGN.md", str(caught.exception))


class HelperTest(unittest.TestCase):
    def test_sequencing_index_follows_the_parse_rule(self):
        self.assertEqual(gp.sequencing_index(b"@r1 1:N:0:ACGT"), b"ACGT")
        self.assertIsNone(gp.sequencing_index(b"@r1 1:N:0:AAAA+CCCC"))
        self.assertIsNone(gp.sequencing_index(b"@r1"))
        self.assertIsNone(gp.sequencing_index(b"@r1 1:N:0:"))
        cache = {}
        self.assertEqual(gp.sequencing_index(b"@a 1:N:0:7", cache), b"7")
        self.assertEqual(gp.sequencing_index(b"@b 1:N:0:7", cache), b"7")

    def test_tso_window(self):
        self.assertEqual(gp.tso_trim_end(b"A" * 15 + TSO17.encode() + b"C"), 32)
        self.assertEqual(gp.tso_trim_end(b"A" * 16 + TSO17.encode() + b"C"), 0)
        self.assertEqual(gp.tso_trim_end(TSO17.encode() + TSO17.encode()), 17)

    def test_gzip_member_is_deterministic_and_readable(self):
        outputs = []
        for pieces in ([b"abc", b"def"], [b"abcdef"]):
            buffer = io.BytesIO()
            member = gp._GzipMember(buffer)
            for piece in pieces:
                member.write(piece)
            member.close()
            outputs.append(buffer.getvalue())
        self.assertEqual(gzip.decompress(outputs[0]), b"abcdef")
        self.assertEqual(outputs[0][4:8], b"\x00\x00\x00\x00")  # mtime 0
        self.assertEqual(outputs[0][3], 0)  # no file name

    def test_line_cutter(self):
        cutter = gp._LineCutter(io.BytesIO(b"1\n2\n3\n4\n5"))
        self.assertEqual(cutter.take(2), b"1\n2\n")
        self.assertEqual(cutter.take(4), b"3\n4\n5")
        self.assertEqual(cutter.take(4), b"")


if __name__ == "__main__":
    unittest.main()
