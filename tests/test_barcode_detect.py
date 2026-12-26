"""Tests of scripts/barcode_detect.py (DESIGN.md section 8, B2C sections 3.2, 3.5, 6.3).

Run from the repository root:
    python -B -m unittest discover -s tests -p test_barcode_detect.py

Every A check runs on small synthetic gzip FASTQs written by the test, with
barcode sets written to a scratch directory; every B assertion is tested as a
pure function.
"""

import contextlib
import dataclasses
import gzip
import io
import json
import math
import random
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

from scripts import barcode_decoder as bdec
from scripts import barcode_detect as bd
from scripts import barcode_layout as bl
from scripts import barcode_sets as bs
from scripts import gex_cell_calling as gcc
from scripts import pipeline_config as pc

LEGACY_PROCESS = Path(__file__).resolve().parent / "fixtures" / "barcode_v3" / "legacy_process"
LINKER_23 = "ATGAGGGGTCAG"
LINKER_12 = "TCCAACCACCTC"
WELLS = ["A1", "A2", "A3", "A4", "A5", "A6"]


def _pool(seed=7, size=60, distance=3):
    rng = random.Random(seed)
    chosen = []
    while len(chosen) < size:
        candidate = "".join(rng.choice("ACGT") for _ in range(8))
        if all(sum(a != b for a, b in zip(candidate, other)) >= distance for other in chosen):
            chosen.append(candidate)
    return chosen


POOL = _pool()
R1_T, R1_R = POOL[0:6], POOL[6:12]
L2, L3, L4 = POOL[12:18], POOL[18:24], POOL[24:30]


def revcomp(sequence):
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


class Synthetic(unittest.TestCase):
    """Scratch barcode sets, configs and FASTQ writers."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.sets_dir = self.root / "sets"
        self.sets_dir.mkdir()
        rows = [(1, w, "T", s, f"r1:{w}.T", i + 1) for i, (w, s) in enumerate(zip(WELLS, R1_T))]
        rows += [(1, w, "R", s, f"r1:{w}.R", i + 7) for i, (w, s) in enumerate(zip(WELLS, R1_R))]
        self.add_set("tst-R1", rows, (1,))
        for set_id, sequences in (("tst-L2", L2), ("tst-L3", L3), ("tst-L4", L4),
                                  ("tst-L2rc", [revcomp(s) for s in L2])):
            self.add_set(set_id, [(1, w, "L", s, f"{set_id}:{w}", i + 1)
                                  for i, (w, s) in enumerate(zip(WELLS, sequences))], (2, 3))
        self.rng = random.Random(11)

    def add_set(self, set_id, rows, rounds):
        bs.write_barcode_set(bs.make_barcode_set(set_id, rows, allowed_rounds=rounds),
                             self.sets_dir / f"{set_id}.tsv")

    def config(self, pairs, *, samples=None, excluded=None, round2="tst-L2",
               auto_detect=None, arm="gex", **layout):
        block = {
            "schema": 1, "read_structure": "v3",
            "round1": {"sets": ["tst-R1"]}, "round2": {"sets": [round2]},
            "round3": {"sets": ["tst-L3"]},
            "samples": samples or {"ctrl": "A1:A2", "drug": "A3:A4"},
        }
        block.update(layout)
        library = {"sublibrary_name": "S1",
                   f"{arm}_fastqs": [{"r1": r1, "r2": r2} for r1, r2 in pairs]}
        if excluded:
            library["excluded_round1_wells"] = {"wells": excluded, "reason": "other cell type"}
        cfg = {"paths": {"barcode_set_dirs": [str(self.sets_dir)]}, "barcode_layout": block,
               "libraries": [library]}
        if auto_detect:
            cfg["auto_detect"] = auto_detect
        return cfg

    def write_pair(self, name, *, n=3000, r1_wells=("A1", "A2", "A3", "A4"), r2_set=L2,
                   swap=False, shift=0, barcode_length=None, grna=False, r2_records=None,
                   cells=None):
        """``cells``: optional list of (Round-1 well, bc2, bc3); every read
        then comes from one of these cells instead of a random combination."""
        r1_path, r2_path = self.root / f"{name}_R1.fastq.gz", self.root / f"{name}_R2.fastq.gz"
        index = {w: i for i, w in enumerate(WELLS)}
        rng = self.rng
        cdna_reads, barcode_reads = [], []
        for _ in range(n):
            if cells:
                well, bc2, bc3 = rng.choice(cells)
            else:
                well = rng.choice(r1_wells)
                bc2, bc3 = rng.choice(r2_set), rng.choice(L3)
            bc1 = (R1_T if rng.random() < 0.5 else R1_R)[index[well]]
            umi = "".join(rng.choice("ACGT") for _ in range(10))
            barcode = "".join(rng.choice("ACGT") for _ in range(shift)) + \
                umi + bc3 + LINKER_23 + bc2 + LINKER_12 + bc1
            if barcode_length:
                barcode = barcode[:barcode_length]
            if grna:
                cdna = "".join(rng.choice("ACGT") for _ in range(7)) + bd.SPLIT_TSO + \
                    "".join(rng.choice("ACGT") for _ in range(40))
            else:
                cdna = "".join(rng.choice("ACGT") for _ in range(60))
            cdna_reads.append(cdna)
            barcode_reads.append(barcode)
        if swap:
            cdna_reads, barcode_reads = barcode_reads, cdna_reads
        for path, reads, mate, limit in ((r1_path, cdna_reads, 1, None),
                                         (r2_path, barcode_reads, 2, r2_records)):
            with gzip.open(path, "wt") as handle:
                for i, read in enumerate(reads[:limit]):
                    handle.write(f"@read{i} {mate}:N:0\n{read}\n+\n{'I' * len(read)}\n")
        return str(r1_path), str(r2_path)

    def detect(self, cfg, arm="gex", pairs=None):
        layout = bl.load_layout(cfg, None, "S1", quiet=True)
        entry = cfg["libraries"][0][f"{arm}_fastqs"]
        pairs = pairs or [(item["r1"], item["r2"]) for item in entry]
        return bd.run_detection(cfg, None, "S1", arm, pairs, layout)

    def results(self, report, check_id, scope=None):
        return [r for r in report.results if r.id == check_id and (scope is None or r.scope == scope)]

    def status(self, report, check_id, scope=None):
        return {r.status for r in self.results(report, check_id, scope)}


class DetectionPositiveTest(Synthetic):
    def test_correct_layout_passes_every_check(self):
        cfg = self.config([self.write_pair("ok")])
        report = self.detect(cfg)
        problems = [r.line() for r in report.results if r.status not in ("ok", "skipped")]
        self.assertEqual(problems, [])
        self.assertEqual(report.verdict, "ok")
        for check_id in ("A1", "A2", "A3", "A3b", "A4", "A4b", "A5", "A6", "A7", "A9"):
            self.assertEqual(self.status(report, check_id), {"ok"}, check_id)
        report.raise_if_blocking()

    def test_grna_arm_passes_with_tso_and_skips_cross_arm_without_step1a(self):
        cfg = self.config([self.write_pair("g", grna=True)], arm="grna")
        report = self.detect(cfg, arm="grna")
        self.assertEqual(self.status(report, "A9"), {"ok"})
        self.assertEqual(self.status(report, "A8"), {"skipped"})
        self.assertEqual(report.verdict, "ok")

    def test_report_files_and_run_definition_record(self):
        cfg = self.config([self.write_pair("ok")])
        report = self.detect(cfg)
        json_path, text_path = report.write(self.root / "out" / "d.json", self.root / "out" / "d.txt")
        payload = json.loads(Path(json_path).read_text())
        self.assertEqual(payload["verdict"], "ok")
        self.assertIn("[A5] ok", Path(text_path).read_text())
        record = report.run_definition_record(json_path)
        self.assertEqual(set(record), set(bl.DETECTION_RECORD_KEYS) | set(bl.DETECTION_OPTIONAL_KEYS))
        # DESIGN.md 18.2 item 6: thresholds in force; none differ from the defaults here.
        self.assertEqual(record["auto_detect_overrides"], {})
        self.assertEqual(payload["auto_detect_overrides"], {})

    def test_thresholds_in_force_are_recorded(self):
        """DESIGN.md 18.2 item 6: every auto_detect key off its default is recorded
        as auto_detect_overrides in the pre-run and post-run QC records."""
        auto = {"allow_small_input": True, "min_contig_fraction": 0.4,
                "min_valid_fraction": {"grna": 0.5}, "called_over_loaded_range": [0.05, 0.9],
                "min_linker_ratio": 3}   # equal to the default 3.0: not an override
        cfg = self.config([self.write_pair("ok")], auto_detect=auto)
        expected = {"allow_small_input": True, "min_contig_fraction": 0.4,
                    "min_valid_fraction": {"gex": 0.3, "grna": 0.5},
                    "called_over_loaded_range": [0.05, 0.9]}
        self.assertEqual(pc.auto_detect_overrides(cfg), expected)
        report = self.detect(cfg)
        json_path, text_path = report.write(self.root / "o" / "d.json", self.root / "o" / "d.txt")
        self.assertEqual(json.loads(Path(json_path).read_text())["auto_detect_overrides"], expected)
        self.assertIn("min_contig_fraction", Path(text_path).read_text())
        self.assertEqual(report.run_definition_record(json_path)["auto_detect_overrides"], expected)
        post = bd.assertion_report([], library="S1", arm="gex", cfg=cfg)
        self.assertEqual(post.to_dict()["auto_detect_overrides"], expected)

    def test_disabled_detection_runs_nothing(self):
        cfg = self.config([self.write_pair("ok", n=50)], auto_detect={"enabled": False})
        report = self.detect(cfg)
        self.assertEqual(report.results, [])
        self.assertEqual(report.verdict, "disabled")


class DetectionNegativeTest(Synthetic):
    def test_a1_truncated_mate(self):
        cfg = self.config([self.write_pair("t", n=200, r2_records=150)],
                          auto_detect={"allow_small_input": True})
        report = self.detect(cfg)
        self.assertEqual(self.status(report, "A1"), {"error"})
        self.assertIn("differ in length", self.results(report, "A1")[0].message)

    def test_a1b_lane_from_another_sublibrary(self):
        first = self.write_pair("lane1", r1_wells=("A1", "A2"))
        second = self.write_pair("lane2", r1_wells=("A3", "A4"))
        cfg = self.config([first, second])
        report = self.detect(cfg)
        self.assertEqual(self.status(report, "A1b"), {"error"})
        same = self.detect(self.config([first, self.write_pair("lane3", r1_wells=("A1", "A2"))]))
        self.assertEqual(self.status(same, "A1b"), {"ok"})

    def test_a1b_evenly_loaded_plate_passes_on_sampling_noise(self):
        # Every Round-1 well is a sample well and loading is even: pair 0 has
        # no between-well spread, so the correlation is noise; the distance
        # rule must still accept a second lane of the same library.
        samples = {"ctrl": "A1:A3", "drug": "A4:A6"}
        first = self.write_pair("even1", r1_wells=tuple(WELLS))
        second = self.write_pair("even2", r1_wells=tuple(WELLS))
        report = self.detect(self.config([first, second], samples=samples))
        a1b = self.results(report, "A1b")[0]
        self.assertEqual(a1b.status, "ok", a1b.line())
        self.assertLessEqual(a1b.observed["distance"],
                             pc.AUTO_DETECT_SPEC["lane_noise_factor"][0]
                             * a1b.observed["sampling_noise_distance"])
        self.assertEqual(a1b.threshold["noise_factor"], 2.0)
        # The A1b constants are auto_detect keys: a stricter noise factor and
        # a lower dispersion gate are read from the config.
        strict = self.detect(self.config([first, second], samples=samples,
                                         auto_detect={"lane_noise_factor": 1e-9,
                                                      "lane_min_dispersion": 1e9}))
        strict_a1b = self.results(strict, "A1b")[0]
        self.assertEqual(strict_a1b.status, "error", strict_a1b.line())
        self.assertEqual(strict_a1b.threshold["noise_factor"], 1e-9)
        self.assertIn("auto_detect.lane_noise_factor", strict_a1b.message)
        other = self.write_pair("half", r1_wells=("A1", "A2", "A3"))
        self.assertEqual(self.status(self.detect(self.config([first, other], samples=samples)),
                                     "A1b"), {"error"})

    def test_a1b_pure_noise_has_low_correlation_but_passes(self):
        layout = bl.load_layout(self.config([("x", "y")]), None, "S1", quiet=True)
        span = layout.read_structure.rounds[1]

        def reads(counts):
            out = []
            for wind, count in counts.items():
                sequence = next(r.sequence for r in layout.rounds[1].barcode_rows if r.wind == wind)
                read = bytearray(b"N" * layout.read_structure.length)
                read[span[0]:span[1]] = sequence.encode()
                out += [bytes(read)] * count
            return out

        options = pc.auto_detect_options({})
        # Equal wells in pair 0, a +-1.5 % wobble in the lane: correlation is
        # meaningless (pair 0 has zero spread) and the distance is far below noise.
        pair0 = bd.PairSample(0, "a", "b", barcode=reads({w: 4000 for w in range(1, 7)}))
        lane = bd.PairSample(1, "c", "d", barcode=reads({1: 1015, 2: 985, 3: 1000, 4: 1000,
                                                         5: 1000, 6: 1000}))
        pair0.cdna, lane.cdna = list(pair0.barcode), list(lane.barcode)
        result = bd.check_lane_correlation([pair0, lane], layout, options, arm="gex")[0]
        self.assertIsNone(result.observed["correlation"])
        self.assertEqual(result.status, "ok")

    def test_a1b_insufficient_names_other_pair_records(self):
        cfg = self.config([self.write_pair("big"), self.write_pair("small", n=200)])
        a1b = self.results(self.detect(cfg), "A1b")[0]
        self.assertEqual(a1b.status, "insufficient")
        self.assertIn("auto_detect.other_pair_records", a1b.remedy)
        layout = bl.load_layout(cfg, None, "S1", quiet=True)
        options = dict(pc.auto_detect_options({}), other_pair_records=100)
        # 4 sample wells x (T + R) = 8 declared Round-1 barcodes x 50.
        self.assertEqual(bd.other_pair_records(layout, options), 400)

    def test_a4_round_matching_no_set_reports_once_and_a5_skips(self):
        unknown = POOL[40:46]
        cfg = self.config([self.write_pair("none", r2_set=unknown)])
        report = self.detect(cfg)
        a4 = self.results(report, "A4", "round 2")[0]
        self.assertEqual(a4.status, "error")
        self.assertIn("no barcode of the declared sets or of any library set", a4.message)
        self.assertNotIn("library set tst-", a4.message)  # no per-set noise messages
        self.assertEqual(self.status(report, "A5", "round 2"), {"skipped"})
        # Rounds 1 and 3: too few reads have an exact Round-2 barcode for A4b.
        self.assertEqual(self.status(report, "A4b", "round 1"), {"skipped"})
        self.assertEqual(self.status(report, "A4b", "round 3"), {"skipped"})
        self.assertEqual(self.status(report, "A4b", "round 2"), {"error"})
        self.assertEqual(report.verdict, "error")

    def test_a4_same_sequence_set_warns(self):
        self.add_set("tst-L2dup", [(1, w, "L", s, f"dup:{w}", i + 1)
                                   for i, (w, s) in enumerate(zip(WELLS, reversed(L2)))], (2, 3))
        report = self.detect(self.config([self.write_pair("dup")]))
        a4 = self.results(report, "A4", "round 2")[0]
        self.assertEqual(a4.status, "warn", a4.line())
        self.assertIn("tst-L2", a4.message)
        self.assertIn("tst-L2dup", a4.message)
        self.assertEqual(self.status(report, "A4", "round 3"), {"ok"})

    def test_a2_swapped_read_roles(self):
        cfg = self.config([self.write_pair("swap", swap=True)])
        report = self.detect(cfg)
        a2 = self.results(report, "A2")[0]
        self.assertEqual(a2.status, "error")
        self.assertTrue(a2.observed["best_alternative"].startswith("R1"))
        self.assertIn("gex_fastqs", a2.remedy)
        self.assertEqual(report.verdict, "error")
        with self.assertRaises(bd.DetectionError):
            report.raise_if_blocking()

    def test_a3_shifted_structure(self):
        cfg = self.config([self.write_pair("shift", shift=2)])
        report = self.detect(cfg)
        a3 = self.results(report, "A3")[0]
        self.assertEqual(a3.status, "error")
        self.assertIn("shift +2", a3.observed["best_alternative"])

    def test_a2_a3_attribution_names_the_primary_check(self):
        """DESIGN.md 18.2 item 4: when A2 and A3 both fail, the check whose
        alternative family holds the linker is primary; the other keeps its
        status, its message begins "follows from" and its remedy points there."""
        swapped = self.detect(self.config([self.write_pair("swap", swap=True)]))
        a2, a3 = self.results(swapped, "A2")[0], self.results(swapped, "A3")[0]
        self.assertEqual((a2.status, a3.status), ("error", "error"))
        self.assertFalse(a2.message.startswith("follows from"), a2.line())
        self.assertEqual(a2.observed["primary"], "A2")
        self.assertIn("swapped R1/R2", a2.remedy)
        self.assertTrue(a3.message.startswith("follows from A2"), a3.line())
        self.assertTrue(a3.remedy.startswith("see A2:"), a3.remedy)
        self.assertIn("swapped R1/R2", a3.remedy)
        self.assertNotIn("barcode_layout.read_structure", a3.remedy)
        # v2 declared on v3 reads: the linker sits on R2 under another chemistry -> A3.
        wrong = self.detect(self.config([self.write_pair("v2")], read_structure="v2"))
        a2, a3 = self.results(wrong, "A2")[0], self.results(wrong, "A3")[0]
        self.assertEqual((a2.status, a3.status), ("error", "error"))
        self.assertFalse(a3.message.startswith("follows from"), a3.line())
        self.assertIn("barcode_layout.read_structure", a3.remedy)
        self.assertTrue(a2.message.startswith("follows from A3"), a2.line())
        self.assertTrue(a2.remedy.startswith("see A3:"), a2.remedy)
        self.assertNotIn("swapped", a2.remedy)
        # A shifted structure: same read, another offset -> A3.
        shifted = self.detect(self.config([self.write_pair("shift", shift=2)]))
        self.assertTrue(self.results(shifted, "A2")[0].message.startswith("follows from A3"))
        # No family holds the linker: both errors, neither attributed.
        layout = bl.load_layout(self.config([("x", "y")]), None, "S1", quiet=True)
        rng = random.Random(5)
        noise = [bytes(rng.choice(b"ACGT") for _ in range(80)) for _ in range(400)]
        sample = bd.PairSample(0, "a", "b", cdna=list(noise), barcode=list(reversed(noise)))
        results = bd.check_read_structure([sample], layout, pc.auto_detect_options({}), arm="gex")
        self.assertEqual([r.status for r in results], ["error", "error"])
        for result in results:
            self.assertFalse(result.message.startswith("follows from"), result.line())
            self.assertNotIn("primary", result.observed)

    def test_a4_suggestions_are_ordered_by_reads_explained(self):
        heavy, light = POOL[30:36], POOL[36:42]
        self.add_set("tst-Lz", [(1, w, "L", s, f"z:{w}", i + 1) for i, (w, s) in enumerate(zip(WELLS, heavy))],
                     (2, 3))
        self.add_set("tst-La", [(1, w, "L", s, f"a:{w}", i + 1) for i, (w, s) in enumerate(zip(WELLS, light))],
                     (2, 3))
        pair = self.write_pair("order", n=6000, r2_set=L2 + heavy * 3 + light)
        a4 = self.results(self.detect(self.config([pair])), "A4", "round 2")[0]
        self.assertEqual(a4.status, "error", a4.line())
        self.assertLess(a4.message.index("library set tst-Lz"), a4.message.index("library set tst-La"))
        self.assertEqual(list(a4.observed["undeclared_occupied"]), ["tst-Lz", "tst-La"])

    def test_altered_declared_row_is_named_before_any_set_suggestion(self):
        # The declared Round-2 set is tst-L2 with well A5 edited by one base; the
        # reads carry the true sequence, which only tst-L2 (undeclared) holds.
        true = L2[4]
        altered = ("A" if true[0] != "A" else "C") + true[1:]
        sequences = list(L2)
        sequences[4] = altered
        self.add_set("tst-L2alt", [(1, w, "L", s, f"alt:{w}", i + 1)
                                   for i, (w, s) in enumerate(zip(WELLS, sequences))], (2, 3))
        report = self.detect(self.config([self.write_pair("altered")], round2="tst-L2alt"))
        for check_id in ("A4", "A4b"):
            result = self.results(report, check_id, "round 2")[0]
            self.assertEqual(result.status, "error", result.line())
            text = f"sequence {altered} of declared set tst-L2alt (well A5) may be altered"
            self.assertIn(text, result.message)
            self.assertIn(true, result.message)
            self.assertEqual(result.observed["altered_declared_row"]["well"], "A5")
            self.assertEqual(result.observed["altered_declared_row"]["hamming"], 1)
            self.assertTrue(result.remedy.startswith("check the row of well A5 in the set file of tst-L2alt"))
        a4 = self.results(report, "A4", "round 2")[0]
        self.assertLess(a4.message.index("may be altered"), a4.message.index("library set tst-L2 "))
        # A set that is simply wrong (no empty declared well near the reads) gets no such message.
        wrong = self.detect(self.config([self.write_pair("w")], round2="tst-L4"))
        self.assertNotIn("may be altered", self.results(wrong, "A4", "round 2")[0].message)

    def test_a3b_truncated_barcode_read(self):
        cfg = self.config([self.write_pair("short", barcode_length=50)])
        report = self.detect(cfg)
        self.assertEqual(self.status(report, "A3b"), {"error"})
        # The Round-1 window lies beyond the read end: A4b must not report the
        # empty window as an abundant barcode outside the whitelist (validation
        # 2026-12-25, case truncated_barcode_read); it is not evaluated.
        a4b = self.results(report, "A4b", "round 1")[0]
        self.assertEqual(a4b.status, "skipped", a4b.line())
        self.assertNotIn("unexplained", a4b.observed)

    def test_a4_wrong_whitelist(self):
        cfg = self.config([self.write_pair("wrong")], round2="tst-L4")
        report = self.detect(cfg)
        a4 = self.results(report, "A4", "round 2")[0]
        self.assertEqual(a4.status, "error")
        self.assertIn("tst-L4", a4.message)
        self.assertIn("tst-L2", a4.observed["undeclared_occupied"])
        self.assertEqual(self.status(report, "A4b", "round 2"), {"error"})
        self.assertEqual(self.status(report, "A4", "round 3"), {"ok"})
        self.assertEqual(self.status(report, "A4b", "round 1"), {"skipped"})

    def test_a4b_unexplained_barcode_in_no_library_set(self):
        unknown = POOL[40:46]
        cfg = self.config([self.write_pair("unknown", r2_set=L2[:3] + unknown[:3])])
        report = self.detect(cfg)
        a4b = self.results(report, "A4b", "round 2")[0]
        self.assertEqual(a4b.status, "error")
        found = {item["sequence"] for item in a4b.observed["unexplained"]}
        self.assertEqual(found, set(unknown[:3]))

    def test_a4_wrong_sample_wells_blames_the_wells_not_the_set(self):
        # Reads in A1-A4, samples declared on A5-A6 (validation 2026-12-25,
        # case wrong_sample_wells): A4(i) still fails, but its message must say
        # that the set fits and the declared wells do not; A5 reports the wells.
        cfg = self.config([self.write_pair("ws")], samples={"ctrl": "A5", "drug": "A6"})
        report = self.detect(cfg)
        a4 = self.results(report, "A4", "round 1")[0]
        self.assertEqual(a4.status, "error", a4.line())
        self.assertNotIn("wrong set or wrong round", a4.message)
        self.assertIn("the set fits", a4.message)
        self.assertIn("barcode_layout.samples", a4.message)
        self.assertIn("barcode_layout.samples", a4.remedy)
        self.assertEqual(self.status(report, "A5", "round 1"), {"error"})
        # A set that does not fit anywhere keeps the set message.
        wrong = self.detect(self.config([self.write_pair("w4")], round2="tst-L4"))
        a4_wrong = self.results(wrong, "A4", "round 2")[0]
        self.assertIn("wrong set or wrong round", a4_wrong.message)

    def test_a5_occupied_undeclared_round1_well_is_an_error(self):
        cfg = self.config([self.write_pair("extra", r1_wells=("A1", "A2", "A3", "A4", "A5"))])
        report = self.detect(cfg)
        a5 = self.results(report, "A5", "round 1")[0]
        self.assertEqual(a5.status, "error")
        self.assertIn("excluded_round1_wells", a5.message)
        self.assertEqual(a5.observed["undeclared_occupied"], ["A5"])

    def test_a5_occupied_excluded_well_passes(self):
        cfg = self.config([self.write_pair("excl", r1_wells=("A1", "A2", "A3", "A4", "A5"))],
                          excluded="A5")
        report = self.detect(cfg)
        a5 = self.results(report, "A5", "round 1")[0]
        self.assertEqual(a5.status, "ok")
        self.assertEqual(a5.observed["excluded_wells"], {"A5": "occupied"})

    def test_a5_empty_sample_well(self):
        cfg = self.config([self.write_pair("empty")], samples={"ctrl": "A1:A2", "drug": "A3:A6"})
        a5 = self.results(self.detect(cfg), "A5", "round 1")[0]
        self.assertEqual(a5.status, "error")
        self.assertEqual(a5.observed["sample_empty"], ["A5", "A6"])

    def test_a5_round2_undeclared_occupied_warns_or_errors(self):
        pair = self.write_pair("r2")
        cfg = self.config([pair], round2={"sets": ["tst-L2"], "wells": "A1:A4"})
        cfg["barcode_layout"]["round2"] = {"sets": ["tst-L2"], "wells": "A1:A4"}
        self.assertEqual(self.status(self.detect(cfg), "A5", "round 2"), {"warn"})
        cfg["barcode_layout"]["restrict_to_declared_wells"] = True
        self.assertEqual(self.status(self.detect(cfg), "A5", "round 2"), {"error"})

    def test_a6_geometry(self):
        layout = bl.load_layout(self.config([("x", "y")]), None, "S1", quiet=True)
        self.assertEqual(bd.check_whitelist_geometry(layout).status, "ok")
        strict = dataclasses.replace(layout, min_hamming=8)
        result = bd.check_whitelist_geometry(strict)
        self.assertEqual(result.status, "error")
        self.assertIn("barcode_layout.min_hamming", result.message)

    def test_a7_reverse_complemented_set(self):
        cfg = self.config([self.write_pair("rc")], round2="tst-L2rc")
        a7 = self.results(self.detect(cfg), "A7", "round 2")[0]
        self.assertEqual(a7.status, "error")
        self.assertGreater(a7.observed["reverse_complement"], 0.5)

    def test_a9_grna_reads_in_the_gex_arm(self):
        cfg = self.config([self.write_pair("gx", grna=True)])
        self.assertEqual(self.status(self.detect(cfg), "A9"), {"error"})
        # The offset is auto_detect.grna_tso_offset: looked for elsewhere, the
        # gRNA TSO of these reads is not found and the GEX arm passes A9.
        moved = self.config([self.write_pair("gx2", grna=True)],
                            auto_detect={"grna_tso_offset": 40})
        a9 = self.results(self.detect(moved), "A9")[0]
        self.assertEqual(a9.status, "ok", a9.line())
        self.assertIn("offset 40+-1", a9.message)
        cfg = self.config([self.write_pair("gg")], arm="grna")
        self.assertEqual(self.status(self.detect(cfg, arm="grna"), "A9"), {"error"})

    def test_insufficient_input_blocks_unless_allowed(self):
        pair = self.write_pair("tiny", n=40)
        report = self.detect(self.config([pair]))
        self.assertIn("insufficient", self.status(report, "A5"))
        self.assertIn("insufficient", self.status(report, "A4b"))
        self.assertTrue(report.blocking())
        allowed = self.detect(self.config([pair], auto_detect={"allow_small_input": True}))
        self.assertFalse(allowed.blocking())
        self.assertTrue(any("allow_small_input" in item for item in allowed.overrides))

    def test_on_mismatch_warn_records_overrides(self):
        cfg = self.config([self.write_pair("swap", swap=True)], auto_detect={"on_mismatch": "warn"})
        report = self.detect(cfg)
        self.assertEqual(report.blocking(), [])
        self.assertEqual(report.verdict, "warn")
        self.assertTrue(any(item.startswith("A2") for item in report.overrides))
        report.raise_if_blocking()


class SampleTest(Synthetic):
    def test_window_and_tail(self):
        r1, r2 = self.write_pair("w", n=50)
        options = {"sample_head_records": 5, "sample_window_first_record": 20,
                   "sample_window_records": 10, "other_pair_records": 3}
        sample = bd.read_detection_sample([(r1, r2), (r1, r2)], options)
        self.assertEqual(sample[0].n, 15)
        self.assertEqual(sample[0].window_first_record, 20)
        self.assertEqual(sample[1].n, 3)
        short_r1, short_r2 = self.write_pair("s", n=25)
        sample = bd.read_detection_sample([(short_r1, short_r2)], options)
        self.assertEqual(sample[0].n, 15)
        self.assertEqual(sample[0].window_first_record, 15)

    def test_missing_file_is_an_a1_error(self):
        sample = bd.read_detection_sample([(str(self.root / "no_R1.fastq.gz"),
                                            str(self.root / "no_R2.fastq.gz"))],
                                          pc.auto_detect_options({}))
        result = bd.check_pairing(sample, arm="gex")[0]
        self.assertEqual(result.status, "error")


class CrossArmTest(Synthetic):
    def test_a8_identity(self):
        cfg = self.config([("x", "y")])
        gex = bl.load_layout(cfg, None, "S1", quiet=True)
        self.assertEqual(bd.check_cross_arm_identity(gex, gex).status, "ok")
        other = bl.load_layout(self.config([("x", "y")], samples={"ctrl": "A1:A3"}), None, "S1",
                               quiet=True)
        result = bd.check_cross_arm_identity(other, gex)
        self.assertEqual(result.status, "error")
        self.assertIn("Round-1 wells", result.message)
        changed = bl.load_layout(self.config([("x", "y")], round2="tst-L4"), None, "S1", quiet=True)
        self.assertEqual(bd.check_cross_arm_identity(changed, gex).status, "error")

    def test_a8b_old_fields_are_recorded_and_do_not_decide(self):
        """DESIGN.md 18.6 item 8: the share-based fields stay and decide nothing.
        Six cells and no cell bound: the pairing rule cannot decide (a warning at
        Step 2), whatever the old share says."""
        firsts, seconds = POOL[0:6], POOL[12:18]
        gex = {(a, b, "C"): 10 for a, b in zip(firsts, seconds)}
        grna = {(a, b, "C"): 5 for a, b in zip(firsts, seconds)}
        result = bd.check_arm_concordance(grna, gex)
        self.assertEqual((result.observed["share"], result.observed["chance"],
                          result.observed["chance_corrected_share"]), (1.0, 0.0, 1.0))
        self.assertEqual(result.observed["not_judged"], list(bd.A8B_OLD_FIELDS))
        self.assertEqual((result.status, result.observed["decision"], result.observed["insufficient_reason"]),
                         ("warn", "insufficient", "no_cell_bound"))
        self.assertIn("insufficient_at_step2", result.observed["warnings"])
        unrelated = {(a, b, "C"): 5 for a, b in zip(firsts, reversed(seconds))}
        wrong = bd.check_arm_concordance(unrelated, gex)
        self.assertLess(wrong.observed["chance_corrected_share"], 0.30)   # an error under the retired rule
        self.assertEqual(wrong.status, "warn")
        one = bd.check_arm_concordance({("A", "B", "C"): 3}, gex)
        self.assertIsNone(one.observed["share"])
        self.assertEqual(one.observed["round1_wells"], 1)
        json.dumps(one.to_dict(), allow_nan=False)

    def test_a8b_ambient_reads_covering_the_space_do_not_fail_a_correct_pair(self):
        firsts, middles, lasts = sorted(POOL[0:4]), POOL[12:22], POOL[22:32]
        space = [(a, b, c) for a in firsts for b in middles for c in lasts]
        # Cells only on the 1st and 3rd Round-1 sequence, so the permutation
        # (next sequence in sorted order) never lands on a cell.
        cells = [(firsts[2 * (i % 2)], middles[i % 10], lasts[(i // 2) % 10]) for i in range(20)]
        other_cells = [(a, b, lasts[(lasts.index(c) + 1) % 10]) for a, b, c in cells]
        gex = calibration({t: 2 for t in space} | {t: 62 for t in cells})
        self.assertEqual(gex.threshold, 5)
        grna = {t: 1 for t in space} | {t: 31 for t in cells}
        wrong = {t: 1 for t in space} | {t: 31 for t in other_cells}
        # GEX count above zero saturates: every triple is a GEX "cell" (old
        # permuted share 1.0); 400 GEX barcodes against a cell bound of 20 are
        # not a set of cells, so A8b warns with its own reason (18.6 item 6).
        saturated = bd.check_arm_concordance(grna, gex.counts, gex_threshold=0, cell_bound=20)
        self.assertAlmostEqual(saturated.observed["permuted_share"], 1.0)
        self.assertEqual((saturated.status, saturated.observed["warnings"]), ("warn", ["sets_exceed_cell_bound"]))
        good = bd.check_arm_concordance(grna, gex, cell_bound=20, cell_bound_source="loaded_cells")
        self.assertEqual(good.status, "ok", good.line())
        self.assertEqual(good.threshold["gex_count_above"], 5)
        self.assertEqual((good.observed["sets"]["D"]["overlap"], good.observed["sets"]["D"]["n_b"]), (20, 20))
        bad = bd.check_arm_concordance(wrong, gex, cell_bound=20, cell_bound_source="loaded_cells")
        self.assertEqual(bad.status, "error", bad.line())
        self.assertIn("libraries[].gex_prefix", bad.remedy)

    def test_a8b_records_share_chance_and_corrected_share(self):
        firsts, seconds = POOL[0:6], POOL[12:18]
        gex = {(a, b, "C"): 10 for a, b in zip(firsts, seconds)}
        grna = {(a, b, "C"): 5 for a, b in zip(firsts, seconds)}
        result = bd.check_arm_concordance(grna, gex)
        self.assertEqual(result.observed["share"], 1.0)
        self.assertEqual(result.observed["chance"], 0.0)
        self.assertEqual(result.observed["chance_corrected_share"], 1.0)
        self.assertNotIn("min_arm_concordance_ratio", result.threshold)
        # Half of the gRNA reads on GEX cells, none by chance: e = 0.4 (a warning of the
        # retired rule) is recorded; the retired levels are no longer named as levels.
        half = {(a, b, "C"): 4 for a, b in zip(firsts, seconds)}
        half.update({(a, b, "G"): 6 for a, b in zip(firsts, seconds)})
        warned = bd.check_arm_concordance(half, gex)
        self.assertAlmostEqual(warned.observed["chance_corrected_share"], 0.4)
        self.assertNotIn("auto_detect.warn_arm_concordance", warned.message)
        self.assertEqual(warned.threshold["retired_keys_not_judged"],
                         {"min_arm_concordance": 0.30, "warn_arm_concordance": 0.50})

    def test_a8b_one_round1_well_with_t_and_r_is_one_well(self):
        """Round 1 has a T and an R barcode per well: the old permutation needs
        two wells (round1_wells 1, no share), and the pairing statistic
        collapses T and R of a well to one well triple."""
        layout = bl.load_layout(self.config([("x", "y")], samples={"ctrl": "A1"}), None, "S1",
                                quiet=True)
        cells = [(L2[i], L3[i]) for i in range(4)]
        gex = {(first, b, c): 20 for first in (R1_T[0], R1_R[0]) for b, c in cells}
        grna = {(first, b, c): 5 for first in (R1_T[0], R1_R[0]) for b, c in cells}
        bare = bd.check_arm_concordance(grna, gex)  # no layout: each sequence its own well
        self.assertEqual(bare.observed["chance"], 1.0)
        self.assertEqual(bare.observed["sets"]["R"]["n_a"], 8)
        result = bd.check_arm_concordance(grna, gex, layout=layout)
        self.assertEqual((result.observed["round1_wells"], result.observed["share"]), (1, None))
        self.assertEqual((result.observed["sets"]["R"]["n_a"], result.observed["sets"]["R"]["overlap"]), (4, 4))
        self.assertEqual(result.status, "warn", result.line())

    def test_a8b_permutes_over_wells_keeping_the_primer_type(self):
        layout = bl.load_layout(self.config([("x", "y")]), None, "S1", quiet=True)
        rotation, n_wells = bd._round1_rotation(R1_T[:2] + R1_R[:2], layout)
        self.assertEqual(n_wells, 2)
        self.assertEqual(rotation, {R1_T[0]: R1_T[1], R1_T[1]: R1_T[0],
                                    R1_R[0]: R1_R[1], R1_R[1]: R1_R[0]})
        # Two wells, each cell read through both its T and its R barcode: a
        # correct pairing passes and its chance share is zero.
        cells = {0: [(L2[0], L3[0]), (L2[1], L3[1])], 1: [(L2[2], L3[2]), (L2[3], L3[3])]}
        gex = {(primer[w], b, c): 20 for w, pairs in cells.items() for b, c in pairs
               for primer in (R1_T, R1_R)}
        grna = {key: 5 for key in gex}
        result = bd.check_arm_concordance(grna, gex, layout=layout)
        self.assertEqual(result.observed["chance"], 0.0)
        self.assertEqual(result.observed["round1_wells"], 2)
        # Four cells, each read through T and R: four well triples on each side.
        self.assertEqual((result.observed["sets"]["R"]["n_a"], result.observed["sets"]["R"]["overlap"]), (4, 4))

    def test_chance_corrected_share(self):
        self.assertAlmostEqual(bd.chance_corrected_share(0.80, 0.32), 0.48 / 0.68)
        self.assertEqual(bd.chance_corrected_share(0.32, 0.32), 0.0)
        self.assertLess(bd.chance_corrected_share(0.1, 0.32), 0.0)
        self.assertEqual(bd.chance_corrected_share(1.0, 1.0), 0.0)

    def test_a8b_small_space_with_much_ambient_rna(self):
        """96 x 24 x 24 space, 30 % ambient: the wave-1 case (0.80 against 0.32).

        The old fields are recorded as before (chance-corrected share 0.5 or
        more for the correct pairing, below 0.30 for the wrong one). Under the
        pairing rule the calibration sets hold about 18,000 barcodes against a
        cell bound of 7,000: not sets of cells, so both are a warning with the
        reason sets_exceed_cell_bound, never an error (DESIGN.md 18.6 item 6;
        the evidence alone would call the correct pairing error).
        """
        import numpy as np
        rng = np.random.default_rng(1)
        d1, d2, d3 = 96, 24, 24
        space = d1 * d2 * d3

        def library(cells, n=750_000, ambient=0.30):
            counts = {}
            per_cell = rng.multinomial(int(n * (1 - ambient)), np.full(len(cells), 1 / len(cells)))
            for cell, k in zip(cells, per_cell):
                if k:
                    counts[int(cell)] = counts.get(int(cell), 0) + int(k)
            values, k = np.unique(rng.integers(0, space, int(n * ambient)), return_counts=True)
            for cell, kk in zip(values, k):
                counts[int(cell)] = counts.get(int(cell), 0) + int(kk)
            return {(f"r{c // (d2 * d3):03d}", f"m{c // d3 % d2:02d}", f"l{c % d3:02d}"): v
                    for c, v in counts.items()}

        cells = rng.choice(space, 7000, replace=False)
        other = rng.choice(space, 7000, replace=False)
        gex = calibration(library(cells))
        right = bd.check_arm_concordance(library(cells), gex, cell_bound=7000, cell_bound_source="loaded_cells")
        wrong = bd.check_arm_concordance(library(other), gex, cell_bound=7000, cell_bound_source="loaded_cells")
        self.assertGreater(right.observed["chance"], 0.2)  # high chance overlap
        self.assertLess(right.observed["share"], 3 * right.observed["chance"])  # old rule fails
        self.assertGreaterEqual(right.observed["chance_corrected_share"], 0.5)
        self.assertLess(wrong.observed["chance_corrected_share"], 0.30)
        for result in (right, wrong):
            self.assertGreater(result.observed["sets"]["D"]["n_a"], 7000)
            self.assertEqual((result.status, result.observed["warnings"]), ("warn", ["sets_exceed_cell_bound"]),
                             result.line())
            self.assertEqual(result.observed["decision"], "error")
            self.assertIn("not sets of cells", result.message)
            self.assertIn("libraries[].loaded_cells", result.message)

    def test_a8_legacy_reduced_comparison(self):
        if not (LEGACY_PROCESS / "barcode_data.csv").is_file():
            self.skipTest("legacy parity fixture tests/fixtures/barcode_v3/legacy_process/"
                          "barcode_data.csv is absent (gitignored; holds Parse stock sequences)")
        legacy = bl.layout_from_run_definition(LEGACY_PROCESS)
        self.assertTrue(legacy.legacy)
        same = bd.check_cross_arm_identity(legacy, legacy)
        self.assertEqual(same.status, "ok", same.line())
        self.assertEqual(same.observed["mode"], "legacy reduced comparison")
        scratch = bl.load_layout(self.config([("x", "y")]), None, "S1", quiet=True)
        other = bd.check_cross_arm_identity(scratch, legacy)
        self.assertEqual(other.status, "error")
        self.assertIn("legacy Step 1a", other.message)


def calibration(counts):
    ordered = dict(sorted(counts.items(), key=lambda item: (-item[1], item[0])))
    total = sum(ordered.values())
    return bdec.Calibration(counts=ordered, threshold=bdec.calibration_threshold(ordered.values()),
                            n_sampled=total, n_perfect=total, window_used="head", first_record=0,
                            round_exact=(total, total, total), round_q30=(1.0, 1.0, 1.0))


class Step1aCrossArmTest(Synthetic):
    """A8/A8b through run_detection against a native Step 1a directory."""

    CELLS = [(WELLS[i % 4], L2[i % 6], L3[(i // 4) % 6]) for i in range(24)]
    OTHER_CELLS = [(WELLS[i % 4], L2[i % 6], L3[(i // 4 + 1) % 6]) for i in range(24)]

    def step1a(self, cells):
        gex_pair = self.write_pair("gex", cells=cells)
        cfg = self.config([gex_pair])
        cfg["paths"]["output_dir"] = str(self.root / "out")
        layout = bl.load_layout(cfg, None, "S1", quiet=True)
        profile = pc.decoder_profile(cfg, "gex")
        cal = bdec.calibrate(bdec.read_calibration_sample([gex_pair[1]], layout, profile),
                             layout, profile)
        process = Path(bd.gex_process_dir(cfg, "S1"))
        process.mkdir(parents=True)
        bl.write_run_definition(
            process, layout, pipeline_version="3.0.0", arm="gex", decoder_profile=profile,
            calibration=cal, genome_dir="/medpop/rgupta/Jiahao/reference_genome/g",
            reference_identity="r" * 64, fastq_pairs=[gex_pair], fastq_identity="f" * 64,
            chunk_pairs=1000, settings_identity="s" * 64,
            detection={"verdict": "ok", "enabled": True, "on_mismatch": "error",
                       "overrides": [], "report": ""})
        bdec.write_calibration(cal, str(process / "barcode_calibration.tsv.gz"))
        return cfg

    def grna_report(self, gex_cfg, cells, loaded_cells=24, extra_libraries=(), **layout_changes):
        cfg = self.config([self.write_pair("grna", grna=True, cells=cells)], arm="grna",
                          **layout_changes)
        cfg["paths"]["output_dir"] = gex_cfg["paths"]["output_dir"]
        if loaded_cells is not None:
            cfg["libraries"][0]["loaded_cells"] = loaded_cells
        for name in extra_libraries:
            cfg["libraries"].append({"sublibrary_name": name, "grna_fastqs": cfg["libraries"][0]["grna_fastqs"]})
        return self.detect(cfg, arm="grna")

    def test_matching_library_passes_a8_and_a8b(self):
        gex_cfg = self.step1a(self.CELLS)
        report = self.grna_report(gex_cfg, self.CELLS)
        self.assertEqual(self.status(report, "A8"), {"ok"})
        a8b = self.results(report, "A8b")[0]
        self.assertEqual(a8b.status, "ok", a8b.line())
        # The cell bound: the config's 24 loaded cells, split over the two samples and summed back.
        self.assertEqual((a8b.observed["cell_bound"], a8b.observed["cell_bound_source"]), (24, "loaded_cells"))
        self.assertEqual(a8b.observed["run_level"]["state"], "one_library")
        # The old fields are recorded as before. The GEX threshold sits at the 92 %
        # cumulative-read rank, so even a perfect pairing leaves the lowest-count cells out.
        self.assertGreater(a8b.observed["share"], 0.6)
        self.assertLess(a8b.observed["permuted_share"], a8b.observed["share"] / 3)

    def test_other_library_fails_a8b(self):
        gex_cfg = self.step1a(self.CELLS)
        report = self.grna_report(gex_cfg, self.OTHER_CELLS)
        self.assertEqual(self.status(report, "A8"), {"ok"})
        self.assertEqual(self.status(report, "A8b"), {"error"})
        self.assertEqual(report.verdict, "error")
        # on_mismatch: warn lets it through and records the override, as for every A check.
        cfg = self.config([self.write_pair("grna2", grna=True, cells=self.OTHER_CELLS)], arm="grna",
                          auto_detect={"on_mismatch": "warn"})
        cfg["paths"]["output_dir"] = gex_cfg["paths"]["output_dir"]
        cfg["libraries"][0]["loaded_cells"] = 24
        warned = self.detect(cfg, arm="grna")
        self.assertEqual((warned.verdict, warned.blocking()), ("warn", []))
        self.assertIn("A8b:library S1 (auto_detect.on_mismatch)", warned.overrides)

    def test_without_a_cell_bound_a8b_warns_and_does_not_stop(self):
        gex_cfg = self.step1a(self.CELLS)
        report = self.grna_report(gex_cfg, self.OTHER_CELLS, loaded_cells=None)
        a8b = self.results(report, "A8b")[0]
        self.assertEqual((a8b.status, a8b.observed["insufficient_reason"]), ("warn", "no_cell_bound"))
        self.assertIn("200,000-300,000 cells per sublibrary", a8b.message)
        self.assertEqual(report.blocking(), [])

    def test_missing_calibration_of_another_library_is_skipped_with_one_notice(self):
        gex_cfg = self.step1a(self.CELLS)
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            report = self.grna_report(gex_cfg, self.CELLS, extra_libraries=("S2",))
        a8b = self.results(report, "A8b")[0]
        self.assertEqual(a8b.status, "ok", a8b.line())
        run = a8b.observed["run_level"]
        self.assertEqual((run["state"], run["comparisons"]), ("all_skipped", 0))
        self.assertEqual([item["library"] for item in run["skipped"]], ["S2"])
        notices = [line for line in out.getvalue().splitlines() if "[A8b] notice" in line]
        self.assertEqual(len(notices), 1, out.getvalue())
        self.assertIn("library S2", notices[0])
        self.assertIn("skipped: S2", a8b.message)
        # With the config path (Step 2) the other libraries' folders are resolved as Step 2
        # resolves the library's own Step 1a folder.
        from scripts import barcode_contract
        cfg = {"paths": {"output_dir": str(self.root / "elsewhere")},
               "libraries": [{"sublibrary_name": "S1"}, {"sublibrary_name": "S2"}]}
        with mock.patch.object(barcode_contract, "resolve_step1a_process_dir",
                               return_value=self.root / "resolved" / "process") as resolve:
            others = bd._other_gex_calibrations(cfg, "S1", self.root / "config.yaml")
        resolve.assert_called_once_with(cfg, self.root / "config.yaml", "S2")
        self.assertIn(str(self.root / "resolved" / "process"), others[0]["skipped"])
        self.assertIn(str(self.root / "elsewhere" / "gex_S2"), bd._other_gex_calibrations(cfg, "S1")[0]["skipped"])

    def test_other_layout_fails_a8(self):
        gex_cfg = self.step1a(self.CELLS)
        report = self.grna_report(gex_cfg, self.CELLS, samples={"ctrl": "A1:A2", "drug": "A3:A5"})
        a8 = self.results(report, "A8")[0]
        self.assertEqual(a8.status, "error")
        self.assertIn("Round-1 wells", a8.message)


class PostRunAssertionTest(Synthetic):
    def setUp(self):
        super().setUp()
        self.layout = bl.load_layout(self.config([("x", "y")], excluded="A5"), None, "S1", quiet=True)

    def test_b1_valid_fraction(self):
        ok = bd.check_valid_fraction({"number_of_reads": 100, "reads_valid_barcode": 80,
                                      "bc1_perfrac": 0.9, "bc2_perfrac": 0.4, "bc3_perfrac": 0.2},
                                     self.layout, "gex", baseline_root=self.root)
        self.assertEqual([r.status for r in ok], ["ok", "ok", "warn", "error"])
        low = bd.check_valid_fraction({"number_of_reads": 100, "reads_valid_barcode": 50},
                                      self.layout, "grna", baseline_root=self.root)
        self.assertEqual(low[0].status, "error")
        self.assertIn("min_valid_fraction.grna", low[0].message)

    def test_b1_baseline(self):
        bd.write_baseline({"number_of_reads": 100, "reads_valid_barcode": 90}, self.layout, "gex",
                          root=self.root)
        results = bd.check_valid_fraction({"number_of_reads": 100, "reads_valid_barcode": 70},
                                          self.layout, "gex", baseline_root=self.root)
        self.assertEqual(results[-1].scope, "baseline")
        self.assertEqual(results[-1].status, "warn")

    def test_b2_offlayout(self):
        wells = {1: 1000, 2: 1000, 3: 1000, 4: 1000, 5: 800, 6: 2}
        results = bd.post_run_assertions(
            {"number_of_reads": 5000, "reads_valid_barcode": 4802, "well_reads": {1: wells}},
            self.layout, "gex", None)
        b2 = [r for r in results if r.id == "B2"]
        self.assertEqual(b2[0].status, "ok")  # well 6 empty; well 5 is excluded
        self.assertEqual(b2[1].scope, "excluded wells")
        self.assertAlmostEqual(b2[1].observed["share"], 800 / 4802)
        wells[6] = 900
        b2 = bd.check_offlayout_reads({"well_reads": {"1": {str(k): v for k, v in wells.items()}}},
                                      self.layout, "gex")
        self.assertEqual(b2[0].status, "error")
        self.assertEqual(b2[0].observed["occupied_wells"], ["A6"])

    def test_b2_caller_forms(self):
        step2 = {"number_of_reads": 5000, "reads_valid_barcode": 4000,
                 "perfect_fractions": [0.9, 0.9, 0.2],
                 "round1_well_reads_by_wind": {1: 1000, 2: 1000, 3: 1000, 4: 1000, 6: 900}}
        results = bd.post_run_assertions(step2, self.layout, "grna", None)
        self.assertEqual([r.status for r in results if r.scope == "round 3"], ["error"])
        self.assertEqual([r for r in results if r.id == "B2"][0].observed["occupied_wells"], ["A6"])
        rows = [{"wind": w, "total": c, "exact": c} for w, c in ((1, 900), (2, 900), (3, 900), (4, 900))]
        gex = {"number_of_reads": 4000, "reads_valid_barcode": 3600,
               "barcode_decode_stats": {"wells": {"1": rows}}}
        self.assertEqual(bd.check_offlayout_reads(gex, self.layout, "gex")[0].status, "ok")

    def test_b2_fallback_counters(self):
        warn = bd.check_offlayout_reads({"reads_valid_barcode": 10000,
                                         "reads_round1_unassigned_well": 50}, self.layout, "gex")
        self.assertEqual(warn[0].status, "warn")
        error = bd.check_offlayout_reads({"reads_valid_barcode": 10000,
                                          "reads_outside_bc1_namespace": 500}, self.layout, "grna")
        self.assertEqual(error[0].status, "error")

    def test_b3_cell_calls(self):
        def call(n, change, status, pinned=False, **flags):
            return SimpleNamespace(ok=True, n_cells=n, bound_change=change,
                                   bound_change_status=status, pinned_at_bound=pinned, problem="",
                                   **flags)
        calls = {"ctrl": call(1000, 0.01, "ok"), "drug": call(1000, 0.08, "warn")}
        statuses = [r.status for r in bd.check_cell_calls(calls, self.layout)
                    if r.scope != "cells_per_well"]
        self.assertEqual(statuses, ["ok", "warn"])
        pinned = {"ctrl": call(1000, 0.2, "error", True), "drug": call(1000, 0.0, "ok")}
        self.assertEqual(bd.check_cell_calls(pinned, self.layout)[0].status, "error")
        relaxed = bd.check_cell_calls(pinned, self.layout, {"auto_detect": {"on_cell_bound": "warn"}})
        self.assertEqual(relaxed[0].status, "warn")
        skewed = {"ctrl": call(100, 0.0, "ok"), "drug": call(5000, 0.0, "ok", threshold_at_floor=True)}
        results = bd.check_cell_calls(skewed, self.layout)
        self.assertIn("warn", {r.status for r in results})
        # The cells-per-well clause needs no loading summary, only the sample wells.
        # 50 and 2500 cells per well, median 1275: ctrl is below 1275 / 3.
        self.assertEqual([r.status for r in results if r.scope == "cells_per_well"],
                         ["warn", "ok"])
        failed = bd.check_cell_calls({"ctrl": {"ok": False, "problem": "too few barcodes"}})
        self.assertEqual(failed[0].status, "error")
        # Without the layout or sample wells the clause is not evaluated.
        self.assertEqual([r.scope for r in failed], ["sample ctrl"])

    def test_b3_loading_summary(self):
        calls = {"ctrl": {"ok": True, "n_cells": 900, "bound_change": 0.0,
                          "bound_change_status": "ok"},
                 "drug": {"ok": True, "n_cells": 300, "bound_change": 0.0,
                          "bound_change_status": "ok"}}
        summary = gcc.loading_summary(
            loaded_cells=1000, barcode_space=10**6, all_sample_wells=4,
            samples={"ctrl": {"sample_wells": 2, "called_cells": 900},
                     "drug": {"sample_wells": 2, "called_cells": 300}})
        results = bd.check_cell_calls(calls, self.layout, loading_summary=summary)
        loading = [r for r in results if r.scope == "called_over_loaded"]
        self.assertEqual([r.status for r in loading], ["error", "ok"])
        self.assertIn("more cells called than were loaded", loading[0].message)
        self.assertEqual(bd.assertion_report(results, library="S1", arm="gex").verdict, "error")

    def test_b3_cells_per_well_against_the_median_of_the_samples(self):
        """B3 second clause: a sample's called cells per Round-1 well against the
        median over the sublibrary's samples, auto_detect.cells_per_well_gross_factor
        (3.0) either way."""
        def call(n, ok=True):
            return {"ok": ok, "n_cells": n, "bound_change": 0.0, "bound_change_status": "ok"}
        # ctrl A1:A2, drug A3:A4: 2 wells each.
        calls = {"ctrl": call(1400), "drug": call(400)}
        results = bd.check_cells_per_well(calls, {"ctrl": 2, "drug": 2}, layout=self.layout)
        by_sample = {r.message.split(":")[0]: r for r in results}
        # median of 700 and 200 per well is 450: both within a factor 3 of it.
        self.assertEqual({r.status for r in results}, {"ok"})
        ctrl = by_sample["sample ctrl (Round-1 wells A1, A2)"]
        self.assertEqual(ctrl.observed["cells_per_well"], 700.0)
        self.assertEqual(ctrl.observed["median_cells_per_well"], 450.0)
        self.assertEqual(ctrl.threshold["cells_per_well_gross_factor"], 3.0)
        # Three samples: the outliers on both sides warn and name the sample and wells.
        wells = {"a": 2, "b": 2, "c": 4, "d": 1}
        calls = {"a": call(200), "b": call(220), "c": call(5000), "d": call(10)}
        results = bd.check_cells_per_well(calls, wells)
        statuses = {r.message.split(" ")[1]: r.status for r in results}
        self.assertEqual(statuses, {"a": "ok", "b": "ok", "c": "warn", "d": "warn"})
        high = [r for r in results if r.message.startswith("sample c")][0]
        self.assertIn("more than auto_detect.cells_per_well_gross_factor 3 x", high.message)
        self.assertIn("(4 Round-1 wells)", high.message)
        low = [r for r in results if r.message.startswith("sample d")][0]
        self.assertIn("less than one over auto_detect.cells_per_well_gross_factor", low.message)
        self.assertTrue(high.remedy)
        # The factor is read from the config.
        relaxed = bd.check_cells_per_well(
            calls, wells, {"auto_detect": {"cells_per_well_gross_factor": 20.0}})
        self.assertEqual({r.status for r in relaxed}, {"ok"})
        # A failed call does not take part; fewer than two samples: skipped with the reason.
        one = bd.check_cells_per_well({"ctrl": call(500), "drug": call(None, ok=False)},
                                      {"ctrl": 2, "drug": 2})
        self.assertEqual([r.status for r in one], ["skipped"])
        self.assertIn("at least two", one[0].message)
        self.assertEqual(one[0].scope, "cells_per_well")
        # Through check_cell_calls with the layout's wells; loaded cells play no part.
        summary = gcc.loading_summary(
            loaded_cells=400, barcode_space=10**6, all_sample_wells=4,
            samples={"ctrl": {"sample_wells": 2, "called_cells": 3000},
                     "drug": {"sample_wells": 2, "called_cells": 150}})
        calls = {"ctrl": call(3000), "drug": call(150)}
        for summary_given in (None, summary):
            results = bd.check_cell_calls(calls, self.layout, loading_summary=summary_given)
            per_well = [r for r in results if r.scope == "cells_per_well"]
            # 1500 and 75 per well, median 787.5: drug is below 787.5 / 3; ctrl
            # is 7.5 x its loaded cells per well but within 3 x the median.
            self.assertEqual([r.status for r in per_well], ["ok", "warn"])
            self.assertIn("sample drug (Round-1 wells A3, A4)", per_well[1].message)
            json.dumps([r.to_dict() for r in per_well])
        # Every sample at zero cells: no division by zero, ok.
        zero = bd.check_cells_per_well({"a": call(0), "b": call(0)}, {"a": 1, "b": 1})
        self.assertEqual({r.status for r in zero}, {"ok"})

    def test_b4_old_fields_are_recorded_and_do_not_decide(self):
        """DESIGN.md 18.6 item 8: the fields of the retired share rule are
        recorded as before (here on well keys), listed as not judged, and the
        status follows the pairing rule only."""
        keys = [f"0_01_{w2:02d}_{w3:02d}" for w2 in range(1, 97) for w3 in range(1, 11)]   # 960 keys
        gex = keys[:600]
        chance = bd.check_arm_overlap(gex, keys[:360], 1200, library="C1", cell_bound=700,
                                      cell_bound_source="loaded_cells", others=[])
        observed = chance.observed
        self.assertAlmostEqual(observed["chance_corrected_share"], (0.6 - 0.3) / 0.7)
        self.assertAlmostEqual(observed["e_gex"], observed["chance_corrected_share"])
        self.assertAlmostEqual(observed["chance_grna"], 0.5)
        self.assertAlmostEqual(observed["expected_overlap_by_chance"], 180.0)
        self.assertEqual(observed["ranking"], "barcode_key")
        for key in bd.B4_OLD_FIELDS:
            self.assertIn(key, observed)
        self.assertEqual(observed["not_judged"], list(bd.B4_OLD_FIELDS))
        # Recorded, not printed: the retired share text is not in the message (stop line).
        self.assertNotIn("retired", chance.message)
        self.assertNotIn("e_gex", chance.message)
        self.assertEqual(chance.threshold["min_overlap_fraction"], 0.30)
        self.assertEqual(chance.threshold["pairing_alpha"], 0.001)
        json.dumps(chance.to_dict(), allow_nan=False)
        # Old ranking for e_grna: guide UMIs descending, then barcode key ascending.
        tie = bd.check_arm_overlap(["0_01_01_01", "0_01_01_02", "0_01_01_03"],
                                   ["0_01_01_03", "0_01_02_01", "0_01_01_01", "0_01_00_09", "0_01_09_00"], 10**6,
                                   {"auto_detect": {"min_arm_overlap_barcodes": 0}},
                                   grna_umis={"0_01_09_00": 20, "0_01_01_03": 9, "0_01_02_01": 9,
                                              "0_01_00_09": 9, "0_01_01_01": 1})
        self.assertEqual((tie.observed["n_ranked"], tie.observed["overlap_ranked"]), (3, 1))
        self.assertEqual(bd.check_arm_overlap(gex, None, 10**6).status, "skipped")
        self.assertIn("min_arm_overlap_barcodes", bd.check_arm_overlap(gex, None, 10**6).threshold)

    def test_b4_inputs_and_calibrations(self):
        self.assertEqual(bd.check_distinct_inputs({"S1": "a", "S2": "b"}).status, "ok")
        self.assertEqual(bd.check_distinct_inputs({"S1": "a", "S2": "a"}).status, "error")
        first = [("A", "B", str(i)) for i in range(100)]
        self.assertEqual(bd.check_calibration_overlap({"S1": first, "S2": first[:95]}).status, "error")
        other = [("C", "D", str(i)) for i in range(100)]
        self.assertEqual(bd.check_calibration_overlap({"S1": first, "S2": other}).status, "ok")

    def test_b4_calibration_overlap_ignores_ambient_triples(self):
        # A small barcode space that ambient reads cover entirely: presence
        # of every perfect triple would put two unrelated libraries at 1.0.
        space = [(a, b, str(c)) for a in "ABCD" for b in "EFGH" for c in range(25)]
        ambient = {t: 2 for t in space}
        first = calibration(ambient | {t: 80 for t in space[:40]})
        second = calibration(ambient | {t: 80 for t in space[200:240]})
        self.assertEqual(bd.calibration_cell_triples(first), frozenset(space[:40]))
        unrelated = bd.check_calibration_overlap({"S1": first, "S2": second})
        self.assertEqual(unrelated.status, "ok", unrelated.line())
        self.assertEqual(unrelated.observed, 0.0)
        same = bd.check_calibration_overlap({"S1": first, "S2": calibration(dict(first.counts))})
        self.assertEqual(same.status, "error")

    def test_b5_stale_output(self):
        expected = {"settings_identity": "s", "layout_identity": "l"}
        self.assertEqual(bd.check_stale_output(expected, dict(expected)).status, "ok")
        self.assertEqual(bd.check_stale_output(expected, None).status, "error")
        stale = bd.check_stale_output(expected, {"settings_identity": "old", "layout_identity": "l"})
        self.assertEqual(stale.status, "error")
        self.assertIn("settings_identity", stale.message)

    def test_b6_alignment(self):
        good = bd.check_alignment({"reads_align_input": 100000, "reads_align_unique": 60000,
                                   "reads_align_multimap": 10000, "reads_align_gene_contigs": 70000,
                                   "reads_valid_barcode": 100000})
        self.assertEqual([r.status for r in good], ["ok", "ok"])
        bad = bd.check_alignment({"reads_align_input": 100000, "reads_align_unique": 5000,
                                  "reads_align_gene_contigs": 2000, "reads_valid_barcode": 100})
        self.assertEqual([r.status for r in bad], ["error", "error", "insufficient"])
        warn = bd.check_alignment({"reads_align_input": 100, "reads_align_unique": 20,
                                   "reads_valid_barcode": 60000})
        self.assertEqual([r.status for r in warn], ["warn", "skipped"])
        # DESIGN.md 18.2 item 1: gene-contig share 0.80 is a warning (below 0.90,
        # above 0.50) whose remedy points to rRNA, not to a mismatched index.
        contigs = bd.check_alignment({"reads_align_input": 100000, "reads_align_unique": 60000,
                                      "reads_align_multimap": 10000, "reads_align_gene_contigs": 56000,
                                      "reads_valid_barcode": 100000})[1]
        self.assertEqual(contigs.status, "warn")
        self.assertEqual(contigs.threshold, {"min_contig_fraction": 0.5, "warn_contig_fraction": 0.9})
        self.assertIn("rRNA", contigs.remedy)
        self.assertNotIn("do not match", contigs.remedy)
        self.assertIn("do not match", bad[1].remedy)
        report = bd.assertion_report(bad, library="S1", arm="gex")
        self.assertEqual(report.verdict, "error")

    def test_missing_stats_key_names_it(self):
        with self.assertRaises(bd.DetectionError) as caught:
            bd.post_run_assertions({}, self.layout, "gex", None)
        self.assertIn("number_of_reads", str(caught.exception))


class PairingRuleTest(unittest.TestCase):
    """The pairing rule of A8b and B4 (DESIGN.md 18.6) on synthetic sets.

    Pilot-like: 24 x 96 x 96 wells, about 9,000 cells, cell bound 16,250.
    OPS-like: 96 x 96 x 96 wells, 100,000 cells, cell bound 80,000.
    """

    PILOT = (24, 96, 96)
    OPS = (96, 96, 96)

    def setUp(self):
        import numpy as np
        self.np = np
        self.rng = np.random.default_rng(20261226)

    def wells(self, n, dims=PILOT, exclude=()):
        """``n`` distinct random well triples (1-based), none of ``exclude``."""
        taken = set(exclude)
        out = []
        while len(out) < n:
            for row in self.rng.integers(1, [d + 1 for d in dims], size=(2 * (n - len(out)), 3)):
                triple = tuple(int(x) for x in row)
                if triple not in taken:
                    taken.add(triple)
                    out.append(triple)
                    if len(out) == n:
                        break
        return out

    @staticmethod
    def keys(wells, position=0):
        return [f"{position}_{a:02d}_{b:02d}_{c:02d}" for a, b, c in wells]

    def b4(self, gex, detected, umis=None, *, bound=16250, others=(), cfg=None, library="L1"):
        return bd.check_arm_overlap(self.keys(gex), self.keys(detected), 24 * 96 * 96, cfg, library=library,
                                    grna_umis=None if umis is None else dict(zip(self.keys(umis), umis.values())),
                                    cell_bound=bound, cell_bound_source="loaded_cells",
                                    others=None if others is None else list(others))

    @staticmethod
    def sequences(counts):
        """Well triples -> sequence triples whose sorted order is the well order (A8b without a layout)."""
        return {(f"r{a:03d}", f"m{b:03d}", f"l{c:03d}"): value for (a, b, c), value in counts.items()}

    def gex_calibration(self, cells, ambient=()):
        """A GEX calibration: cells with 20-60 reads, ambient barcodes with one."""
        return calibration(self.sequences({w: 1 for w in ambient}
                                          | {w: 20 + i % 41 for i, w in enumerate(cells)}))

    def a8b(self, gex_cells, gex_ambient, guide_cells, guide_ambient, *, bound=16250, others=None, cfg=None):
        gex = self.gex_calibration(gex_cells, gex_ambient)
        guide = self.sequences({w: 1 for w in guide_ambient} | {w: 8 + i % 13 for i, w in enumerate(guide_cells)})
        return bd.check_arm_concordance(guide, gex, cfg, library="L1", cell_bound=bound,
                                        cell_bound_source="loaded_cells", others=others)

    def assert_clean(self, result):
        """No NaN in the record (strict JSON) or the message."""
        json.dumps(result.to_dict(), allow_nan=False)
        self.assertNotIn("nan", result.message.lower().replace("nans", ""))

    # --- the statistic -------------------------------------------------------

    def test_statistic_by_hand(self):
        a = [(1, 1, 1), (1, 1, 2), (2, 1, 1), (2, 2, 2)]
        b = [(1, 1, 1), (2, 2, 2), (3, 3, 3), (1, 1, 1)]        # a duplicate collapses
        record = bd.pairing_set_statistic(a, b, 4, level=0.0005, cell_bound_source="loaded_cells")
        self.assertEqual((record["n_a"], record["n_b"], record["overlap"]), (4, 3, 2))
        # p1 = 2/4 * 1/3 + 2/4 * 1/3; p2 = 3/4 * 1/3 + 1/4 * 1/3; p3 = 2/4 * 1/3 + 2/4 * 1/3
        p = [1 / 3, 1 / 3, 1 / 3]
        self.assertEqual(len(record["round_match_probability"]), 3)
        for got, want in zip(record["round_match_probability"], p):
            self.assertAlmostEqual(got, want)
        mu0 = 12 * (1 / 27)
        mu1 = 12 / 4
        self.assertAlmostEqual(record["chance_overlap"], mu0)
        self.assertAlmostEqual(record["min_overlap_if_same_cells"], mu1)
        self.assertAlmostEqual(record["evidence"], 2 * math.log(mu1 / mu0) - (mu1 - mu0))
        self.assertAlmostEqual(record["lift"], 2 / mu0)
        low, high = record["lift_interval"]
        self.assertLess(low, record["lift"])
        self.assertGreater(high, record["lift"])
        self.assertAlmostEqual(record["evidence_needed"], math.log(2 / 0.001))
        self.assertEqual(record["cell_bound_key"], bd.CELL_BOUND_SOURCE_KEYS["loaded_cells"])
        # M follows a set larger than the bound.
        self.assertEqual(bd.pairing_set_statistic(a, b, 2, level=0.0005)["cells_assumed_at_most"], 4)
        # Empty sets, no bound, mu1 <= mu0: insufficient without a test, W = 0, no NaN.
        for kwargs, reason in (({"gex_wells": [], "guide_wells": b, "cell_bound": 4}, "no_gex_barcode"),
                               ({"gex_wells": a, "guide_wells": [], "cell_bound": 4}, "no_guide_barcode"),
                               ({"gex_wells": a, "guide_wells": b, "cell_bound": None}, "no_cell_bound"),
                               ({"gex_wells": a, "guide_wells": b, "cell_bound": 100}, "space_not_above_cell_bound")):
            record = bd.pairing_set_statistic(level=0.0005, **kwargs)
            self.assertEqual((record["status"], record["insufficient_reason"], record["evidence"]),
                             ("insufficient", reason, 0.0))
            json.dumps(record, allow_nan=False)

    def test_ranked_set_ties_by_the_zero_padded_well_triple(self):
        scores = {(2, 1, 1): 5, (1, 9, 9): 5, (1, 10, 1): 5, (3, 3, 3): 9, (1, 1, 1): 1}
        self.assertEqual(bd.pairing_ranked(scores, 3), [(3, 3, 3), (1, 9, 9), (1, 10, 1)])
        reordered = dict(reversed(list(scores.items())))
        self.assertEqual(bd.pairing_ranked(reordered, 3), bd.pairing_ranked(scores, 3))
        self.assertEqual(bd.pairing_ranked(scores, 99), bd.pairing_ranked(scores, 5))
        # The key form gives the same order: 01_09_09 < 01_10_01 < 02_01_01.
        self.assertEqual(sorted(["0_02_01_01", "0_01_10_01", "0_01_09_09"]),
                         ["0_" + "_".join(f"{x:02d}" for x in w) for w in [(1, 9, 9), (1, 10, 1), (2, 1, 1)]])

    def test_mu0_zero(self):
        """No Round-1 well in common: chance 0, overlap 0, evidence -mu1 (18.6 item 1)."""
        gex = [(1, b, c) for b in range(1, 41) for c in range(1, 26)]           # 1,000 cells in well 1
        guide = [(2, b, c) for b in range(1, 41) for c in range(1, 26)]
        record = bd.pairing_set_statistic(gex, guide, 2000, level=0.0005)
        self.assertEqual((record["overlap"], record["chance_overlap"]), (0, 0.0))
        self.assertAlmostEqual(record["evidence"], -record["min_overlap_if_same_cells"])
        self.assertIsNone(record["lift"])
        self.assertIsNone(record["lift_interval"])
        self.assertEqual(record["status"], "error")
        result = self.b4(gex, guide, bound=2000, others=[])
        self.assertEqual((result.status, result.observed["decision"]), ("error", "error"))
        self.assertIn("lift undefined", result.message)
        self.assert_clean(result)
        small = bd.pairing_set_statistic(gex[:2], guide[:2], 2000, level=0.0005)
        self.assertEqual((small["status"], small["insufficient_reason"]), ("insufficient", "evidence_between_levels"))
        self.assertAlmostEqual(small["shared_needed"], 1.0)

    # --- correct, wrong, shallow -----------------------------------------------

    def test_correct_pairing_is_ok_at_pilot_and_ops_sizes(self):
        cells = self.wells(9000)
        ambient = self.wells(700, exclude=cells)
        detected = cells[:7600] + ambient
        umis = {w: 40 for w in cells[:8200]} | {w: 5 for w in ambient}
        pilot = self.b4(cells, detected, umis, others=[])
        self.assertEqual((pilot.status, pilot.observed["decision"]), ("ok", "ok"), pilot.line())
        self.assertEqual({k: pilot.observed["sets"][k]["status"] for k in "DR"}, {"D": "ok", "R": "ok"})
        self.assertIn("pairing confirmed", pilot.message)
        self.assert_clean(pilot)
        # OPS-like: 100,000 cells, a shallow guide arm of 820 detected barcodes (50,000 read pairs).
        ops_cells = self.wells(100_000, self.OPS)
        ops_ambient = self.wells(20, self.OPS, exclude=ops_cells)
        guide = ops_cells[:800] + ops_ambient
        ops = bd.check_arm_overlap(self.keys(ops_cells), self.keys(guide), 96 ** 3, library="sub1",
                                   grna_umis=dict(zip(self.keys(guide), [3] * 820)), cell_bound=80000,
                                   cell_bound_source="loaded_cells", others=[])
        self.assertEqual((ops.status, ops.observed["decision"]), ("ok", "ok"), ops.line())
        self.assertEqual(ops.observed["sets"]["D"]["cells_assumed_at_most"], 100_000)   # M = n_a above the bound
        # A8b, pilot-like calibration samples.
        a8b = self.a8b(cells[:6000], self.wells(3000, exclude=cells), cells[:4000], ambient)
        self.assertEqual((a8b.status, a8b.observed["decision"]), ("ok", "ok"), a8b.line())
        self.assert_clean(a8b)

    def test_wrong_pairing_is_error(self):
        cells = self.wells(9000)
        other = self.wells(8000, exclude=cells)
        result = self.b4(cells, other[:7000], {w: 30 for w in other}, others=[])
        self.assertEqual((result.status, result.observed["decision"]), ("error", "error"), result.line())
        self.assertIn("do not come from the same cells", result.message)
        self.assertIn("libraries[].gex_prefix and libraries[].grna_prefix of L1", result.remedy)
        self.assertEqual(bd.assertion_report([result], library="L1", arm="grna",
                                             cfg={"auto_detect": {"allow_small_input": True}}).verdict, "error")
        a8b = self.a8b(cells[:6000], [], other[:4000], [])
        self.assertEqual((a8b.status, a8b.observed["decision"]), ("error", "error"), a8b.line())
        self.assert_clean(result)

    def test_shallow_pairing_is_insufficient_a_warning_at_a8b_and_a_stop_at_b4(self):
        cells = self.wells(9000)
        shallow = self.b4(cells, cells[:2], {w: 5 for w in cells[:2]}, others=[])
        self.assertEqual((shallow.status, shallow.observed["insufficient_reason"]),
                         ("insufficient", "evidence_between_levels"), shallow.line())
        self.assertIn("could not be verified", shallow.message)
        self.assertIn("needed for ok", shallow.message)
        self.assertIn("allow_small_input", shallow.remedy)
        self.assertEqual(bd.assertion_report([shallow], library="L1", arm="grna").verdict, "error")
        allowed = {"auto_detect": {"allow_small_input": True}}
        report = bd.assertion_report([shallow], library="L1", arm="grna", cfg=allowed)
        self.assertEqual((report.verdict, report.blocking()), ("warn", []))
        a8b = self.a8b(cells[:9000], [], cells[:3], [])
        self.assertEqual((a8b.status, a8b.observed["decision"]), ("warn", "insufficient"), a8b.line())
        self.assertIn("insufficient_at_step2", a8b.observed["warnings"])
        self.assertIn("cannot decide above roughly 200,000-300,000 cells per sublibrary", a8b.message)
        self.assert_clean(a8b)

    # --- the run level -------------------------------------------------------

    def test_swap_is_detected_by_the_run_level_comparison_and_named(self):
        cells1, cells2 = self.wells(9000), None
        cells2 = self.wells(9000, exclude=cells1)
        # The guide arm declared for L1 is a shallow arm of L2 (40 barcodes), and L1 declares no
        # cell bound: alone insufficient; against L2 (bound declared) ok, wholly above: a swap.
        guide = cells2[:40]
        umis = {w: 4 for w in guide}
        alone = self.b4(cells1, guide, umis, bound=None, others=[])
        self.assertEqual((alone.observed["decision"], alone.observed["insufficient_reason"]),
                         ("insufficient", "no_cell_bound"))
        others = [{"library": "L2", "gex_keys": self.keys(cells2), "grna_umis": None,
                   "cell_bound": 16250, "cell_bound_source": "loaded_cells"}]
        swapped = self.b4(cells1, guide, umis, bound=None, others=others)
        self.assertEqual((swapped.status, swapped.observed["decision"], swapped.observed["error_reason"]),
                         ("error", "error", "swap"), swapped.line())
        self.assertEqual(swapped.observed["swap_libraries"], ["L2"])
        self.assertIn("matches the GEX arm of L2", swapped.message)
        self.assertIn("libraries[].grna_prefix of L1 and L2", swapped.remedy)
        # A deep swap is error on set R and still names the partner.
        deep = self.b4(cells1, cells2[:7000], {w: 30 for w in cells2[:7000]}, others=others)
        self.assertEqual((deep.status, deep.observed["error_reason"]), ("error", "swap"))
        self.assertIn("L2", deep.message)
        # A8b, the same with calibration tables.
        gex2 = self.gex_calibration(cells2[:6000])
        a8b = self.a8b(cells1[:6000], [], cells2[:40], [],
                       others=[{"library": "L2", "calibration": gex2, "layout": None, "cell_bound": 16250,
                                "cell_bound_source": "loaded_cells"}])
        self.assertEqual((a8b.status, a8b.observed["error_reason"]), ("error", "swap"), a8b.line())
        self.assertIn("matches the GEX arm of L2", a8b.message)

    def test_shared_barcodes_between_siblings(self):
        """The guide arm G belongs to library P but carries 1,500 barcodes of L's
        cells (carry-over). G declared for L is ok on its own; with P in the run
        it is an error naming P. G declared for P is ok with a warning naming L."""
        cells_l = self.wells(5000)
        cells_p = self.wells(5000, exclude=cells_l)
        detected = cells_p[:4000] + cells_l[:1500]
        umis = {w: 50 for w in cells_p[:4000]} | {w: 5 for w in cells_l[:1500]}
        alone = self.b4(cells_l, detected, umis, bound=10000, others=[])
        self.assertEqual(alone.observed["decision"], "ok", alone.line())   # wrong, and ok on its own
        with_p = self.b4(cells_l, detected, umis, bound=10000, library="L", others=[
            {"library": "P", "gex_keys": self.keys(cells_p), "grna_umis": None, "cell_bound": 10000,
             "cell_bound_source": "loaded_cells"}])
        self.assertEqual((with_p.status, with_p.observed["error_reason"]), ("error", "swap"), with_p.line())
        self.assertIn("matches the GEX arm of P", with_p.message)
        true = self.b4(cells_p, detected, umis, bound=10000, library="P", others=[
            {"library": "L", "gex_keys": self.keys(cells_l), "grna_umis": None, "cell_bound": 10000,
             "cell_bound_source": "loaded_cells"}])
        self.assertEqual((true.status, true.observed["decision"]), ("warn", "ok"), true.line())
        self.assertEqual((true.observed["warnings"], true.observed["warning_libraries"]),
                         (["shared_barcodes"], ["L"]))
        self.assertIn("library L is also ok on set R", true.message)
        self.assertIn("share barcodes, for example by index hopping or carry-over", true.message)
        self.assertEqual(bd.assertion_report([true], library="P", arm="grna").blocking(), [])

    def test_set_d_error_with_set_r_ok_is_ok_with_a_warning(self):
        cells = self.wells(5000)
        ambient = self.wells(4400, exclude=cells)
        detected = cells[:600] + ambient                  # detection inflated by ambient barcodes
        umis = {w: 20 for w in cells[:4000]} | {w: 3 for w in ambient}
        result = self.b4(cells, detected, umis, bound=10000, others=[])
        sets = result.observed["sets"]
        self.assertEqual((sets["D"]["status"], sets["R"]["status"]), ("error", "ok"))
        self.assertEqual((result.status, result.observed["decision"], result.observed["warnings"]),
                         ("warn", "ok", ["set_d_error_set_r_ok"]), result.line())
        self.assertIn("set D is error", result.message)
        self.assertIn("although set R is ok", result.message)

    def test_a8b_sets_above_the_cell_bound_warn_with_their_own_reason(self):
        cells = self.wells(3000)
        for guide, decision in ((cells[:2000], "ok"), (self.wells(2000, exclude=cells), "error")):
            result = self.a8b(cells, [], guide, [], bound=1000)
            self.assertEqual((result.status, result.observed["decision"]), ("warn", decision), result.line())
            self.assertEqual(result.observed["warnings"], ["sets_exceed_cell_bound"])
            self.assertIn("not sets of cells", result.message)
            self.assertEqual(bd.DetectionReport(results=[result], summary={}).blocking(), [])
        # B4 stays the stop: the same sets at Step 5 are judged on the evidence.
        b4 = self.b4(cells, self.wells(2000, exclude=cells), None, bound=1000, others=[])
        self.assertEqual(b4.status, "error")

    def test_one_library_run_and_missing_tables(self):
        cells = self.wells(9000)
        one = self.b4(cells, cells[:7000], others=[])
        self.assertEqual((one.observed["run_level"]["state"], one.observed["run_level"]["comparisons"]),
                         ("one_library", 0))
        self.assertIn("one library in the run", one.message)
        given = self.b4(cells, cells[:7000], others=None)
        self.assertEqual(given.observed["run_level"]["state"], "not_given")
        others = [{"library": "L2", "gex_keys": None, "grna_umis": None, "cell_bound": None,
                   "cell_bound_source": "none"},
                  {"library": "L3", "skipped": "its tables are missing"}]
        missing = self.b4(cells, cells[:7000], others=others)
        run = missing.observed["run_level"]
        self.assertEqual((run["state"], run["comparisons"], run["level"]), ("all_skipped", 0, None))
        self.assertEqual([(item["library"], item.get("direction")) for item in run["skipped"]],
                         [("L2", "guide_arm_against_other_gex"), ("L2", "gex_arm_against_other_guide"),
                          ("L3", None)])
        self.assertEqual(missing.status, "ok")
        self.assertIn("skipped: L2", missing.message)
        self.assert_clean(missing)

    # --- configuration -------------------------------------------------------

    def test_pairing_alpha_is_honoured_and_the_run_level_is_alpha_over_twice_the_comparisons(self):
        cells = self.wells(9000)
        # Three shared barcodes of three: evidence between ln(2 / 0.05) and ln(2 / 0.001).
        strict = self.b4(cells, cells[:3], {w: 5 for w in cells[:3]}, others=[])
        loose = self.b4(cells, cells[:3], {w: 5 for w in cells[:3]}, others=[],
                        cfg={"auto_detect": {"pairing_alpha": 0.05}})
        w = strict.observed["sets"]["D"]["evidence"]
        self.assertTrue(math.log(2 / 0.05) <= w < math.log(2 / 0.001), w)
        self.assertEqual((strict.observed["decision"], loose.observed["decision"]), ("insufficient", "ok"))
        self.assertAlmostEqual(loose.observed["evidence_needed"], math.log(2 / 0.05))
        self.assertEqual(loose.observed["pairing_alpha"], 0.05)
        # Two other libraries with cells and guide arms: four comparisons at alpha / 8.
        others = []
        for name in ("L2", "L3"):
            other = self.wells(5000, exclude=cells)
            others.append({"library": name, "gex_keys": self.keys(other),
                           "grna_umis": dict(zip(self.keys(other[:3000]), [9] * 3000)),
                           "cell_bound": 16250, "cell_bound_source": "loaded_cells"})
        for alpha in (0.001, 0.01):
            result = self.b4(cells, cells[:7000], others=others, cfg={"auto_detect": {"pairing_alpha": alpha}})
            run = result.observed["run_level"]
            self.assertEqual(run["comparisons"], 4)
            self.assertAlmostEqual(run["level"], alpha / 8)
            self.assertAlmostEqual(run["evidence_needed"], math.log(8 / alpha))
            self.assertEqual(result.status, "ok", result.line())
        for bad in (0, 0.06, -0.001, "x"):
            with self.assertRaises(pc.ConfigError) as caught:
                pc.auto_detect_options({"auto_detect": {"pairing_alpha": bad}})
            self.assertIn("auto_detect.pairing_alpha", str(caught.exception))
        self.assertEqual(pc.auto_detect_options({})["pairing_alpha"], 0.001)
        self.assertEqual(pc.auto_detect_options({"auto_detect": {"pairing_alpha": 0.05}})["pairing_alpha"], 0.05)

    def test_retired_keys_give_one_notice_and_do_not_decide(self):
        import warnings
        cells = self.wells(9000)
        retired = {"auto_detect": {"min_overlap_fraction": 0.99, "min_arm_overlap": 0.2,
                                   "min_arm_overlap_barcodes": 10**6, "min_arm_concordance": 0.99,
                                   "warn_arm_concordance": 0.1}}
        pc.reset_legacy_warnings()
        self.addCleanup(pc.reset_legacy_warnings)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            options = pc.auto_detect_options(retired)        # no ordering error for retired keys
            pc.auto_detect_options(retired)
            changed = self.b4(cells, cells[:7000], others=[], cfg=retired)
        notices = [str(item.message) for item in caught if issubclass(item.category, pc.LegacyConfigWarning)]
        self.assertEqual(len(notices), 5, notices)
        self.assertTrue(all("no longer decides check A8b or B4" in text for text in notices))
        self.assertEqual(options["min_overlap_fraction"], 0.99)
        default = self.b4(cells, cells[:7000], others=[])
        self.assertEqual((changed.status, changed.observed["decision"]),
                         (default.status, default.observed["decision"]))
        self.assertEqual(changed.observed["sets"], default.observed["sets"])

    # --- review round 3 (fix:c1): names, messages --------------------------------

    def two_way_others(self, name, gex, umis):
        return {"library": name, "gex_keys": self.keys(gex), "grna_umis": dict(zip(self.keys(umis), umis.values())),
                "cell_bound": 10000, "cell_bound_source": "loaded_cells"}

    def test_a_library_seen_in_both_directions_is_named_once(self):
        """True swap of C1 and C2 (both directions see the partner) and a sublibrary
        listed twice (both directions ok): each library once in swap_libraries,
        warning_libraries, warnings and the message; every direction stays a run-level row."""
        c1, c2 = self.wells(4000), None
        c2 = self.wells(4000, exclude=c1)
        umis1 = {w: 50 for w in c2}            # C1's guide arm holds C2's cells, and the reverse
        umis2 = {w: 50 for w in c1}
        swap = self.b4(c1, c2, umis1, bound=10000, library="C1", others=[self.two_way_others("C2", c2, umis2)])
        self.assertEqual((swap.status, swap.observed["error_reason"]), ("error", "swap"), swap.line())
        self.assertEqual(swap.observed["swap_libraries"], ["C2"])
        self.assertIn("matches the GEX arm of C2 (", swap.message)
        self.assertNotIn("C2, C2", swap.message)
        self.assertEqual(len(swap.observed["run_level"]["rows"]), 2)
        # The swap sentence is closed and followed by the run-level text.
        self.assertIn("paired with the wrong libraries. Run level: 2 comparison(s)", swap.message)
        cells = self.wells(5000)
        umis = {w: 50 for w in cells}
        dup = self.b4(cells, cells, umis, bound=10000, library="X", others=[self.two_way_others("Y", cells, umis)])
        self.assertEqual((dup.status, dup.observed["decision"]), ("warn", "ok"), dup.line())
        self.assertEqual((dup.observed["warnings"], dup.observed["warning_libraries"]), (["shared_barcodes"], ["Y"]))
        self.assertEqual(dup.message.count("library Y is also ok on set R"), 1)
        self.assertEqual(len(dup.observed["run_level"]["rows"]), 2)

    def test_swap_message_with_an_ok_declared_pairing_does_not_assert_swapped_prefixes(self):
        """Y lists the same cells as X plus 2,000 non-cells (a sublibrary listed twice;
        the reviewer's case, 96 x 96 x 96 wells): the status stays error (swap,
        DESIGN.md 18.6 item 4), but the message names both causes because set R of
        the declared pairing is ok."""
        cells = self.wells(5000, dims=self.OPS)
        extra = self.wells(2000, dims=self.OPS, exclude=cells)
        umis = {w: 50 for w in cells}
        y = self.b4(cells + extra, cells, umis, bound=10000, library="Y",
                    others=[self.two_way_others("X", cells, umis)])
        self.assertEqual((y.status, y.observed["error_reason"], y.observed["sets"]["R"]["status"]),
                         ("error", "swap", "ok"), y.line())
        self.assertIn("Set R of the declared pairing is itself ok", y.message)
        self.assertIn("the same cells (one sublibrary listed twice", y.message)
        self.assertNotIn("The guide arms of Y and X are paired with the wrong libraries", y.message)
        self.assertIn("libraries[].grna_prefix of Y and X", y.remedy)
        self.assertIn("same sublibrary listed twice", y.remedy)

    def test_insufficient_messages_name_the_empty_set_and_small_sets(self):
        cells = self.wells(4000)
        # An empty set D with a declared bound: the floor text names the empty set, not a missing bound.
        empty = self.b4(cells, [], {w: 3 for w in cells[:5]}, bound=20000, others=[])
        self.assertEqual(empty.observed["sets"]["D"]["insufficient_reason"], "no_guide_barcode")
        self.assertIn("the set holds no barcodes with a detected guide", empty.message)
        self.assertNotIn("without a cell bound", empty.message)
        # No bound: one pair of parentheses, not two.
        nobound = self.b4(cells, cells, {w: 30 for w in cells}, bound=None, others=[])
        self.assertEqual(nobound.observed["insufficient_reason"], "no_cell_bound")
        self.assertIn("no cell bound is declared; set libraries[].loaded_cells", nobound.message)
        self.assertNotIn("))", nobound.message)
        # 30 cells and 3 guide barcodes: the effective space is estimated from the sets, and the
        # message says the sets may be too small instead of pointing at the bound alone.
        tiny = bd.check_arm_overlap([f"0_{i:02d}_{i:02d}_{i:02d}" for i in range(1, 31)],
                                    ["0_01_01_01", "0_02_02_02", "0_03_03_03"], 24 * 96 * 96, library="S",
                                    cell_bound=100000, cell_bound_source="loaded_cells", others=[])
        self.assertEqual(tiny.observed["insufficient_reason"], "space_not_above_cell_bound")
        self.assertIn("estimated from the wells the 30 and 3 barcodes of the two sets occupy", tiny.message)
        self.assertIn("the sets are too small to tell or the cell bound is too high", tiny.message)


class AlteredRowBoundaryTest(unittest.TestCase):
    """The three conditions of the altered-declared-row rule (DESIGN.md 18.2 item 4):
    Hamming distance at most 2, at least 90 % of the round's unexplained reads, and
    a declared well that is empty. Each boundary is pinned from both sides."""

    ROWS = [SimpleNamespace(sequence="AAAAAAAA", wind=1, set_id="tst-R2"),
            SimpleNamespace(sequence="CCCCCCCC", wind=2, set_id="tst-R2")]

    def call(self, unexplained, wells=None):
        layout = SimpleNamespace(rounds={2: SimpleNamespace(barcode_rows=self.ROWS,
                                                            label_by_wind={1: "A1", 2: "A2"})})
        wells = {1: 0, 2: 1000} if wells is None else wells
        return bd._altered_declared_row(unexplained, layout, 2, wells, 1000.0, pc.auto_detect_options({}))

    def test_hamming_distance_at_most_two(self):
        self.assertEqual(self.call({"AAAAAATT": 1000})["observed"]["hamming"], 2)
        self.assertIsNone(self.call({"AAAAATTT": 1000}))       # distance 3

    def test_share_of_unexplained_reads_at_least_ninety_percent(self):
        found = self.call({"AAAAAAAT": 900, "GGGGGGGG": 100})
        self.assertAlmostEqual(found["observed"]["share_of_unexplained"], 0.9)
        self.assertIsNone(self.call({"AAAAAAAT": 800, "GGGGGGGG": 200}))   # share 0.80

    def test_declared_well_must_be_empty(self):
        self.assertEqual(self.call({"AAAAAAAT": 1000})["observed"]["well"], "A1")
        self.assertIsNone(self.call({"AAAAAAAT": 1000}, wells={1: 500, 2: 1000}))   # occupied
        self.assertIsNone(self.call({"AAAAAAAT": 1000}, wells={1: 50, 2: 1000}))    # low, not empty


class CommandLineTest(Synthetic):
    def write_config(self, cfg):
        path = self.root / "config.yaml"
        path.write_text(json.dumps(cfg))  # JSON is YAML
        return str(path)

    def run_main(self, argv):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            status = bd.main(argv)
        return status, out.getvalue(), err.getvalue()

    def test_exit_status(self):
        good = self.write_config(self.config([self.write_pair("ok")]))
        status, out, _ = self.run_main(["--config", good, "--library", "S1", "--arm", "gex",
                                        "--out-dir", str(self.root / "rep")])
        self.assertEqual(status, 0, out)
        self.assertTrue((self.root / "rep" / "S1_gex_layout_detection.json").is_file())
        bad = self.write_config(self.config([self.write_pair("swap", swap=True)]))
        status, _, err = self.run_main(["--config", bad, "--library", "S1", "--arm", "gex",
                                        "--out-dir", str(self.root / "rep")])
        self.assertEqual(status, 1)
        self.assertIn("A2", err)
        status, _, err = self.run_main(["--config", bad, "--library", "NOPE", "--arm", "gex"])
        self.assertEqual(status, 2)

    def test_grna_arm_is_held_on_step1a(self):
        """DESIGN.md 18.4 item 13: the gRNA arm of the detector waits for GEX Step 1a as
        Step 2 does; an unfinished Step 1a gives one ERROR line naming it (exit 2), not a
        layout error from a half-written process directory."""
        process = self.root / "out" / "gex_S1" / "process"
        cfg = self.config([self.write_pair("g", grna=True)], arm="grna")
        cfg["paths"]["output_dir"] = str(self.root / "out")
        self.assertIsNone(bd.step1a_unfinished(cfg, "S1"))          # no directory: not held
        process.mkdir(parents=True)
        self.assertIn("has not finished preprocessing", bd.step1a_unfinished(cfg, "S1"))
        config = self.write_config(cfg)
        status, out, err = self.run_main(["--config", config, "--library", "S1", "--arm", "grna",
                                          "--out-dir", str(self.root / "rep")])
        self.assertEqual(status, 2, out + err)
        self.assertIn("GEX Step 1a of S1 has not finished preprocessing", err)
        self.assertIn("-hold_jid", err)
        self.assertFalse((self.root / "rep").exists())
        (process / "run_definition.json").write_text("{}")
        self.assertIn("barcode_calibration.tsv.gz is missing", bd.step1a_unfinished(cfg, "S1"))
        (process / "barcode_calibration.tsv.gz").write_bytes(b"")
        self.assertIsNone(bd.step1a_unfinished(cfg, "S1"))
        (process / "run_definition.json").unlink()
        (process / "barcode_calibration.tsv.gz").unlink()
        (process / "run_proc_def.json").write_text("{}")            # Parse-made Step 1a
        self.assertIsNone(bd.step1a_unfinished(cfg, "S1"))
        (process / "run_proc_def.json").unlink()
        off = dict(cfg, barcode_extraction={"require_step1a_contract": False})
        self.assertIsNone(bd.step1a_unfinished(off, "S1"))
        # The GEX arm is never held.
        gex = self.write_config(dict(self.config([self.write_pair("ok2")]), paths=cfg["paths"]))
        status, out, _ = self.run_main(["--config", gex, "--library", "S1", "--arm", "gex",
                                        "--out-dir", str(self.root / "rep2")])
        self.assertEqual(status, 0, out)

    def test_write_baseline(self):
        config = self.write_config(self.config([("x", "y")]))
        stats = self.root / "pre_align_stats.csv"
        stats.write_text("statistic,value\nnumber_of_reads,1000\nreads_valid_barcode,850\n"
                         "bc1_perfrac,0.91\n")
        with mock.patch.object(bd, "BASELINE_DIR_RELATIVE", str(self.root / "baselines")):
            status, out, err = self.run_main(["--config", config, "--library", "S1", "--arm",
                                              "gex", "--write-baseline", "--stats", str(stats)])
        self.assertEqual(status, 0, err)
        written = json.loads(Path(out.strip()).read_text())
        self.assertEqual(Path(out.strip()).parent, self.root / "baselines")
        self.assertAlmostEqual(written["valid_fraction"], 0.85)
        self.assertEqual(written["round_exact_fraction"]["1"], 0.91)

    def test_bad_stats_and_bad_yaml_exit_2(self):
        config = self.write_config(self.config([("x", "y")]))
        argv = ["--config", config, "--library", "S1", "--arm", "gex", "--write-baseline", "--stats"]
        cases = {"header.csv": "name,val\nnumber_of_reads,1000\n",
                 "value.csv": "statistic,value\nnumber_of_reads,many\n",
                 "missing.csv": "statistic,value\nnumber_of_reads,1000\n",
                 "list.yaml": "- 1\n- 2\n", "broken.yaml": "a: [1, 2\n"}
        with mock.patch.object(bd, "BASELINE_DIR_RELATIVE", str(self.root / "baselines")):
            for name, text in cases.items():
                with self.subTest(stats=name):
                    path = self.root / name
                    path.write_text(text)
                    status, _, err = self.run_main(argv + [str(path)])
                    self.assertEqual(status, 2, err)
                    self.assertIn(f"--stats {path}", err)
        self.assertFalse((self.root / "baselines").exists())
        broken = self.root / "broken_config.yaml"
        broken.write_text("paths: [unclosed\n")
        status, _, err = self.run_main(["--config", str(broken), "--library", "S1", "--arm", "gex"])
        self.assertEqual(status, 2)
        self.assertIn(f"--config {broken}", err)

    def test_suggest(self):
        cfg = self.config([self.write_pair("ok", r1_wells=("A1", "A2", "A3"))])
        del cfg["barcode_layout"]
        status, out, _ = self.run_main(["--config", self.write_config(cfg), "--library", "S1",
                                        "--arm", "gex", "--suggest"])
        self.assertEqual(status, 0)
        self.assertIn("not verified against the run sheet", out)
        self.assertIn("read_structure: v3", out)
        self.assertIn("sets: [tst-R1]", out)
        self.assertIn("sets: [tst-L2]", out)
        self.assertIn("sets: [tst-L3]", out)
        self.assertIn("occupied Round-1 wells: A1,A2,A3", out)


class TsoArtifactA4bTest(Synthetic):
    """DESIGN 18.5 item 1: an unexplained sequence that occurs in the TSO or its
    reverse complement is classed chemistry_artifact, recorded with its count and
    left out of the A4b test; no level changes."""

    TSO_RC8 = "CCCATTCA"      # first 8 nt of the TSO's reverse complement
    PER_BARCODE = 500         # reads per declared Round-1 barcode (wells A1-A4, T and R)
    PAIRS = [("unused_R1.fastq.gz", "unused_R2.fastq.gz")]   # the check reads no FASTQ

    def reads(self, extra, rng_seed=3):
        rng = random.Random(rng_seed)
        index = {w: i for i, w in enumerate(WELLS)}
        sequences = [bc1 for w in WELLS[:4] for bc1 in (R1_T[index[w]], R1_R[index[w]])
                     for _ in range(self.PER_BARCODE)]
        for sequence, count in extra.items():
            sequences += [sequence] * count
        out = []
        for bc1 in sequences:
            umi = "".join(rng.choice("ACGT") for _ in range(10))
            out.append((umi + rng.choice(L3) + LINKER_23 + rng.choice(L2) + LINKER_12 + bc1)
                       .encode("ascii"))
        return out

    def a4b_round1(self, cfg, reads):
        layout = bl.load_layout(cfg, None, "S1", quiet=True)
        options = pc.auto_detect_options(cfg)
        results = bd.check_unexplained_barcodes(reads, layout, bd.load_set_library(cfg, None),
                                                options)
        result = [r for r in results if r.scope == "round 1"][0]
        # The cut as the check computes it, on the same reads.
        counter = bd._window_counts(reads, layout.read_structure.rounds[1])
        whitelist = {row.sequence.encode() for row in bd._round_rows(layout, 1)}
        outside = [c for raw, c in counter.items() if raw not in whitelist and b"N" not in raw]
        reference = max(bd.occupancy_reference(bd._well_counts(layout, 1, counter).values(), options),
                        bd.occupancy_reference(outside, options))
        return result, options["occupied_fraction"] * reference

    def test_tso_derived_helper(self):
        self.assertTrue(bd.is_tso_derived(self.TSO_RC8))
        self.assertTrue(bd.is_tso_derived(bd.SPLIT_TSO[:8]))
        self.assertTrue(bd.is_tso_derived(bd.SPLIT_TSO[-8:]))
        self.assertFalse(bd.is_tso_derived(POOL[45]))
        self.assertFalse(bd.is_tso_derived(""))

    def test_cccattca_at_one_and_a_half_times_the_cut_is_a_chemistry_artifact(self):
        self.assertNotIn(self.TSO_RC8, POOL)
        cfg = self.config(self.PAIRS)
        count = 150
        result, cut = self.a4b_round1(cfg, self.reads({self.TSO_RC8: count}))
        self.assertAlmostEqual(count / cut, 1.5)
        self.assertEqual(result.status, "ok", result.line())
        self.assertEqual(result.observed["unexplained"], [])
        self.assertEqual([(item["sequence"], item["reads"])
                          for item in result.observed["chemistry_artifact"]],
                         [(self.TSO_RC8, count)])
        self.assertIn("chemistry_artifact", result.message)
        self.assertIn(f"{self.TSO_RC8} ({count} reads)", result.message)

    def test_below_the_cut_the_artifact_is_still_recorded_with_its_count(self):
        cfg = self.config(self.PAIRS)
        result, cut = self.a4b_round1(cfg, self.reads({self.TSO_RC8: 50}))
        self.assertEqual(result.status, "ok", result.line())
        [item] = result.observed["chemistry_artifact"]
        self.assertEqual((item["sequence"], item["reads"]), (self.TSO_RC8, 50))
        self.assertAlmostEqual(item["reads_over_cut"], 50 / cut)
        self.assertAlmostEqual(item["reads_over_cut"], 0.5)
        # Below the cut it was never tested, so the message does not name it.
        self.assertEqual(result.message, "no abundant barcode outside the whitelist")

    def test_other_unexplained_8mer_at_the_same_count_is_still_an_error(self):
        other = POOL[45]
        self.assertFalse(bd.is_tso_derived(other))
        cfg = self.config(self.PAIRS)
        result, cut = self.a4b_round1(cfg, self.reads({other: 150}))
        self.assertAlmostEqual(150 / cut, 1.5)
        self.assertEqual(result.status, "error", result.line())
        self.assertEqual([item["sequence"] for item in result.observed["unexplained"]], [other])
        self.assertNotIn("chemistry_artifact", result.observed)
        # Both together: still an error for the other one, the artefact recorded beside it.
        both, _ = self.a4b_round1(cfg, self.reads({other: 150, self.TSO_RC8: 150}))
        self.assertEqual(both.status, "error")
        self.assertEqual([item["sequence"] for item in both.observed["unexplained"]], [other])
        self.assertEqual([item["sequence"] for item in both.observed["chemistry_artifact"]],
                         [self.TSO_RC8])

    def test_declared_barcode_equal_to_a_tso_derived_sequence_is_unaffected(self):
        rows = [(1, w, "T", s, f"r1:{w}.T", i + 1)
                for i, (w, s) in enumerate(zip(WELLS, [self.TSO_RC8] + R1_T[1:]))]
        rows += [(1, w, "R", s, f"r1:{w}.R", i + 7) for i, (w, s) in enumerate(zip(WELLS, R1_R))]
        self.add_set("tst-R1tso", rows, (1,))
        cfg = self.config(self.PAIRS, round1={"sets": ["tst-R1tso"]})
        reads = [r[:-8] + self.TSO_RC8.encode() if r.endswith(R1_T[0].encode()) else r
                 for r in self.reads({})]
        result, _ = self.a4b_round1(cfg, reads)
        self.assertEqual(result.status, "ok", result.line())
        self.assertNotIn("chemistry_artifact", result.observed)
        layout = bl.load_layout(cfg, None, "S1", quiet=True)
        wells = bd._well_counts(layout, 1, bd._window_counts(reads, layout.read_structure.rounds[1]))
        self.assertEqual(max(wells.values()), 2 * self.PER_BARCODE)


class PrefixEntryPointTest(CommandLineTest):
    """DESIGN 18.5 item 4 at the detection entry point: a leading/trailing '*' of
    gex_prefix is stripped for discovery; any other wildcard, whitespace or '/' is
    one ERROR line naming the key (exit 2), never a traceback."""

    def prefixed_config(self, prefix):
        r1, r2 = self.write_pair("ok")
        fastq = self.root / "fastq"
        fastq.mkdir(exist_ok=True)
        Path(r1).replace(fastq / "run_X_GEX_1_S1_L001_R1_001.fastq.gz")
        Path(r2).replace(fastq / "run_X_GEX_1_S1_L001_R2_001.fastq.gz")
        cfg = self.config([("unused_R1", "unused_R2")])
        library = cfg["libraries"][0]
        del library["gex_fastqs"]
        library["gex_prefix"] = prefix
        cfg["paths"]["fastq_dir"] = str(fastq)
        return self.write_config(cfg)

    def test_leading_and_trailing_star_are_stripped(self):
        from scripts import fastq_inputs
        for prefix in ("*_GEX_1_", "_GEX_1_*", "*_GEX_1_*"):
            with self.subTest(prefix=prefix):
                fastq_inputs._PREFIX_NOTICES.clear()
                status, out, err = self.run_main(["--config", self.prefixed_config(prefix),
                                                  "--library", "S1", "--arm", "gex",
                                                  "--out-dir", str(self.root / "rep")])
                self.assertEqual(status, 0, out + err)
                self.assertEqual([line for line in err.splitlines() if "NOTICE" in line],
                                 [line for line in err.splitlines() if "gex_prefix" in line])
                self.assertIn("NOTICE: libraries[].gex_prefix", err)

    def test_other_wildcards_are_one_error_line_naming_the_key(self):
        for prefix in ("_GEX*_1_", "_GEX_?_", "_GEX 1_", "fastq/_GEX_1_"):
            with self.subTest(prefix=prefix):
                status, _, err = self.run_main(["--config", self.prefixed_config(prefix),
                                                "--library", "S1", "--arm", "gex"])
                self.assertEqual(status, 2, err)
                lines = err.strip().splitlines()
                self.assertEqual(len(lines), 1, err)
                self.assertTrue(lines[0].startswith("[barcode_detect] ERROR:"), err)
                self.assertIn("libraries[].gex_prefix", lines[0])
                self.assertNotIn("Traceback", err)


class KitStyleRemedyTest(unittest.TestCase):
    """DESIGN 18.5 item 7: in a kit-style config the A-check remedies name the
    kit-style keys (splitpipe.kit / chemistry / sample_wells), not barcode_layout keys."""

    def test_each_layout_key_is_named_by_its_kit_style_counterpart(self):
        cases = {
            "check barcode_layout.read_structure (preset v3 or v2, or the explicit spans)":
                "check splitpipe.chemistry",
            "correct barcode_layout.round2.sets to the plates actually used":
                "correct splitpipe.kit and splitpipe.chemistry (they select the barcode sets) to "
                "the plates actually used",
            "correct barcode_layout.round<N>.sets or barcode_layout.min_hamming":
                "correct splitpipe.kit and splitpipe.chemistry (they select the barcode sets) or "
                "barcode_layout.min_hamming (only in a barcode_layout block, which replaces the "
                "splitpipe layout keys)",
            "correct barcode_layout.samples / libraries[].samples or declare "
            "libraries[].excluded_round1_wells":
                "correct splitpipe.sample_wells (with libraries[].sample_name) or declare "
                "libraries[].excluded_round1_wells",
        }
        for native, kit in cases.items():
            with self.subTest(native=native):
                self.assertEqual(bd.kit_style_remedy(native), kit)
        wells = bd.kit_style_remedy("correct barcode_layout.round2.wells")
        self.assertIn("the declared Round-2 wells (a kit-style config cannot declare them", wells)
        self.assertNotIn("barcode_layout.round2", wells)
        self.assertEqual(bd.kit_style_remedy("check libraries[].gex_prefix"), "check libraries[].gex_prefix")

    def test_run_detection_rewrites_a_remedies_of_a_kit_style_config_only(self):
        results = [bd.CheckResult("A5", "warn", None, None, "correct barcode_layout.round2.wells", "m",
                                  "round 2"),
                   bd.CheckResult("A4b", "ok", None, None, "", "fine", "round 1")]
        def fake(*args, **kwargs):
            return bd.DetectionReport(results=list(results), summary={}, library="S1", arm="gex",
                                      enabled=True, on_mismatch="error", allow_small_input=False,
                                      auto_detect_overrides={})
        kit = {"splitpipe": {"kit": "WT_mega", "chemistry": "v3", "sample_wells": "A1-H12"},
               "libraries": [{"sublibrary_name": "S1", "gex_prefix": "g", "sample_name": "Control"}]}
        native = {"barcode_layout": {"schema": 1}, "libraries": [{"sublibrary_name": "S1"}]}
        with mock.patch.object(bd, "_run_a_checks", fake):
            with mock.patch.object(pc, "is_legacy_layout", return_value=True):
                report = bd.run_detection(kit, None, "S1", "gex", [], None)
            self.assertIn("a kit-style config cannot declare them", report.results[0].remedy)
            self.assertEqual(report.results[1].remedy, "")
            with mock.patch.object(pc, "is_legacy_layout", return_value=False):
                report = bd.run_detection(native, None, "S1", "gex", [], None)
            self.assertEqual(report.results[0].remedy, "correct barcode_layout.round2.wells")


if __name__ == "__main__":
    unittest.main()
