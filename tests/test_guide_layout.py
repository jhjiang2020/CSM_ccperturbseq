"""Guide-layout checks A10-A15 (scripts/guide_layout.py) on synthetic reads.

Every read is built from a synthetic single- or dual-guide construct; the check
runs Step 3's own extraction and matching on them (pure Python where edlib is
missing, as on the workstation).
"""

import copy
import io
import json
import random
import unittest
from collections import defaultdict
from contextlib import redirect_stdout

import pandas as pd

from scripts import barcode_detect
from scripts import guide_layout as gl
from scripts import pipeline_config

TSO = "AAGCAGTGGTATCAACGCAGAGTGAATGGG"
STEM = "GTTTAAGAGCTATGCTGGAA"
TRACR = "ACAGCATAGCAAGTTTAAAT"
STEM_B = "GTTTCAGAGCTACATCCGTT"
TRACR_B = "CGGAAACAGCATAGCAAGTT"


def _seq(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def make_reference(seed=5, n=60, ibar_length=7, dual=False):
    rng = random.Random(seed)
    rows = []
    for i in range(n):
        rows.append({"grna_name": f"g{i}", "grna_seq": _seq(rng, 20), "ibar_seq": _seq(rng, ibar_length),
                     "target_gene": f"T{i // 2}", "position": (2 if dual and i % 2 else 1)})
    return pd.DataFrame(rows)


def make_config(**changes):
    cfg = {"grna_structure": {"single_guide_mode": True, "fixed_seq_1": TSO, "fixed_seq_2": STEM,
                              "fixed_seq_4": TRACR, "grna_lengths": [20], "ibar_length": 7,
                              "fixed_seq_max_mismatches": 2, "tso_max_edit_dist": 3},
           "grna_matching": {"max_lev_dist": 3, "max_lev_dist_ibar": 2}, "paths": {}}
    auto = changes.pop("auto_detect", None)
    if auto is not None:
        cfg["auto_detect"] = auto
    cfg["grna_structure"].update(changes)
    return cfg


def make_reads(ref, n=1500, seed=9, junction="", read_length=None, stem_by_position=None, mutate=None):
    """N7 + TSO + junction + spacer + stem + iBAR + tracr + tail."""
    rng = random.Random(seed)
    stems = stem_by_position or {1: (STEM, TRACR), 2: (STEM_B, TRACR_B)}
    rows = ref.to_dict("records")
    reads = []
    for _ in range(n):
        row = rows[rng.randrange(len(rows))]
        stem, tracr = stems[int(row["position"])]
        read = _seq(rng, 7) + TSO + junction + row["grna_seq"] + stem + row["ibar_seq"] + tracr + _seq(rng, 20)
        if mutate is not None:
            read = mutate(read, rng)
        if read_length is not None:
            read = read[:read_length]
        reads.append(read)
    return reads


def run(reads, cfg, ref, **kwargs):
    return gl.check(reads, cfg, ref, library="L1", **kwargs)


def rows_of(record, check_id):
    return [row for row in record["rows"] if row["id"] == check_id]


def a11(record):
    return [row for row in rows_of(record, "A11")]


class LossRuleTest(unittest.TestCase):
    def test_both_measures_and_the_min_rule(self):
        loss, lu, le = gl.loss_of({"U": 0.4, "E": 0.1}, {"U": 0.8, "E": 0.4})
        self.assertAlmostEqual(lu, 0.5)
        self.assertAlmostEqual(le, 0.75)
        self.assertAlmostEqual(loss, 0.5)          # the smaller of the two decides
        loss, lu, le = gl.loss_of({"U": 0.1, "E": 0.1}, {"U": 0.9, "E": 0.0})
        self.assertEqual(loss, 0.0)                # E_win = 0: loss 0

    def test_fuzzy_only_gain_gives_no_finding(self):
        loss, lu, le = gl.loss_of({"U": 0.3, "E": 0.25}, {"U": 0.9, "E": 0.25})
        self.assertGreater(lu, 0.6)
        self.assertEqual(loss, 0.0)
        self.assertEqual(gl.decide_loss(loss, 5000, 0, 0.5), ("ok", ""))

    def test_gain_that_loses_exact_reads_gives_no_finding(self):
        loss, lu, le = gl.loss_of({"U": 0.3, "E": 0.25}, {"U": 0.9, "E": 0.10})
        self.assertLess(le, 0)
        self.assertEqual(loss, 0.0)
        self.assertEqual(gl.decide_loss(loss, 5000, 0, 0.5), ("ok", ""))

    def test_stop_at_a_doubling_and_warning_below(self):
        self.assertEqual(gl.decide_loss(0.5, 100, 100, 0.5), ("error", "measured_loss"))
        self.assertEqual(gl.decide_loss(0.4999, 5000, 5000, 0.5), ("warn", "measured_loss"))
        self.assertEqual(gl.decide_loss(0.9, 99, 5000, 0.5), ("warn", "measured_loss"))   # too few recovered
        self.assertEqual(gl.decide_loss(0.01, 100, 100, 0.5), ("warn", "measured_loss"))
        self.assertEqual(gl.decide_loss(0.0099, 100, 100, 0.5), ("ok", ""))
        self.assertEqual(gl.decide_loss(0.9, 5000, 5000, 0.5, too_short=True),
                         ("warn", "measured_loss_short_reads"))

    def test_stop_level_key(self):
        for value in (0.1, 1, 0.01, 0.5):
            options = pipeline_config.auto_detect_options({"auto_detect": {"guide_layout_stop_loss": value}})
            self.assertEqual(options["guide_layout_stop_loss"], float(value))
        self.assertEqual(pipeline_config.auto_detect_options({})["guide_layout_stop_loss"], 0.5)
        for bad in (0, 0.005, 1.5, -0.2, "0.5", True, None, float("nan")):
            with self.subTest(bad=bad), self.assertRaises(pipeline_config.ConfigError) as caught:
                pipeline_config.auto_detect_options({"auto_detect": {"guide_layout_stop_loss": bad}})
            self.assertIn("auto_detect.guide_layout_stop_loss", str(caught.exception))
        # 0.1 stops at a smaller loss; 1 never stops on the measured loss
        self.assertEqual(gl.decide_loss(0.2, 500, 500, 0.1), ("error", "measured_loss"))
        self.assertEqual(gl.decide_loss(1.0, 5000, 5000, 1.0), ("warn", "measured_loss"))
        overrides = pipeline_config.auto_detect_overrides({"auto_detect": {"guide_layout_stop_loss": 0.1}})
        self.assertEqual(overrides, {"guide_layout_stop_loss": 0.1})


class NestedPartnerTest(unittest.TestCase):
    def setUp(self):
        self.ref = pd.DataFrame({
            "grna_name": ["a", "a_long", "b", "c", "c_short"],
            "grna_seq": ["ACGTACGTACGTACGTACGT", "GACGTACGTACGTACGTACGT", "TTTTGGGGCCCCAAAATTTT",
                         "CATGCATGCATGCATGCATG", "CATGCATGCATGCATGCA"],
            "ibar_seq": ["AAAAAAA"] * 5, "target_gene": ["A", "A", "B", "C", "C"], "position": [1] * 5})

    def test_nested_pairs_from_the_reference(self):
        partners, spacer_of, pairs = gl.nested_partners(self.ref)
        self.assertEqual(pairs, 2)
        self.assertEqual(partners["a"], {"a_long"})
        self.assertEqual(partners["c"], {"c_short"})
        self.assertNotIn("b", partners)
        warnings = gl.validate(make_config(), self.ref)
        self.assertEqual([w["kind"] for w in warnings], ["nested_reference"])
        self.assertEqual(warnings[0]["pairs"], 2)

    def test_reads_assigned_to_the_partner_are_not_counted(self):
        partners, spacer_of, _ = gl.nested_partners(self.ref)
        S3, _ = gl.step3()
        base = {0: ("a", True, True, None, "ACGTACGTACGTACGTACGT"),          # configured: a
                1: ("b", True, True, None, "TTTTGGGGCCCCAAAATTTT"),
                2: (None, False, False, "grna_ambiguous", "CATGCATGCATGCATGCAT"),  # tie c / c_short (d 1)
                3: (None, False, False, "extraction_failed", "")}
        m = {"n": 4, "usable": 4, "exact": 4,
             "_reads": {0: ("a_long", True, True, None, "GACGTACGTACGTACGTACGT"),   # relabelled to the partner
                        1: ("b", True, True, None, "TTTTGGGGCCCCAAAATTTT"),
                        2: ("c", True, True, None, "CATGCATGCATGCATGCATG"),       # partner tie lost by configured
                        3: ("a", True, True, None, "ACGTACGTACGTACGTACGT")}}      # recovered with its own guide
        gl.apply_partner_rule(S3, m, base, partners, spacer_of, max_lev=3)
        self.assertEqual((m["partner_usable"], m["partner_exact"]), (2, 2))
        self.assertEqual((m["usable_counted"], m["exact_counted"]), (2, 2))
        self.assertAlmostEqual(m["U"], 0.5)

    def test_rule_inactive_without_nested_pairs(self):
        m = {"n": 1, "usable": 1, "exact": 1, "U": 1.0, "E": 1.0, "_reads": {0: ("b", True, True, None, "")}}
        gl.apply_partner_rule(None, m, {0: ("b", True, True, None, "")}, {}, {}, 3)
        self.assertEqual(m["U"], 1.0)


class CandidateFamilyTest(unittest.TestCase):
    """Each candidate family finds the error on synthetic reads; the check stops at a doubling."""

    @classmethod
    def setUpClass(cls):
        cls.ref = make_reference()
        cls.reads = make_reads(cls.ref)

    def assert_stop_with(self, record, changes):
        self.assertEqual(record["status"], "error", gl.text(record))
        self.assertIn("measured_loss", record["reason"])
        for key, value in changes.items():
            self.assertEqual(record["remedy_changes"].get(key), value, gl.text(record))
        self.assertGreaterEqual(record["loss"], 0.5)

    def test_tso_family_junction_base(self):
        reads = make_reads(self.ref, junction="G")
        record = run(reads, make_config(), self.ref)
        self.assert_stop_with(record, {"fixed_seq_1": TSO + "G"})
        self.assertIn("tso_plus_commonest_1", record["proposer"]["proposals"])

    def test_stem_family(self):
        record = run(self.reads, make_config(fixed_seq_2="ACGTACGTACGTACGTACGT"), self.ref)
        self.assert_stop_with(record, {"fixed_seq_2": STEM})
        line = record["messages"][0]
        self.assertIn("grna_structure.fixed_seq_2", line)
        self.assertIn("usable", line)
        self.assertIn("exact", line)

    def test_tracr_family(self):
        record = run(self.reads, make_config(fixed_seq_4="TTTTTTTTTTTTTTTTTTTT"), self.ref)
        self.assert_stop_with(record, {"fixed_seq_4": TRACR})

    def test_spacer_length_family(self):
        record = run(self.reads, make_config(grna_lengths=[19]), self.ref)
        self.assert_stop_with(record, {"grna_lengths": [20]})

    def test_ibar_length_family(self):
        record = run(self.reads, make_config(ibar_length=6), self.ref)
        self.assert_stop_with(record, {"ibar_length": 7})

    def test_reference_reading_family(self):
        reversed_ref = gl.transform_reference(self.ref, "reverse_complement_ibar")
        record = run(self.reads, make_config(), reversed_ref)
        self.assert_stop_with(record, {"reference": ["reverse_complement_ibar"]})
        self.assertTrue(any("reverse-complement its ibar_seq column" in line for line in record["remedy"]))

    def test_single_dual_family(self):
        dual_ref = make_reference(dual=True)
        reads = make_reads(dual_ref)
        record = run(reads, make_config(), dual_ref)
        self.assertEqual(rows_of(record, "A10")[0]["status"], "error")
        self.assertEqual(record["status"], "error")
        self.assertIs(record["remedy_changes"].get("single_guide_mode"), False, gl.text(record))
        self.assertEqual(record["remedy_changes"].get("fixed_seq_3"), STEM_B)


class StopsWithoutRemedyTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ref = make_reference()
        cls.reads = make_reads(cls.ref)

    def test_reads_too_short(self):
        record = run(make_reads(self.ref, read_length=60), make_config(), self.ref)
        self.assertEqual(rows_of(record, "A12")[0]["status"], "error", gl.text(record))
        self.assertEqual(record["status"], "error")
        self.assertFalse(any(r["status"] == "error" and r["reason"] == "measured_loss" for r in a11(record)))
        self.assertEqual(record["remedy"], [])

    def test_second_scaffold(self):
        other = make_reference(seed=77)
        other["position"] = 1
        mixed = self.reads[:750] + make_reads(other, n=750, seed=3, stem_by_position={1: (STEM_B, TRACR_B)})
        record = run(mixed, make_config(), self.ref)
        row = rows_of(record, "A13")[0]
        self.assertEqual(row["status"], "error", gl.text(record))
        self.assertIn("another library mixed in", row["message"])
        self.assertEqual(record["remedy"], [])

    def test_foreign_reference(self):
        record = run(self.reads, make_config(), make_reference(seed=123))
        self.assertEqual(rows_of(record, "A14")[0]["status"], "error", gl.text(record))
        self.assertEqual(record["remedy"], ["paths.grna_reference: give the reference of this library"])
        self.assertTrue(all(r["status"] in ("ok", "superseded", "error") for r in record["rows"]))
        self.assertFalse(any(r["status"] == "error" for r in record["rows"] if r["id"] in ("A10", "A11", "A13")))

    def test_config_against_reference_without_remedy(self):
        long_ibars = self.ref.copy()
        long_ibars["ibar_seq"] = [s + "A" for s in long_ibars["ibar_seq"]]
        record = run(self.reads, make_config(), long_ibars)
        row = rows_of(record, "A10")[0]
        self.assertEqual(row["status"], "error", gl.text(record))
        self.assertTrue(row.get("no_remedy"))
        self.assertIn("Check paths.grna_reference", row["message"])
        self.assertEqual(record["remedy"], [])

    def test_nothing_usable(self):
        rng = random.Random(4)
        reads = [_seq(rng, 7) + TSO + _seq(rng, 80) for _ in range(800)]
        record = run(reads, make_config(), self.ref)
        reasons = [r["reason"] for r in a11(record) if r["status"] == "error"]
        self.assertIn("nothing_usable", reasons, gl.text(record))

    def test_invalid_stop_level_is_a_config_key_error(self):
        record = run(self.reads, make_config(auto_detect={"guide_layout_stop_loss": 2}), self.ref)
        self.assertEqual((record["status"], record["reason"]), ("error", "config_key"))

    def test_unreadable_reference_and_missing_key(self):
        record = run(self.reads, make_config(), self.ref.drop(columns=["position"]))
        self.assertEqual((record["status"], record["reason"]), ("error", "reference_unreadable"))
        cfg = make_config()
        del cfg["grna_matching"]["max_lev_dist_ibar"]
        record = run(self.reads, cfg, self.ref)
        self.assertEqual((record["status"], record["reason"]), ("error", "config_key"))


class ToleratedAndAlteredReadsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ref = make_reference()

    def test_bad_cycle_gives_no_stop(self):
        # A random base at one stem position in 90% of the reads (within Step 3's tolerance).
        def bad_cycle(read, rng):
            position = 7 + len(TSO) + 20 + 5
            if rng.random() < 0.9:
                read = read[:position] + rng.choice("ACGT") + read[position + 1:]
            return read
        record = run(make_reads(self.ref, mutate=bad_cycle), make_config(), self.ref)
        self.assertNotEqual(record["status"], "error", gl.text(record))
        self.assertEqual(a11(record)[0]["status"], "ok")

    def test_tolerated_difference_gives_no_finding(self):
        stem = STEM[:4] + ("A" if STEM[4] != "A" else "C") + STEM[5:]
        record = run(make_reads(self.ref), make_config(fixed_seq_2=stem), self.ref)
        self.assertEqual(a11(record)[0]["status"], "ok", gl.text(record))
        self.assertEqual(record["loss"], 0.0)
        self.assertEqual(record["remedy"], [])

    def test_short_reads(self):
        record = run(make_reads(self.ref, read_length=70), make_config(grna_lengths=[19]), self.ref)
        self.assertEqual(rows_of(record, "A12")[0]["status"], "error", gl.text(record))
        self.assertFalse(any(r["reason"] == "measured_loss" and r["status"] == "error" for r in a11(record)))

    def test_short_read_mode_runs_steps_own_truncated_matching(self):
        # single-guide, no iBAR: reads end inside the stem; Step 3's short-read path decides
        ref = self.ref.assign(ibar_seq="")
        reads = make_reads(ref, read_length=7 + len(TSO) + 20 + 8)
        record = run(reads, make_config(ibar_length=0, fixed_seq_4=""), ref)
        self.assertEqual(record["status"], "ok", gl.text(record))
        self.assertGreater(record["configured"]["E"], 0.9)
        self.assertEqual(rows_of(record, "A12")[0]["status"], "ok")

    def test_insufficient_and_allow_small_input(self):
        reads = make_reads(self.ref, n=50)
        record = run(reads, make_config(), self.ref)
        self.assertEqual(record["status"], "insufficient")
        self.assertEqual(a11(record)[-1]["reason"], "few_tso_reads")
        record = run(reads, make_config(auto_detect={"allow_small_input": True}), self.ref)
        self.assertEqual(record["status"], "warn")
        self.assertEqual(run([], make_config(), self.ref)["status"], "insufficient")


class OverrideRecordDeterminismTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ref = make_reference()
        cls.reads = make_reads(cls.ref)
        cls.wrong = make_config(fixed_seq_2="ACGTACGTACGTACGTACGT")
        cls.record = run(cls.reads, cls.wrong, cls.ref)

    def test_override_downgrades_and_is_recorded(self):
        record = run(self.reads, make_config(fixed_seq_2="ACGTACGTACGTACGTACGT",
                                             auto_detect={"on_mismatch": "warn"}), self.ref)
        self.assertEqual(record["status"], "warn")
        self.assertEqual(record["overridden"], "error")
        results = barcode_detect.guide_layout_results(record)
        report = barcode_detect.DetectionReport(results=results, summary={"guide_layout": record},
                                                library="L1", arm="grna", on_mismatch="warn")
        self.assertEqual(report.blocking(), [])
        self.assertIn("A11:guide layout (auto_detect.on_mismatch)", report.overrides)
        strict = barcode_detect.DetectionReport(results=results, summary={}, library="L1", arm="grna")
        self.assertEqual([r.id for r in strict.blocking()], ["A11"])
        line = strict.blocking()[0].line()
        self.assertNotIn("\n", line)
        self.assertIn("grna_structure.fixed_seq_2", line)
        self.assertIn("-- remedy: grna_structure.fixed_seq_2", line)
        with self.assertRaises(barcode_detect.DetectionError):
            strict.raise_if_blocking()

    def test_remedy_applied_gives_ok(self):
        self.assertEqual(self.record["status"], "error")
        cfg, ref = gl.changes_apply(self.wrong, self.ref, self.record["remedy_changes"])
        second = run(self.reads, cfg, ref)
        self.assertEqual(second["status"], "ok", gl.text(second))

    def test_the_record(self):
        record = self.record
        for key in ("version", "step3_sha256", "status", "reason", "rows", "sample", "configured", "winner",
                    "winner_changes", "winner_better", "layouts", "loss", "loss_U", "loss_E", "recovered_reads",
                    "recovered_exact", "remedy", "remedy_changes", "validation", "nested_pairs", "proposer",
                    "evaluations", "seconds", "params", "reads_with_tso", "read_length", "reference"):
            self.assertIn(key, record)
        self.assertEqual(record["params"]["stop_loss"], 0.5)
        json.dumps(record, default=str)
        compact = gl.stats_record(record)
        self.assertEqual(compact["status"], "error")
        self.assertEqual(compact["configured"]["U"], record["configured"]["U"])
        self.assertIn("winner", compact)
        self.assertEqual(compact["remedy"], record["remedy"])
        row = gl.uns_row("L1", compact, source=gl.SOURCE_DEDICATED)
        self.assertEqual(tuple(row), gl.UNS_COLUMNS)
        self.assertEqual(row["status"], "error")
        self.assertAlmostEqual(row["usable_winner"], record["winner"]["U"])
        self.assertEqual(json.loads(row["record_json"])["status"], "error")
        results = barcode_detect.guide_layout_results(record)
        self.assertEqual({r.id for r in results}, {r["id"] for r in record["rows"]})
        report = barcode_detect.DetectionReport(results=results, summary={"guide_layout": record},
                                                library="L1", arm="grna")
        self.assertEqual(barcode_detect.guide_layout_summary(report)["status"], "error")
        self.assertIn("guide_layout: guide layout: error", report.text())

    def test_step1c_row(self):
        record = gl.check(self.reads, self.wrong, self.ref, library="L1", source=gl.SOURCE_STEP1C)
        self.assertEqual(record["status"], "not_checked")
        self.assertEqual(record["rows"][0]["message"].split(":")[0], "not checked (Step 1c)")
        results = barcode_detect.guide_layout_results(record)
        self.assertEqual([(r.id, r.status) for r in results], [("A11", "skipped")])
        row = gl.uns_row("L1", None, source=gl.SOURCE_STEP1C)
        self.assertEqual((row["status"], row["reason"]), ("not_checked", "step1c"))
        self.assertTrue(barcode_detect.step1c_enabled({"gex_decontamination": {"step1c": {"enabled": True}}}))
        self.assertFalse(barcode_detect.step1c_enabled({}))

    def test_config_without_guide_layout_is_skipped(self):
        record = gl.check(self.reads, {"paths": {}}, library="L1")
        self.assertEqual((record["status"], record["reason"]), ("skipped", "no_guide_layout"))
        results = barcode_detect.guide_layout_results(record)
        self.assertEqual([(r.id, r.status) for r in results], [("A11", "skipped")])

    def test_design_aware_route_is_skipped(self):
        cfg = copy.deepcopy(self.wrong)
        cfg["guide_design"] = {"enabled": True}
        record = gl.check(self.reads, cfg, self.ref, library="L1")
        self.assertEqual(record["status"], "skipped")

    def test_determinism(self):
        again = run(self.reads, self.wrong, self.ref)

        def strip(value):
            if isinstance(value, dict):
                return {k: strip(v) for k, v in value.items() if k not in ("seconds",)}
            if isinstance(value, list):
                return [strip(v) for v in value]
            return value
        self.assertEqual(json.dumps(strip(again), sort_keys=True, default=str),
                         json.dumps(strip(self.record), sort_keys=True, default=str))


class AfterRecheckTest(unittest.TestCase):
    """Defects found by the adversarial re-check of the implemented module; each test fails on the module
    before the fix."""

    @classmethod
    def setUpClass(cls):
        cls.ref = make_reference()
        cls.reads = make_reads(cls.ref)

    def test_stop_message_follows_the_stop_level(self):
        wrong = make_config(fixed_seq_2="ACGTACGTACGTACGTACGT", auto_detect={"guide_layout_stop_loss": 0.1})
        line = a11(run(self.reads, wrong, self.ref))[0]["message"]
        self.assertIn("raises both measures by at least 11%", line)
        self.assertNotIn("doubles", line)
        line = a11(run(self.reads, make_config(fixed_seq_2="ACGTACGTACGTACGTACGT"), self.ref))[0]["message"]
        self.assertIn("at least doubles both measures", line)

    def test_remedy_lines_pasted_as_text_keep_the_block(self):
        import yaml
        wrong = make_config(fixed_seq_2="ACGTACGTACGTACGTACGT")
        record = run(self.reads, wrong, self.ref)
        self.assertNotIn("grna_structure:", [line.split("#")[0].strip() for line in record["remedy"]])
        self.assertTrue(all(line.startswith("grna_structure.") for line in record["remedy"]), record["remedy"])
        text = gl.text(record)
        self.assertIn("inside the existing grna_structure block", text)
        # The printed lines appended to the config text do not replace the grna_structure block.
        appended = yaml.safe_load(yaml.safe_dump(wrong, sort_keys=False) + "\n" + "\n".join(record["remedy"]))
        self.assertEqual(appended["grna_structure"], wrong["grna_structure"])
        # Set inside the block as the header says: the measured layout, every other key kept.
        keys = [line.split(":", 1)[0][len("grna_structure."):] for line in record["remedy"]]
        values = [json.loads(line.split(":", 1)[1].split("#")[0]) for line in record["remedy"]]
        fixed = copy.deepcopy(wrong)
        fixed["grna_structure"].update(zip(keys, values))
        self.assertEqual(fixed["grna_structure"]["fixed_seq_2"], STEM)
        self.assertEqual(run(self.reads, fixed, self.ref)["status"], "ok")

    def test_short_read_hint_only_for_a_single_guide_reference(self):
        dual_ref = make_reference(dual=True)
        dual = make_config(single_guide_mode=False, fixed_seq_3=STEM_B, fixed_seq_5=TRACR_B)
        record = run(make_reads(dual_ref, read_length=60), dual, dual_ref)
        row = rows_of(record, "A12")[0]
        self.assertEqual(row["status"], "error", gl.text(record))
        self.assertNotIn("single_guide_mode: true for short-read mode", row["message"])
        self.assertIn("needs a single-guide reference", row["message"])
        record = run(make_reads(self.ref, read_length=60), make_config(), self.ref)
        self.assertIn("single_guide_mode: true for short-read mode", rows_of(record, "A12")[0]["message"])

    def test_reference_with_blank_cells_names_the_rows(self):
        empty_row = pd.concat([self.ref, pd.DataFrame([{c: float("nan") for c in self.ref.columns}])],
                              ignore_index=True)
        record = run(self.reads, make_config(), empty_row)
        self.assertEqual((record["status"], record["reason"]), ("error", "reference_unreadable"), gl.text(record))
        message = rows_of(record, "A10")[0]["message"]
        self.assertIn("1 row (61 (empty grna_name)) with an empty grna_seq", message)
        self.assertNotIn("dual-guide", message)
        blank_ibar = self.ref.copy()
        blank_ibar.loc[[2, 4], "ibar_seq"] = float("nan")
        record = run(self.reads, make_config(), blank_ibar)
        self.assertEqual(record["reason"], "reference_unreadable")
        self.assertIn("2 rows (3 (grna_name 'g2'), 5 (grna_name 'g4')) with an empty ibar_seq",
                      rows_of(record, "A10")[0]["message"])
        # Config validation (Step 1a) reads the file as Step 3 does and names the same rows.
        import tempfile
        from pathlib import Path
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "reference.csv"
            blank_ibar.to_csv(path, index=False)
            cfg = make_config()
            cfg["paths"] = {"grna_reference": str(path)}
            result = gl.validate_config(cfg)
        self.assertEqual((result["status"], result["reason"]), ("error", "reference_unreadable"))
        self.assertIn("with an empty ibar_seq", result["errors"][0])
        # Without an iBAR in the layout Step 3 does not read the iBAR column: no stop.
        no_ibar = blank_ibar.assign(ibar_seq=float("nan"))
        reads = make_reads(no_ibar.assign(ibar_seq=""), read_length=7 + len(TSO) + 20 + 8)
        self.assertEqual(run(reads, make_config(ibar_length=0, fixed_seq_4=""), no_ibar)["status"], "ok")

    def test_positions_read_as_floats_are_integers(self):
        floats = self.ref.assign(position=1.0)
        record = run(self.reads, make_config(), floats)
        self.assertEqual(rows_of(record, "A10")[0]["status"], "ok", gl.text(record))
        self.assertEqual(record["status"], "ok")
        bad = self.ref.astype({"position": object})
        bad.loc[7, "position"] = "x"
        a = gl.a10(make_config(), bad)
        self.assertEqual(a["status"], "warn")
        self.assertIn("1 row (8 (grna_name 'g7')) of paths.grna_reference have a position that is not an integer",
                      a["warnings"][0])

    def test_a10_setting_together_with_a_tso_candidate(self):
        # OPS-like: spacers of 19 and 20 nt, configured lengths [20, 21] and a TSO without its last base. The
        # configured window starts one base early, so most reads match one edit away; reads that lack the
        # TSO's last base (20 %) still match exactly, so the configured layout keeps exact reads. The TSO fix
        # alone loses the 19-nt guides, the length fix alone the 20-nt guides; together they are the vector
        # layout. 30 % of the reads carry a spacer error that the configured layout cannot absorb with
        # max_lev_dist 1, so the measured layout raises both measures.
        ref = self.ref.copy()
        ref.loc[:29, "grna_seq"] = [s[:19] for s in ref.loc[:29, "grna_seq"]]

        def mutate(read, rng):
            if rng.random() < 0.3:
                p = 7 + len(TSO) + 5
                read = read[:p] + ("A" if read[p] != "A" else "C") + read[p + 1:]
            if rng.random() < 0.2:
                read = read[:7 + len(TSO) - 1] + read[7 + len(TSO):]
            return read
        reads = make_reads(ref, mutate=mutate)
        cfg = make_config(grna_lengths=[20, 21], fixed_seq_1=TSO[:-1])
        cfg["grna_matching"]["max_lev_dist"] = 1
        record = run(reads, cfg, ref)
        self.assertGreater(record["configured"]["E"], 0.0)
        self.assertEqual(rows_of(record, "A10")[0]["status"], "error")
        self.assertEqual(record["remedy_changes"], {"fixed_seq_1": TSO, "grna_lengths": [19, 20]}, gl.text(record))
        self.assertGreater(record["loss"], 0.01)
        fixed, fixed_ref = gl.changes_apply(cfg, ref, record["remedy_changes"])
        self.assertNotEqual(run(reads, fixed, fixed_ref)["status"], "error")

    def test_a10_without_remedy_says_what_was_measured(self):
        # The same pair without spacer errors: the measured layout passes A10 but does not raise usable
        # reads, so it is not a remedy; the message says so, and that the reference fits the reads.
        cfg = make_config(grna_lengths=[21], fixed_seq_1=TSO[:-1])
        record = run(self.reads, cfg, self.ref)
        row = rows_of(record, "A10")[0]
        self.assertEqual(row["status"], "error", gl.text(record))
        self.assertEqual(record["remedy"], [])
        self.assertEqual(record["winner_changes"], {"fixed_seq_1": TSO, "grna_lengths": [20]})
        self.assertIn("The best measured layout that passes this check", row["message"])
        self.assertIn("do not point to another library's reference", row["message"])
        self.assertNotIn("is it the reference of this library?", row["message"])


class Step5TableTest(unittest.TestCase):
    def test_uns_guide_layout_detection_rows(self):
        import importlib.util
        import tempfile
        import types
        from pathlib import Path

        import yaml
        root = Path(__file__).resolve().parents[1]
        spec = importlib.util.spec_from_file_location("step5_for_guide_layout", root / "scripts/05_build_anndata.py")
        step5 = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(step5)
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / "grna_barcodes").mkdir()
            record = {"status": "warn", "reason": "measured_loss", "loss": 0.2, "loss_U": 0.2, "loss_E": 0.6,
                      "recovered_reads": 900, "recovered_exact": 3000, "configured": {"U": 0.4, "E": 0.1},
                      "winner": {"U": 0.5, "E": 0.25}, "remedy": ["grna_structure:   # measured layout"]}
            (out / "grna_barcodes" / "all_extraction_stats.yaml").write_text(yaml.safe_dump(
                {"C1": {"layout_detection": {"guide_layout": record}}}))
            cfg = {"libraries": [{"sublibrary_name": "C1", "grna_prefix": "_g1_"},
                                 {"sublibrary_name": "C2", "grna_prefix": "_g2_"},
                                 {"sublibrary_name": "C3"}]}
            plan = types.SimpleNamespace(cfg=cfg, libraries=["C1", "C2", "C3"], output_dir=out, step1c_enabled=True)
            table = step5.guide_layout_table(plan)
        self.assertEqual(list(table.columns), list(gl.UNS_COLUMNS))
        self.assertEqual(list(table["status"]), ["warn", "absent", "not_checked"])
        self.assertEqual(list(table["source"]), ["dedicated", "dedicated", "gex_step1c"])
        self.assertAlmostEqual(table["loss_E"].iloc[0], 0.6)
        self.assertAlmostEqual(table["exact_winner"].iloc[0], 0.25)
        self.assertEqual(json.loads(table["record_json"].iloc[0])["reason"], "measured_loss")
        self.assertEqual(list(table.index), ["0", "1", "2"])


class ConfigValidationTest(unittest.TestCase):
    def test_tolerance_keys_warn(self):
        cfg = make_config(tso_max_edit_dist=0)
        cfg["grna_matching"]["max_lev_dist"] = 1
        keys = [w["key"] for w in gl.validate(cfg)]
        self.assertEqual(keys, ["grna_structure.tso_max_edit_dist", "grna_matching.max_lev_dist"])
        self.assertEqual(gl.validate(make_config()), [])

    def test_a10_at_config_validation(self):
        import tempfile
        from pathlib import Path
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "reference.csv"
            make_reference().to_csv(path, index=False)
            cfg = make_config(grna_lengths=[19])
            cfg["paths"] = {"grna_reference": str(path)}
            result = gl.validate_config(cfg)
            self.assertEqual(result["status"], "error")
            self.assertIn("grna_structure.grna_lengths", result["errors"][0])
            out = io.StringIO()
            with redirect_stdout(out):
                self.assertTrue(gl.print_config_validation(result, prefix="[x]"))
                self.assertFalse(gl.print_config_validation(result, prefix="[x]", on_mismatch="warn"))
            self.assertIn("overridden by auto_detect.on_mismatch: warn", out.getvalue())
            self.assertIn("grna_structure.grna_lengths", gl.config_validation_error(result))
            cfg = make_config()
            cfg["paths"] = {"grna_reference": str(path)}
            self.assertEqual(gl.validate_config(cfg)["status"], "ok")
            cfg["paths"] = {"grna_reference": str(Path(tmp) / "absent.csv")}
            self.assertEqual(gl.validate_config(cfg)["status"], "skipped")


class Step3RefactorTest(unittest.TestCase):
    """build_matching_config equals the dict Step 3's main() built before it was factored out."""

    @staticmethod
    def old_block(S3, cfg, ref_df):
        # The block of main() from `gs = cfg['grna_structure']` to `config_dict = {...}`
        # (legacy matcher, no design contract), copied as it was.
        compat = S3.pipeline_config.guide_options(cfg)['grna_matching_compat']
        gs = cfg['grna_structure']
        gm = cfg['grna_matching']
        design_contract = None
        single_guide_mode = gs.get('single_guide_mode', False)
        tso_seq = gs['fixed_seq_1']
        stem1 = gs['fixed_seq_2']
        stem2 = gs.get('fixed_seq_3', None) if not single_guide_mode else None
        tracr1 = gs.get('fixed_seq_4', None)
        tracr2 = gs.get('fixed_seq_5', None) if not single_guide_mode else None
        grna_lengths = gs.get('grna_lengths', [20, 21])
        ibar_length = gs.get('ibar_length', 7)
        anchor_max_mm = gs['fixed_seq_max_mismatches']
        tso_max_dist = gs.get('tso_max_edit_dist', 3)
        short_read_mode = single_guide_mode and ibar_length == 0 and not design_contract
        combined_lookup = {}
        ref_grna_to_target = {}
        for _, row in ref_df.iterrows():
            combined_lookup[(row['grna_seq'], row['ibar_seq'])] = (
                row['grna_name'], row['target_gene'], row.get('pair_id', ''), row.get('target_combo', ''))
            ref_grna_to_target[row['grna_name']] = row['target_gene']
        grna_to_ibars = defaultdict(list)
        for _, row in ref_df.iterrows():
            grna_to_ibars[row['grna_name']].append(row['ibar_seq'])
        grna_to_ibars = dict(grna_to_ibars)
        grna_name_to_position = {}
        for _, row in ref_df.iterrows():
            grna_name_to_position[row['grna_name']] = row['position']
        if compat:
            grna_dedup = ref_df.drop_duplicates('grna_name')
        else:
            grna_dedup = ref_df.drop_duplicates(['grna_name', 'grna_seq'])
        grna_seq_to_names = defaultdict(list)
        for _, row in grna_dedup.iterrows():
            grna_seq_to_names[row['grna_seq']].append(row['grna_name'])
        unique_grna_seqs = list(grna_seq_to_names.keys())
        unique_seq_ids = list(range(len(unique_grna_seqs)))
        seq_id_to_names = {i: names for i, names in zip(unique_seq_ids, grna_seq_to_names.values())}
        ibar_seqs = ref_df['ibar_seq'].unique().tolist()
        return {
            'design_contract': design_contract,
            'tso_seq': tso_seq, 'stem1': stem1, 'stem2': stem2, 'tracr1': tracr1, 'tracr2': tracr2,
            'grna_lengths': grna_lengths, 'ibar_length': ibar_length,
            'anchor_max_mm': anchor_max_mm, 'tso_max_dist': tso_max_dist,
            'max_lev_grna': gm['max_lev_dist'], 'max_lev_ibar': gm['max_lev_dist_ibar'],
            'grna_seqs': unique_grna_seqs, 'grna_names': unique_seq_ids, 'seq_id_to_names': seq_id_to_names,
            'ibar_seqs': ibar_seqs, 'ibar_names': ibar_seqs, 'combined_lookup': combined_lookup,
            'ref_grna_to_target': ref_grna_to_target, 'grna_to_ibars': grna_to_ibars,
            'grna_name_to_position': grna_name_to_position, 'single_guide_mode': single_guide_mode,
            'short_read_mode': short_read_mode, 'truncated_lengths': [],
            'save_failed_reads': gm.get('save_failed_reads', False), 'grna_matching_compat': compat,
        }

    def test_build_matching_config_equals_the_old_block(self):
        S3, _ = gl.step3()
        ref = make_reference(dual=True)
        ref = pd.concat([ref, ref.iloc[:3].assign(grna_seq=lambda f: f["grna_seq"].str[::-1])], ignore_index=True)
        cases = [make_config(), make_config(single_guide_mode=False, fixed_seq_3=STEM_B, fixed_seq_5=TRACR_B),
                 make_config(ibar_length=0), make_config(grna_lengths=[19, 20, 21])]
        compat = make_config()
        compat["grna_matching"]["compat"] = "v2_1"
        saved = make_config()
        saved["grna_matching"]["save_failed_reads"] = True
        default_lengths = make_config()
        del default_lengths["grna_structure"]["grna_lengths"], default_lengths["grna_structure"]["tso_max_edit_dist"]
        for cfg in cases + [compat, saved, default_lengths]:
            with self.subTest(cfg=cfg["grna_structure"], matching=cfg["grna_matching"]):
                compat_value = S3.pipeline_config.guide_options(cfg)['grna_matching_compat']
                self.assertEqual(S3.build_matching_config(cfg, ref, None, compat=compat_value),
                                 self.old_block(S3, cfg, ref))

    def test_work_counter_counts_distance2_comparisons(self):
        S3, _ = gl.step3()
        matcher = S3.NeighborhoodMatcher(["AAAAAAAA", "CCCCCCCC", "GGGGGGGGG"], ["a", "c", "g"], max_dist=3)
        S3.MATCH_WORK["comparisons"] = 0
        self.assertEqual(matcher.match("AAAAAAAA")[1], 0)
        self.assertEqual(S3.MATCH_WORK["comparisons"], 0)
        self.assertEqual(matcher.match("AAAAAACC")[1], 2)
        self.assertEqual(S3.MATCH_WORK["comparisons"], 3)   # every reference of lengths 5..11


if __name__ == "__main__":
    unittest.main()
