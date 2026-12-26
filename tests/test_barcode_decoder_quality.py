"""Tests of scripts/barcode_decoder_quality.py and scripts/barcode_decoder_eval.py.

DESIGN.md section 5.2. Run from the repository root:
    python -B -m unittest discover -s tests -p test_barcode_decoder_quality.py

Layouts and profiles are small stand-ins carrying only the attributes the
decoders read (DESIGN.md sections 4.5 and 5.1).
"""

import contextlib
import gzip
import io
import json
import math
import random
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import yaml

from scripts import barcode_decoder as bd
from scripts import barcode_layout as bl
from scripts import pipeline_config as pc
from scripts import barcode_decoder_eval as ev
from scripts import barcode_decoder_quality as bq

V3 = SimpleNamespace(
    name="v3", length=58, umi=(0, 10), rounds={1: (50, 58), 2: (30, 38), 3: (10, 18)}
)
LINKER_23 = "ATGAGGGGTCAG"
LINKER_12 = "TCCAACCACCTC"
UMI = "ACGTACGTAC"

# Round 1 holds a pair at Hamming distance 2 (AAAAAAAA / AAAAAACC) for ties.
ROUND1 = ["AAAAAAAA", "AAAAAACC", "CCCCCCCC", "GGGGGGGG", "ACGTACGT"]
ROUND2 = ["TTTTTTTT", "CACACACA", "GTGTGTGT"]
ROUND3 = ["AACCGGTT", "TTGGCCAA", "ATATATAT"]
SETS = {1: ROUND1, 2: ROUND2, 3: ROUND3}
A = ("AAAAAAAA", "TTTTTTTT", "AACCGGTT")
B = ("AAAAAACC", "TTTTTTTT", "AACCGGTT")
C = ("CCCCCCCC", "CACACACA", "TTGGCCAA")
D = ("ACGTACGT", "GTGTGTGT", "ATATATAT")

ROOT = Path(__file__).resolve().parents[1]
CUSTOM_DIR = ROOT / "references" / "barcode_sets" / "custom"

HIGH = "I"  # Phred 40
HARNESS_E_CHEM = (0.001, 0.004, 0.02)


def q(phred: int) -> str:
    return chr(33 + phred)


def make_layout(sets=None, structure=V3, sample_wells=None):
    sets = sets or SETS
    rounds = {}
    for rnd in (1, 2, 3):
        rounds[rnd] = SimpleNamespace(
            by_sequence={
                sequence: SimpleNamespace(wind=index + 1)
                for index, sequence in enumerate(sets[rnd])
            }
        )
    layout = SimpleNamespace(
        library="LIBQ",
        whitelist_identity="test-identity",
        restrict_to_declared_wells=False,
        read_structure=structure,
        rounds=rounds,
    )
    if sample_wells is not None:
        wells = frozenset(sample_wells)
        layout.round1_well_state = lambda wind: "sample" if wind in wells else "undeclared"
    return layout


def make_profile(**overrides):
    values = dict(
        arm="gex",
        mode="quality",
        max_distance=2,
        calibration_first_record=0,
        calibration_n_records=100,
        calibration_fallback_head=False,
        min_cdna_length=45,
        min_barcode_read_length=58,
        min_posterior=0.99,
        e_chem=(0.004, 0.004, 0.004),
        junk_rate=0.15,
        alpha=0.0,
        prior_min_count=None,
    )
    values.update(overrides)
    return SimpleNamespace(**values)


def make_calibration(counts, threshold):
    total = sum(counts.values())
    return bd.Calibration(
        counts=dict(counts),
        threshold=threshold,
        n_sampled=max(total, 1),
        n_perfect=total,
        window_used="primary",
        first_record=0,
        round_exact=(total, total, total),
        round_q30=(1.0, 1.0, 1.0),
    )


def decoders(counts, threshold=5, sets=None, **profile_overrides):
    layout = make_layout(sets)
    calibration = make_calibration(counts, threshold)
    parity = bd.make_decoder(layout, calibration, make_profile(mode="parity", **profile_overrides))
    quality = bd.make_decoder(layout, calibration, make_profile(**profile_overrides))
    return parity, quality


def error(phred, e_chem=0.004):
    """Hand formula of DESIGN.md 5.2, written out independently of the module."""
    e_seq = min(0.75, 10 ** (-phred / 10))
    return 1 - (1 - e_seq) * (1 - e_chem)


def barcode_read(bc1, bc2, bc3, umi=UMI):
    return umi + bc3 + LINKER_23 + bc2 + LINKER_12 + bc1


class PerBaseErrorTests(unittest.TestCase):
    def test_error_formula(self):
        self.assertAlmostEqual(bq.sequencing_error(30), 0.001, places=15)
        self.assertAlmostEqual(bq.per_base_error(30, 0.004), 1 - 0.999 * 0.996, places=15)
        self.assertAlmostEqual(bq.per_base_error(40, 0.0), 1e-4, places=15)

    def test_sequencing_error_is_clipped_at_075(self):
        self.assertEqual(bq.sequencing_error(0), 0.75)
        self.assertEqual(bq.sequencing_error(1), 0.75)  # 0.794 clipped
        self.assertAlmostEqual(bq.sequencing_error(2), 10 ** -0.2, places=15)
        self.assertAlmostEqual(bq.per_base_error(0, 0.004), 1 - 0.25 * 0.996, places=15)

    def test_round_likelihood_by_hand(self):
        raw, candidate = "AAAAAAAC", "AAAAAAAA"
        qual = HIGH * 6 + q(20) + q(10)
        expected = (1 - error(40)) ** 6 * (1 - error(20)) * (error(10) / 3)
        self.assertAlmostEqual(bq.round_likelihood(raw, candidate, qual, 0.004), expected, places=15)
        self.assertAlmostEqual(
            bq.round_likelihood(raw, candidate, qual.encode(), 0.004), expected, places=15
        )
        with self.assertRaises(bd.BarcodeDecoderError):
            bq.round_likelihood(raw, candidate, qual[:-1], 0.004)


class PosteriorTests(unittest.TestCase):
    def test_single_candidate_posterior_by_hand(self):
        parity, quality = decoders({A: 100, C: 50}, threshold=5)
        raw1 = "AAAAAAAG"  # one substitution from AAAAAAAA; AAAAAACC is at distance 2
        quals = (HIGH * 7 + q(30), HIGH * 8, HIGH * 8)
        # Candidates within Hamming 2: AAAAAAAA (1) and AAAAAACC (2); only A has a prior.
        likelihood = (1 - error(40)) ** 7 * (error(30) / 3)
        triple_weight = 0.85 * 1.0 * likelihood
        junk_weight = 0.15 * 4.0 ** -8
        expected = triple_weight / (triple_weight + junk_weight)
        decision = quality.decode(raw1, A[1], A[2], quals)
        self.assertEqual(decision.status, "corrected")
        self.assertEqual(decision.sequences, A)
        self.assertEqual(decision.distances, (1, 0, 0))
        self.assertAlmostEqual(decision.posterior, expected, places=14)
        self.assertEqual(parity.decode(raw1, A[1], A[2]).sequences, A)

    def test_two_supported_triples_prior_and_quality_by_hand(self):
        # AAAAAAAC is one substitution from both AAAAAAAA (position 8) and
        # AAAAAACC (position 7). Parity: two supported triples -> ambiguous.
        parity, quality = decoders({A: 300, B: 100}, threshold=5)
        raw1 = "AAAAAAAC"
        self.assertEqual(parity.decode(raw1, A[1], A[2]).status, "ambiguous")

        # Equal qualities: the likelihoods are equal; priors 3:1 decide.
        quals = (HIGH * 8, HIGH * 8, HIGH * 8)
        l_common = (1 - error(40)) ** 7 * (error(40) / 3)
        w_a = 0.85 * 0.75 * l_common
        w_b = 0.85 * 0.25 * l_common
        junk = 0.15 * 4.0 ** -8
        decision = quality.decode(raw1, A[1], A[2], quals)
        self.assertEqual(decision.status, "ambiguous")
        self.assertAlmostEqual(decision.posterior, w_a / (w_a + w_b + junk), places=14)

        # A low-quality base at position 8 makes the AAAAAAAA reading likely.
        quals = (HIGH * 7 + q(3), HIGH * 8, HIGH * 8)
        l_a = (1 - error(40)) ** 7 * (error(3) / 3)  # mismatch at the Q3 base
        l_b = (1 - error(40)) ** 6 * (error(40) / 3) * (1 - error(3))
        w_a = 0.85 * 0.75 * l_a
        w_b = 0.85 * 0.25 * l_b
        decision = quality.decode(raw1, A[1], A[2], quals)
        self.assertEqual(decision.status, "corrected")
        self.assertEqual(decision.sequences, A)
        self.assertAlmostEqual(decision.posterior, w_a / (w_a + w_b + junk), places=14)

    def test_alpha_and_prior_min_count(self):
        # B has count 3: no prior under the parity threshold 5, a prior with
        # prior_min_count 0; alpha adds to both counts.
        counts = {A: 9, B: 3}
        quals = (HIGH * 8, HIGH * 8, HIGH * 8)
        raw1 = "AAAAAAAC"
        _parity, quality = decoders(counts, threshold=5)
        l_common = (1 - error(40)) ** 7 * (error(40) / 3)
        junk = 0.15 * 4.0 ** -8
        decision = quality.decode(raw1, A[1], A[2], quals)
        self.assertAlmostEqual(decision.posterior, 0.85 * l_common / (0.85 * l_common + junk), places=14)

        _parity, quality = decoders(counts, threshold=5, prior_min_count=0, alpha=1.0)
        w_a = 0.85 * (10 / 14) * l_common
        w_b = 0.85 * (4 / 14) * l_common
        decision = quality.decode(raw1, A[1], A[2], quals)
        self.assertEqual(decision.status, "ambiguous")
        self.assertAlmostEqual(decision.posterior, w_a / (w_a + w_b + junk), places=14)

    def test_triple_posteriors_helper(self):
        posteriors, junk = bq.triple_posteriors({A: 0.5, B: 0.25}, {A: 1.0, B: 3.0}, 0.1, 0.2)
        w_a, w_b, w_j = 0.8 * 0.25 * 0.5, 0.8 * 0.75 * 0.25, 0.2 * 0.1
        total = w_a + w_b + w_j
        self.assertAlmostEqual(posteriors[A], w_a / total, places=15)
        self.assertAlmostEqual(posteriors[B], w_b / total, places=15)
        self.assertAlmostEqual(junk, w_j / total, places=15)
        self.assertEqual(bq.triple_posteriors({A: 1.0}, {A: 0.0}, 0.1, 0.2), ({}, None))

    def test_two_inexact_rounds_multiply(self):
        _parity, quality = decoders({C: 40}, threshold=5)
        raw1, raw2 = "CCCCCCCA", "CACACACC"
        quals = (HIGH * 8, HIGH * 7 + q(20), HIGH * 8)
        l1 = (1 - error(40)) ** 7 * (error(40) / 3)
        l2 = (1 - error(40)) ** 7 * (error(20) / 3)
        w = 0.85 * l1 * l2
        junk = 0.15 * 4.0 ** -16
        decision = quality.decode(raw1, raw2, C[2], quals)
        self.assertEqual(decision.status, "corrected")
        self.assertAlmostEqual(decision.posterior, w / (w + junk), places=14)


class BehaviourTests(unittest.TestCase):
    def test_ties_are_ambiguous_even_with_a_low_min_posterior(self):
        parity, quality = decoders({A: 100, B: 100}, threshold=5, min_posterior=0.4)
        quals = (HIGH * 8, HIGH * 8, HIGH * 8)
        decision = quality.decode("AAAAAAAC", A[1], A[2], quals)
        self.assertEqual(decision.status, "ambiguous")
        self.assertIsNone(decision.sequences)
        self.assertLess(decision.posterior, 0.5)
        self.assertEqual(parity.decode("AAAAAAAC", A[1], A[2]).status, "ambiguous")

    def test_low_quality_everywhere_is_rejected(self):
        parity, quality = decoders({C: 100}, threshold=5)
        raw1 = "CCCCCCCA"
        quals = (q(2) * 8, HIGH * 8, HIGH * 8)
        likelihood = (1 - error(2)) ** 7 * (error(2) / 3)
        w = 0.85 * likelihood
        expected = w / (w + 0.15 * 4.0 ** -8)
        decision = quality.decode(raw1, C[1], C[2], quals)
        self.assertLess(expected, 0.99)
        self.assertEqual(decision.status, "ambiguous")
        self.assertAlmostEqual(decision.posterior, expected, places=14)
        self.assertEqual(parity.decode(raw1, C[1], C[2]).status, "corrected")

    def test_two_high_quality_mismatches_lose_to_junk(self):
        parity, quality = decoders({C: 100}, threshold=5)
        raw1 = "CCCCCCAA"
        decision = quality.decode(raw1, C[1], C[2], (HIGH * 8,) * 3)
        self.assertEqual(decision.status, "ambiguous")
        self.assertEqual(parity.decode(raw1, C[1], C[2]).status, "corrected")

    def test_below_threshold(self):
        parity, quality = decoders({C: 5, A: 100}, threshold=5)
        decision = quality.decode("CCCCCCCA", C[1], C[2], (HIGH * 8,) * 3)
        self.assertEqual(decision, bd.Decision("below_threshold", None, (1, 0, 0), 0.0))
        self.assertEqual(parity.decode("CCCCCCCA", C[1], C[2]).status, "below_threshold")

    def test_exact_and_no_match_are_the_parity_decisions(self):
        parity, quality = decoders({A: 100}, threshold=5)
        for raws in ((A[0], A[1], A[2]), ("TTTTTTTT", A[1], A[2]), ("acgtacgt", A[1], A[2])):
            self.assertEqual(
                quality.decode(*raws, (HIGH * 8,) * 3), parity.decode(*raws)
            )
        self.assertEqual(quality.counters["parity_exact"], 1)
        self.assertEqual(quality.counters["parity_no_match"], 2)

    def test_agreement_with_parity_on_error_free_and_single_substitution_reads(self):
        rng = random.Random(7)
        sets = {rnd: _separated_whitelist(rng, 24) for rnd in (1, 2, 3)}
        cells = list({tuple(rng.choice(sets[rnd]) for rnd in (1, 2, 3)) for _ in range(80)})
        counts = {cell: 50 for cell in cells}
        parity, quality = decoders(counts, threshold=5, sets=sets)
        for cell in cells:
            self.assertEqual(quality.decode(*cell, (HIGH * 8,) * 3), parity.decode(*cell))
        for cell in cells:
            position = rng.randrange(3)
            raws = list(cell)
            raws[position] = _substitute(rng, raws[position], 1)
            quals = (HIGH * 8,) * 3
            p, qd = parity.decode(*raws), quality.decode(*raws, quals)
            self.assertEqual((qd.status, qd.sequences), (p.status, p.sequences))
            self.assertEqual(qd.status, "corrected")
            self.assertEqual(qd.distances, p.distances)

    def test_indel_candidates_go_through_the_parity_rule(self):
        # CGTACGTA is ACGTACGT with a deletion and an insertion (Levenshtein 2,
        # Hamming 8): no substitution candidate in Round 1.
        parity, quality = decoders({D: 100}, threshold=5)
        raws = ("CGTACGTA", D[1], D[2])
        expected = parity.decode(*raws)
        self.assertEqual(expected.status, "corrected")
        self.assertEqual(quality.decode(*raws, (HIGH * 8,) * 3), expected)
        self.assertEqual(quality.counters["parity_indel_passthrough"], 1)

        parity, quality = decoders({D: 3, A: 100}, threshold=5)
        expected = parity.decode(*raws)
        self.assertEqual(expected.status, "below_threshold")
        self.assertEqual(quality.decode(*raws, (HIGH * 8,) * 3), expected)
        self.assertEqual(quality.counters["parity_indel_only_round"], 1)
        merged = bq.merge_counters(quality.counters, {"parity_indel_only_round": 2})
        self.assertEqual(merged["parity_indel_only_round"], 3)

    def test_parity_decoder_is_unchanged_by_the_quality_decoder(self):
        counts = {A: 300, B: 100, C: 40}
        layout, calibration = make_layout(), make_calibration(counts, 5)
        before = bd.make_decoder(layout, calibration, make_profile(mode="parity"))
        reads = [("AAAAAAAC", A[1], A[2]), ("CCCCCCCA", C[1], C[2]), A, ("CGTACGTA", D[1], D[2])]
        expected = [before.decode(*raws) for raws in reads]
        quality = bd.make_decoder(layout, calibration, make_profile())
        self.assertIsInstance(quality, bq.QualityDecoder)
        for raws in reads:
            quality.decode(*raws, (q(5) * 8,) * 3)
        self.assertEqual([quality.parity.decode(*raws) for raws in reads], expected)
        self.assertEqual(dict(calibration.counts), counts)
        after = bd.make_decoder(layout, calibration, make_profile(mode="parity"))
        self.assertIsInstance(after, bd.ParityDecoder)
        self.assertEqual([after.decode(*raws) for raws in reads], expected)

    def test_read_decoder_integration(self):
        layout, calibration = make_layout(), make_calibration({C: 100}, 5)
        profile = make_profile()
        quality = bd.make_decoder(layout, calibration, profile)
        reader = bd.BarcodeReadDecoder(layout, quality, profile)
        read = barcode_read("CCCCCCCA", C[1], C[2])
        quality_string = "I" * 58
        text = reader.decode_read(100, read, quality_string)
        raw = reader.decode_read_bytes(100, read.encode(), quality_string.encode())
        self.assertEqual(text.decision, raw.decision)
        self.assertEqual(text.status, "corrected")
        reader.stats.check_identity()
        with self.assertRaises(bd.BarcodeDecoderError):
            reader.decode_read(100, read, None)

    def test_quality_input_errors(self):
        _parity, quality = decoders({C: 100}, threshold=5)
        with self.assertRaises(bd.BarcodeDecoderError) as caught:
            quality.decode("CCCCCCCA", C[1], C[2], None)
        self.assertIn("barcode_decoding.gex.mode", str(caught.exception))
        with self.assertRaises(bd.BarcodeDecoderError):
            quality.decode("CCCCCCCA", C[1], C[2], ("I" * 7, "I" * 8, "I" * 8))
        with self.assertRaises(bd.BarcodeDecoderError):
            quality.decode("CCCCCCCA", C[1], C[2], (" " * 8, "I" * 8, "I" * 8))

    def test_profile_errors_name_the_config_key(self):
        layout, calibration = make_layout(), make_calibration({C: 100}, 5)
        for field, value in (
            ("min_posterior", 0.0),
            ("junk_rate", 1.0),
            ("alpha", -1.0),
            ("e_chem", (0.1, 0.1)),
            ("prior_min_count", -1),
        ):
            with self.subTest(field=field):
                with self.assertRaises(bd.BarcodeDecoderError) as caught:
                    bd.make_decoder(layout, calibration, make_profile(**{field: value}))
                self.assertIn(f"barcode_decoding.gex.{field}", str(caught.exception))


def _separated_whitelist(rng, size, length=8, min_hamming=3):
    chosen = []
    while len(chosen) < size:
        candidate = "".join(rng.choice("ACGT") for _ in range(length))
        if all(sum(x != y for x, y in zip(candidate, other)) >= min_hamming for other in chosen):
            chosen.append(candidate)
    return chosen


def _substitute(rng, sequence, n, positions=None):
    positions = positions if positions is not None else rng.sample(range(len(sequence)), n)
    chars = list(sequence)
    for position in positions:
        chars[position] = rng.choice([b for b in "ACGT" if b != chars[position]])
    return "".join(chars)


class EvaluationHarnessTests(unittest.TestCase):
    """The harness on a synthetic read set with known truth."""

    @classmethod
    def setUpClass(cls):
        rng = random.Random(11)
        sets = {rnd: _separated_whitelist(rng, 24) for rnd in (1, 2, 3)}
        sample_wells = range(1, 13)  # Round-1 wells 1-12 loaded, 13-24 undeclared
        cells = []
        while len(cells) < 60:
            cell = (rng.choice(sets[1][:12]), rng.choice(sets[2]), rng.choice(sets[3]))
            if cell not in cells:
                cells.append(cell)
        cls.sets, cls.cells = sets, cells
        cls.layout = make_layout(sets, sample_wells=sample_wells)
        cls.calibration = make_calibration({cell: 50 for cell in cells}, 5)
        # Distinct e_chem per round: a round mix-up shows in the modelled rates.
        cls.profile = make_profile(e_chem=HARNESS_E_CHEM)
        records = []
        cls.n_junk = 0
        for _molecule in range(400):
            cell = rng.choice(cells)
            umi = "".join(rng.choice("ACGT") for _ in range(10))
            cdna = "".join(rng.choice("ACGT") for _ in range(60))
            # one exact read, then two reads with one Q10 substitution in one round
            records.append(cls._record(cell, cell, umi, cdna, None, rng))
            for _ in range(2):
                position = rng.randrange(3)
                raws = list(cell)
                site = rng.randrange(8)
                raws[position] = _substitute(rng, raws[position], 1, [site])
                records.append(cls._record(tuple(raws), cell, umi, cdna, (position, site), rng))
        round1_index = bd.RoundIndex.build(sets[1], 2)
        for _junk in range(60):
            cell = rng.choice(cells)
            raws = list(cell)
            # junk: a Round-1 window with no whitelist barcode within distance 2
            while True:
                raws[0] = "".join(rng.choice("ACGT") for _ in range(8))
                if round1_index.candidates(raws[0]) is None:
                    break
            umi = "".join(rng.choice("ACGT") for _ in range(10))
            cdna = "".join(rng.choice("ACGT") for _ in range(60))
            records.append(cls._record(tuple(raws), None, umi, cdna, None, rng))
            cls.n_junk += 1
        cls.records = records
        cls.report = ev.evaluate(records, cls.layout, cls.calibration, cls.profile, seed=3)

    @staticmethod
    def _record(raws, truth, umi, cdna, low_site, rng):
        read = barcode_read(*raws, umi=umi)
        quality = ["I"] * 58
        if low_site is not None:
            position, site = low_site
            start = V3.rounds[position + 1][0]
            quality[start + site] = q(10)
        return ev.EvalRecord(cdna, read, "".join(quality), truth)

    def test_report_sections(self):
        report = self.report
        for key in (
            "mismatch_by_quality",
            "duplicate_concordance",
            "permutation_false_acceptance",
            "unloaded_round1",
            "parity_comparison",
            "truth",
            "recommendation",
            "decode_stats",
            "quality_routes",
        ):
            self.assertIn(key, report)
        json.dumps(report)  # serialisable
        self.assertEqual(report["reads_gated"], len(self.records))
        for name in ("parity", "quality"):
            stats = bd.DecodeStats.from_dict(report["decode_stats"][name])
            self.assertEqual(stats.number_of_reads, len(self.records))

    def test_truth(self):
        truth = self.report["truth"]
        self.assertEqual(truth["reads"], len(self.records) - self.n_junk)
        for name in ("parity", "quality"):
            self.assertEqual(truth[name]["wrong"], 0)
            self.assertEqual(truth[name]["rejected"], 0)

    def test_duplicate_concordance_and_recommendation(self):
        duplicates = self.report["duplicate_concordance"]
        self.assertEqual(duplicates["slice_length"], 30)
        for name in ("parity", "quality"):
            self.assertEqual(duplicates[name]["n"], 800)
            self.assertEqual(duplicates[name]["count"], 0)
            self.assertTrue(duplicates[name]["n_below_minimum"])
        # n = 800 < 1,000: the recommendation is withheld, the rates are kept.
        recommendation = self.report["recommendation"]
        self.assertIsNone(recommendation["recommend_quality"])
        self.assertTrue(recommendation["n_below_minimum"])
        self.assertEqual(
            recommendation["reason"], "n below 1,000: enlarge the read sample (--max-reads)"
        )
        self.assertEqual(recommendation["parity_discordance"], 0.0)
        self.assertEqual(recommendation["quality_discordance"], 0.0)
        self.assertEqual((recommendation["parity_n"], recommendation["quality_n"]), (800, 800))

    def test_mismatch_by_quality(self):
        section = self.report["mismatch_by_quality"]
        total_mismatches = sum(section[str(rnd)]["mismatches"] for rnd in (1, 2, 3))
        self.assertEqual(total_mismatches, 800)
        for position, rnd in enumerate(("1", "2", "3")):
            rows = {row["phred"]: row for row in section[rnd]["by_phred"]}
            e_chem = HARNESS_E_CHEM[position]
            self.assertEqual(section[rnd]["e_chem_configured"], e_chem)
            self.assertEqual(rows[40]["mismatches"], 0)
            self.assertEqual(rows[10]["mismatches"], rows[10]["bases"])
            self.assertAlmostEqual(rows[10]["modelled_rate"], error(10, e_chem), places=12)
            self.assertAlmostEqual(rows[40]["modelled_rate"], error(40, e_chem), places=12)
            self.assertEqual(section[rnd]["e_chem_estimate"], 0.0)
        junk = section["1"]["junk"]
        self.assertGreater(junk["reads_no_substitution_candidate"], 0)
        self.assertGreater(junk["junk_rate_estimate"], 0.0)

    def test_permutation_and_comparison(self):
        permutation = self.report["permutation_false_acceptance"]
        self.assertEqual(permutation["candidates"], 800)
        self.assertGreater(permutation["permuted"], 0)
        for name in ("parity", "quality"):
            self.assertEqual(permutation[name]["n"], permutation["permuted"])
            self.assertLessEqual(permutation[name]["count"], permutation["permuted"])
        comparison = self.report["parity_comparison"]
        summed = sum(
            comparison[key]
            for key in ("both_same", "both_different_triple", "recovered", "lost", "neither")
        )
        self.assertEqual(summed, comparison["reads"])
        self.assertEqual(comparison["both_different_triple"], 0)

    def test_unloaded_round1(self):
        section = self.report["unloaded_round1"]
        self.assertTrue(section["available"])
        self.assertEqual(section["round1_wells"], 24)
        self.assertEqual(section["undeclared_round1_wells"], 12)
        for name in ("parity", "quality"):
            entry = section[name]["accepted"]
            # no simulated read leaves the loaded wells
            self.assertEqual(entry["reads_in_undeclared_wells"], 0)
            self.assertEqual(entry["round1_error_lower_bound"], 0.0)

    def test_unloaded_round1_counts_reads_in_undeclared_wells(self):
        cell = self.cells[0]
        moved = (self.sets[1][20], cell[1], cell[2])
        decision = bd.Decision("exact", moved, (0, 0, 0), None)
        read = ev._Read("U", None, moved, ("I" * 8,) * 3, decision, decision, None)
        good = bd.Decision("exact", cell, (0, 0, 0), None)
        other = ev._Read("U", None, cell, ("I" * 8,) * 3, good, good, None)
        section = ev.unloaded_round1([read, other, other, other], self.layout)
        entry = section["parity"]["accepted"]
        self.assertEqual(entry["reads_in_undeclared_wells"], 1)
        self.assertAlmostEqual(entry["rate"], 0.25)
        self.assertAlmostEqual(entry["round1_error_lower_bound"], 0.25 * 24 / 12)


class HarnessHelperTests(unittest.TestCase):
    def test_wilson_interval(self):
        low, high = ev.wilson_interval(0, 10)
        self.assertEqual(low, 0.0)
        self.assertAlmostEqual(high, 0.27754, places=4)
        low, high = ev.wilson_interval(5, 10)
        self.assertAlmostEqual(low, 0.23659, places=4)
        self.assertAlmostEqual(high, 0.76341, places=4)
        self.assertIsNone(ev.wilson_interval(0, 0))

    def test_duplicate_discordance_by_hand(self):
        key = ("UMI", "C" * 30)
        exact = bd.Decision("exact", A, (0, 0, 0), None)
        wrong = bd.Decision("corrected", C, (1, 0, 0), None)
        right = bd.Decision("corrected", A, (1, 0, 0), 0.999)
        quals = ("I" * 8,) * 3
        reads = [
            ev._Read("UMI", key, A, quals, exact, exact, None),
            ev._Read("UMI", key, A, quals, exact, exact, None),
            ev._Read("UMI", key, A, quals, wrong, right, None),
            ev._Read("UMI", key, A, quals, right, right, None),
            ev._Read("UMI", ("x", "y"), A, quals, wrong, wrong, None),  # no exact duplicate
        ]
        result = ev.duplicate_concordance(reads, slice_length=30)
        self.assertEqual((result["parity"]["n"], result["parity"]["count"]), (2, 1))
        self.assertEqual((result["quality"]["n"], result["quality"]["count"]), (2, 0))
        # n = 2: a single chance discordance must not decide; withheld.
        withheld = ev.recommend(result)
        self.assertIsNone(withheld["recommend_quality"])
        self.assertEqual(withheld["parity_discordance"], 0.5)
        self.assertEqual(withheld["quality_discordance"], 0.0)

    def test_recommendation_rule(self):
        def entry(count, n):
            value = ev._rate(count, n)
            value["n_below_minimum"] = n < ev.MIN_CONCORDANCE_N
            return value

        cases = (
            (entry(5, 2000), entry(3, 2000), True),
            (entry(5, 2000), entry(5, 2000), True),
            (entry(3, 2000), entry(5, 2000), False),
            (entry(0, 999), entry(0, 2000), None),
            (entry(0, 2000), entry(0, 40), None),
            (entry(0, 0), entry(0, 0), None),
        )
        for parity, quality, expected in cases:
            with self.subTest(parity=parity["n"], quality=quality["n"], expected=expected):
                result = ev.recommend({"parity": parity, "quality": quality})
                self.assertIs(result["recommend_quality"], expected)
                self.assertEqual(result["n_below_minimum"], expected is None)
                if expected is None:
                    self.assertIn("n below 1,000", result["reason"])

    def test_enlarged_sample_size(self):
        recommendation = {"parity_n": 100, "quality_n": 400}
        self.assertEqual(ev.enlarged_sample_size(1000, recommendation, 10**9), 12000)
        self.assertEqual(ev.enlarged_sample_size(1000, {"parity_n": 900, "quality_n": 950}, 10**9), 2000)
        self.assertEqual(ev.enlarged_sample_size(1000, {"parity_n": 0, "quality_n": 0}, 10**9), 4000)
        self.assertEqual(ev.enlarged_sample_size(1000, recommendation, 5000), 5000)

    def test_with_mode(self):
        profile = make_profile(mode="parity")
        self.assertEqual(ev.with_mode(profile, "quality").mode, "quality")
        self.assertEqual(profile.mode, "parity")

    def test_cli_errors_exit_nonzero(self):
        with tempfile.TemporaryDirectory() as folder:
            missing = str(Path(folder) / "absent.yaml")
            stderr = io.StringIO()
            with contextlib.redirect_stderr(stderr):
                status = ev.main(
                    ["--config", missing, "--library", "L", "--arm", "gex",
                     "--out", str(Path(folder) / "out.json")]
                )
            self.assertNotEqual(status, 0)
            self.assertIn("absent.yaml", stderr.getvalue())
            self.assertFalse((Path(folder) / "out.json").exists())


class PerRoundChemistryTests(unittest.TestCase):
    """Each round uses its own e_chem (three different values)."""

    E_CHEM = (0.001, 0.02, 0.08)

    def test_mismatch_in_round_2_uses_round_2_e_chem(self):
        _parity, quality = decoders({C: 100}, threshold=5, e_chem=self.E_CHEM)
        raw2 = "CACACACC"  # one substitution at the last base of CACACACA
        quals = (HIGH * 8, HIGH * 7 + q(25), HIGH * 8)
        e2 = self.E_CHEM[1]
        likelihood = (1 - error(40, e2)) ** 7 * (error(25, e2) / 3)
        w = 0.85 * likelihood
        expected = w / (w + 0.15 * 4.0 ** -8)
        decision = quality.decode(C[0], raw2, C[2], quals)
        self.assertEqual(decision.status, "corrected")
        self.assertEqual(decision.sequences, C)
        self.assertAlmostEqual(decision.posterior, expected, places=14)
        for other in (self.E_CHEM[0], self.E_CHEM[2]):
            wrong = 0.85 * (1 - error(40, other)) ** 7 * (error(25, other) / 3)
            self.assertNotAlmostEqual(
                decision.posterior, wrong / (wrong + 0.15 * 4.0 ** -8), places=6
            )

    def test_mismatches_in_rounds_1_and_3_use_their_own_e_chem(self):
        _parity, quality = decoders({C: 100}, threshold=5, e_chem=self.E_CHEM)
        raw1, raw3 = "CCCCCCCA", "TTGGCCAT"
        quals = (HIGH * 7 + q(30), HIGH * 8, HIGH * 7 + q(20))
        e1, e3 = self.E_CHEM[0], self.E_CHEM[2]
        l1 = (1 - error(40, e1)) ** 7 * (error(30, e1) / 3)
        l3 = (1 - error(40, e3)) ** 7 * (error(20, e3) / 3)
        w = 0.85 * l1 * l3
        expected = w / (w + 0.15 * 4.0 ** -16)
        decision = quality.decode(raw1, C[1], raw3, quals)
        self.assertAlmostEqual(decision.posterior, expected, places=14)
        # The same reads with every round on the Round-1 value give another posterior.
        swapped = 0.85 * (1 - error(40, e1)) ** 7 * (error(30, e1) / 3) * (
            (1 - error(40, e1)) ** 7 * (error(20, e1) / 3)
        )
        self.assertNotAlmostEqual(
            decision.posterior, swapped / (swapped + 0.15 * 4.0 ** -16), places=6
        )

    def test_competing_candidates_in_round_3(self):
        # Round 3 with a pair at Hamming distance 2 (AACCGGTT / AACCGGAA).
        sets = {1: ROUND1, 2: ROUND2, 3: ["AACCGGTT", "AACCGGAA", "ATATATAT"]}
        t1 = ("CCCCCCCC", "CACACACA", "AACCGGTT")
        t2 = ("CCCCCCCC", "CACACACA", "AACCGGAA")
        _parity, quality = decoders({t1: 300, t2: 100}, threshold=5, sets=sets, e_chem=self.E_CHEM)
        raw3 = "AACCGGTA"  # one substitution from each
        quals = (HIGH * 8, HIGH * 8, HIGH * 6 + q(15) + q(35))
        e3 = self.E_CHEM[2]
        l1 = (1 - error(40, e3)) ** 6 * (1 - error(15, e3)) * (error(35, e3) / 3)
        l2 = (1 - error(40, e3)) ** 6 * (error(15, e3) / 3) * (1 - error(35, e3))
        w1, w2 = 0.85 * 0.75 * l1, 0.85 * 0.25 * l2
        junk = 0.15 * 4.0 ** -8
        decision = quality.decode(t1[0], t1[1], raw3, quals)
        best = max(w1, w2) / (w1 + w2 + junk)
        self.assertLess(best, 0.99)  # the high Round-3 e_chem keeps both readings plausible
        self.assertEqual(decision.status, "ambiguous")
        self.assertAlmostEqual(decision.posterior, max(w1, w2) / (w1 + w2 + junk), places=14)


def _hand_read(parity, raws, quals=None, truth=None, quality_decision=None):
    decision = parity.decode(*raws)
    quals = quals or (HIGH * 8,) * 3
    return ev._Read(UMI, None, tuple(raws), quals, decision, quality_decision or decision, truth)


class HandBuiltSectionTests(unittest.TestCase):
    """Sections 3 and 5 on hand-built reads with a known answer."""

    def test_permutation_unrelated_cells_accept_nothing(self):
        parity, quality = decoders({A: 100, C: 100}, threshold=5)
        target = _hand_read(parity, ("AAAAAAAG", A[1], A[2]))
        self.assertEqual(target.parity.status, "corrected")
        donor = _hand_read(parity, C)
        self.assertEqual(donor.parity.status, "exact")
        result = ev.permutation_false_acceptance(
            [target, donor], {"parity": parity, "quality": quality}, seed=1
        )
        self.assertEqual((result["candidates"], result["permuted"]), (1, 1))
        # Permuted read AAAAAAAG + C's Rounds 2/3: no supported neighbour triple.
        # Had the target kept its own exact rounds, A would be accepted.
        for name in ("parity", "quality"):
            self.assertEqual((result[name]["n"], result[name]["count"]), (1, 0))
        self.assertEqual(result["permuted_with_a_supported_neighbour_triple"], 0)

    def test_permutation_chance_real_triple_is_accepted_once(self):
        chance = ("AAAAAAAA", C[1], C[2])
        parity, quality = decoders({A: 100, C: 100, chance: 100}, threshold=5)
        target = _hand_read(parity, ("AAAAAAAG", A[1], A[2]))
        donor = _hand_read(parity, C)
        result = ev.permutation_false_acceptance(
            [target, donor], {"parity": parity, "quality": quality}, seed=1
        )
        for name in ("parity", "quality"):
            self.assertEqual((result[name]["n"], result[name]["count"]), (1, 1))
        self.assertEqual(result["permuted_with_a_supported_neighbour_triple"], 1)

    def test_permutation_donor_quality_strings_are_used(self):
        # The donor's exact rounds carry Q2 qualities; the target's low base is
        # in Round 1. The quality decoder only scores the non-exact round, so the
        # decision is the same as with high qualities; the permuted read is the
        # chance-real triple.
        chance = ("AAAAAAAA", C[1], C[2])
        parity, quality = decoders({A: 100, C: 100, chance: 100}, threshold=5)
        target = _hand_read(parity, ("AAAAAAAG", A[1], A[2]), quals=(HIGH * 7 + q(30), HIGH * 8, HIGH * 8))
        donor = _hand_read(parity, C, quals=(q(2) * 8,) * 3)
        result = ev.permutation_false_acceptance(
            [target, donor], {"parity": parity, "quality": quality}, seed=5
        )
        self.assertEqual(result["quality"]["count"], 1)

    def test_parity_comparison_labels(self):
        exact_a = bd.Decision("exact", A, (0, 0, 0), None)
        corrected_a = bd.Decision("corrected", A, (1, 0, 0), 0.999)
        corrected_c = bd.Decision("corrected", C, (1, 0, 0), 0.999)
        ambiguous = bd.Decision("ambiguous", None, (1, 0, 0), 0.6)
        below = bd.Decision("below_threshold", None, (1, 0, 0), 0.0)
        quals = (HIGH * 8,) * 3

        def read(p, qd):
            return ev._Read(UMI, None, A, quals, p, qd, None)

        reads = [
            read(exact_a, exact_a),          # both_same
            read(ambiguous, corrected_a),    # recovered: quality accepts, parity does not
            read(ambiguous, corrected_a),    # recovered
            read(below, corrected_c),        # recovered
            read(corrected_a, ambiguous),    # lost: parity accepts, quality does not
            read(corrected_a, corrected_c),  # both_different_triple
            read(ambiguous, below),          # neither
        ]
        result = ev.parity_comparison(reads)
        self.assertEqual(result["both_same"], 1)
        self.assertEqual(result["recovered"], 3)
        self.assertEqual(result["lost"], 1)
        self.assertEqual(result["both_different_triple"], 1)
        self.assertEqual(result["neither"], 1)
        self.assertEqual(result["reads"], 7)
        self.assertEqual(result["status_pairs"]["ambiguous->corrected"], 2)
        self.assertEqual(result["status_pairs"]["corrected->ambiguous"], 1)


def _real_cfg(fastq_dir=None):
    cfg = {
        "paths": {"barcode_set_dirs": [str(CUSTOM_DIR)]},
        "barcode_layout": {
            "schema": 1,
            "read_structure": "v3",
            "round1": {"sets": ["csm-B-R1-rank2"]},
            "round2": {"sets": ["csm-B-L-rank2"]},
            "round3": {"sets": ["csm-B-L-rank3"]},
            "samples": {"ctrl": "A1:H6"},
        },
        "libraries": [{"sublibrary_name": "S1", "gex_prefix": "GEX_S1"}],
    }
    if fastq_dir is not None:
        cfg["paths"]["fastq_dir"] = str(fastq_dir)
    return cfg


def _real_records(layout, n_molecules, n_undeclared, seed=21):
    """Synthetic reads on the tracked custom sets: sample wells plus some undeclared."""
    rng = random.Random(seed)
    sample = [
        seq for seq, row in layout.rounds[1].by_sequence.items()
        if layout.round1_well_state(row.wind) == "sample"
    ]
    undeclared = [
        seq for seq, row in layout.rounds[1].by_sequence.items()
        if layout.round1_well_state(row.wind) == "undeclared"
    ]
    round2 = list(layout.rounds[2].by_sequence)
    round3 = list(layout.rounds[3].by_sequence)
    cells = list({(rng.choice(sample), rng.choice(round2), rng.choice(round3)) for _ in range(40)})
    records = []
    for _ in range(n_molecules):
        cell = rng.choice(cells)
        umi = "".join(rng.choice("ACGT") for _ in range(10))
        cdna = "".join(rng.choice("ACGT") for _ in range(60))
        records.append(ev.EvalRecord(cdna, barcode_read(*cell, umi=umi), "I" * 58, cell))
        raws = list(cell)
        position = rng.randrange(3)
        site = rng.randrange(8)
        raws[position] = _substitute(rng, raws[position], 1, [site])
        quality = ["I"] * 58
        quality[V3.rounds[position + 1][0] + site] = q(10)
        records.append(ev.EvalRecord(cdna, barcode_read(*raws, umi=umi), "".join(quality), cell))
    for _ in range(n_undeclared):
        cell = (rng.choice(undeclared), rng.choice(round2), rng.choice(round3))
        umi = "".join(rng.choice("ACGT") for _ in range(10))
        cdna = "".join(rng.choice("ACGT") for _ in range(60))
        records.append(ev.EvalRecord(cdna, barcode_read(*cell, umi=umi), "I" * 58, cell))
    return cells, records


class RealLayoutTests(unittest.TestCase):
    """The harness and its command line on a `barcode_layout.load_layout` layout."""

    @classmethod
    def setUpClass(cls):
        cls.layout = bl.load_layout(_real_cfg(), None, "S1", quiet=True)
        cls.cells, cls.records = _real_records(cls.layout, 60, 6)
        cls.calibration = make_calibration({cell: 50 for cell in cls.cells}, 5)

    def test_evaluate_on_a_real_layout(self):
        profile = pc.decoder_profile(_real_cfg(), "gex")  # a DecoderProfile, mode parity
        report = ev.evaluate(self.records, self.layout, self.calibration, profile)
        json.dumps(report)
        section = report["unloaded_round1"]
        self.assertTrue(section["available"])
        # csm-B-R1-rank2: 192 barcodes in 96 wells (two per well); 48 sample wells.
        self.assertEqual(len(self.layout.rounds[1].by_sequence), 192)
        self.assertEqual(section["round1_wells"], 96)
        self.assertEqual(section["undeclared_round1_wells"], 48)
        for name in ("parity", "quality"):
            entry = section[name]["accepted"]
            self.assertEqual(entry["reads_in_undeclared_wells"], 6)
            self.assertAlmostEqual(
                entry["round1_error_lower_bound"], 6 / len(self.records) * 96 / 48
            )
            self.assertEqual(report["truth"][name]["wrong"], 0)
            self.assertEqual(report["truth"][name]["rejected"], 0)
        self.assertEqual(report["parity_comparison"]["both_same"], len(self.records))

    def _write_inputs(self, folder, records):
        folder = Path(folder)
        fastq_dir = folder / "fastq"
        fastq_dir.mkdir()
        with gzip.open(fastq_dir / "GEX_S1_L001_R1_001.fastq.gz", "wt") as r1, gzip.open(
            fastq_dir / "GEX_S1_L001_R2_001.fastq.gz", "wt"
        ) as r2:
            for index, record in enumerate(records):
                r1.write(f"@read{index} 1:N:0:A\n{record.cdna}\n+\n{'I' * len(record.cdna)}\n")
                r2.write(f"@read{index} 2:N:0:A\n{record.barcode}\n+\n{record.quality}\n")
        config = folder / "config.yaml"
        config.write_text(yaml.safe_dump(_real_cfg(fastq_dir)))
        calibration = folder / "barcode_calibration.tsv.gz"
        bd.write_calibration(self.calibration, str(calibration))
        return config, calibration

    def test_cli_success_and_enlargement(self):
        with tempfile.TemporaryDirectory() as folder:
            config, calibration = self._write_inputs(folder, self.records)
            out = Path(folder) / "report" / "eval.json"
            stdout, stderr = io.StringIO(), io.StringIO()
            with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
                status = ev.main([
                    "--config", str(config), "--library", "S1", "--arm", "gex",
                    "--out", str(out), "--calibration", str(calibration),
                    "--max-reads", "20", "--max-reads-limit", "100000",
                ])
            self.assertEqual(status, 0, stderr.getvalue())
            report = json.loads(out.read_text())
            self.assertTrue(report["unloaded_round1"]["available"])
            passes = report["inputs"]["enlargements"]
            self.assertGreater(len(passes), 1)
            self.assertEqual(passes[0]["max_reads"], 20)
            self.assertEqual(passes[0]["records_read"], 20)
            self.assertTrue(passes[-1]["fastq_exhausted"])
            self.assertEqual(passes[-1]["records_read"], len(self.records))
            self.assertEqual(report["reads_gated"], len(self.records))
            self.assertIsNone(report["recommendation"]["recommend_quality"])
            self.assertIn("recommend_quality: withheld (n below 1,000", stdout.getvalue())
            self.assertIn("rerunning with --max-reads", stderr.getvalue())

    def test_cli_limit_stops_enlargement(self):
        with tempfile.TemporaryDirectory() as folder:
            config, calibration = self._write_inputs(folder, self.records)
            out = Path(folder) / "eval.json"
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                status = ev.main([
                    "--config", str(config), "--library", "S1", "--arm", "gex",
                    "--out", str(out), "--calibration", str(calibration),
                    "--max-reads", "20", "--max-reads-limit", "50",
                ])
            self.assertEqual(status, 0)
            passes = json.loads(out.read_text())["inputs"]["enlargements"]
            self.assertEqual(passes[-1]["max_reads"], 50)
            self.assertFalse(passes[-1]["fastq_exhausted"])

    def test_cli_fails_when_the_layout_has_no_round1_well_states(self):
        stripped = make_layout()  # stand-in without round1_well_state
        self.assertFalse(ev.unloaded_round1([], stripped)["available"])
        with tempfile.TemporaryDirectory() as folder:
            config, calibration = self._write_inputs(folder, self.records[:4])
            out = Path(folder) / "eval.json"
            stderr = io.StringIO()
            original = bl.load_layout
            bl.load_layout = lambda *args, **kwargs: stripped
            try:
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(stderr):
                    status = ev.main([
                        "--config", str(config), "--library", "S1", "--arm", "gex",
                        "--out", str(out), "--calibration", str(calibration),
                    ])
            finally:
                bl.load_layout = original
            self.assertEqual(status, 2)
            self.assertIn("round1_well_state", stderr.getvalue())
            self.assertFalse(out.exists())


if __name__ == "__main__":
    unittest.main()
