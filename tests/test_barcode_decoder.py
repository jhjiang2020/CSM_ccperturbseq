"""Tests of scripts/barcode_decoder.py (DESIGN.md section 5.1).

Run from the repository root:
    python -m unittest discover -s tests -p test_barcode_decoder.py

The layout and the decoder profile are small stand-ins that carry only the
attributes pinned in DESIGN.md sections 4.5 and 5.1, so these tests do not
depend on scripts/barcode_layout.py; one integration test uses the real
modules when they can be imported.
"""

import contextlib
import csv
import gzip
import io
import itertools
import json
import random
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from scripts import barcode_decoder as bd
from scripts import fastq_inputs

ROOT = Path(__file__).resolve().parents[1]

LINKER_23 = "ATGAGGGGTCAG"
LINKER_12 = "TCCAACCACCTC"
V3 = SimpleNamespace(
    name="v3", length=58, umi=(0, 10), rounds={1: (50, 58), 2: (30, 38), 3: (10, 18)}
)
UMI = "ACGTACGTAC"

ROUND1 = ["AAAAAAAA", "AAAAAATT", "CCCCCCCC", "GGGGGGGG", "ACGTACGT"]
ROUND2 = ["TTTTTTTT", "CACACACA", "GTGTGTGT"]
ROUND3 = ["AACCGGTT", "TTGGCCAA", "ATATATAT"]
SETS = {1: ROUND1, 2: ROUND2, 3: ROUND3}


def levenshtein(a: str, b: str) -> int:
    """Plain dynamic-programming edit distance with unit costs."""
    previous = list(range(len(b) + 1))
    for i, char_a in enumerate(a, start=1):
        current = [i]
        for j, char_b in enumerate(b, start=1):
            current.append(
                min(
                    previous[j] + 1,
                    current[j - 1] + 1,
                    previous[j - 1] + (char_a != char_b),
                )
            )
        previous = current
    return previous[-1]


def hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b))


def make_layout(sets=None, structure=V3):
    sets = sets or SETS
    return SimpleNamespace(
        library="LIBX",
        whitelist_identity="test-identity",
        restrict_to_declared_wells=False,
        read_structure=structure,
        rounds={
            rnd: SimpleNamespace(by_sequence={sequence: None for sequence in sets[rnd]})
            for rnd in (1, 2, 3)
        },
    )


def make_profile(**overrides):
    values = dict(
        arm="gex",
        mode="parity",
        max_distance=2,
        calibration_first_record=0,
        calibration_n_records=100,
        calibration_fallback_head=False,
        min_cdna_length=45,
        min_barcode_read_length=58,
    )
    values.update(overrides)
    return SimpleNamespace(**values)


def barcode_read(bc1, bc2, bc3, umi=UMI):
    return umi + bc3 + LINKER_23 + bc2 + LINKER_12 + bc1


def write_fastq(path, sequences, qualities=None, names=None):
    with gzip.open(path, "wt", newline="") as handle:
        for index, sequence in enumerate(sequences):
            quality = qualities[index] if qualities else "I" * len(sequence)
            name = names[index] if names else f"read{index}"
            handle.write(f"@{name}\n{sequence}\n+\n{quality}\n")
    return str(path)


def make_calibration(counts, threshold, n_sampled=None):
    total = sum(counts.values())
    return bd.Calibration(
        counts=dict(counts),
        threshold=threshold,
        n_sampled=n_sampled or max(total, 1),
        n_perfect=total,
        window_used="primary",
        first_record=0,
        round_exact=(total, total, total),
        round_q30=(1.0, 1.0, 1.0),
    )


def random_whitelist(rng, size, length=8):
    chosen = []
    while len(chosen) < size:
        candidate = "".join(rng.choice("ACGT") for _ in range(length))
        if candidate not in chosen:
            chosen.append(candidate)
    return chosen


def brute_force(whitelist, query, max_distance):
    """Expected (neighbours, candidates) of a valid query, from first principles."""
    distances = [(reference, levenshtein(query, reference)) for reference in whitelist]
    near = [(reference, d) for reference, d in distances if d <= max_distance]
    near.sort(key=lambda item: (item[1], whitelist.index(item[0])))
    neighbours = tuple(
        (reference, d, hamming(query, reference) == d) for reference, d in near
    )
    if not near:
        return neighbours, None
    minimum = near[0][1]
    return neighbours, (minimum, tuple(r for r, d in near if d == minimum))


def mutate(rng, sequence):
    """Random same-length edit of `sequence`: substitutions and delete+insert."""
    result = sequence
    for _ in range(rng.choice((1, 1, 2, 2, 3))):
        if rng.random() < 0.6:
            position = rng.randrange(len(result))
            base = rng.choice([b for b in "ACGT" if b != result[position]])
            result = result[:position] + base + result[position + 1:]
        else:
            position = rng.randrange(len(result))
            shorter = result[:position] + result[position + 1:]
            position = rng.randrange(len(result))
            result = shorter[:position] + rng.choice("ACGT") + shorter[position:]
    return result


class RoundIndexBruteForceTest(unittest.TestCase):
    def test_exhaustive_on_short_barcodes(self):
        """Every possible query of length 5: keys, candidates and neighbours."""
        rng = random.Random(11)
        queries = ["".join(bases) for bases in itertools.product("ACGT", repeat=5)]
        for max_distance in (0, 1, 2):
            whitelist = random_whitelist(rng, 9, length=5)
            index = bd.RoundIndex.build(whitelist, max_distance)
            expected_keys = set()
            for query in queries:
                neighbours, candidates = brute_force(whitelist, query, max_distance)
                self.assertEqual(index.neighbours(query), neighbours, (query, max_distance))
                self.assertEqual(index.candidates(query), candidates, (query, max_distance))
                if candidates is not None:
                    expected_keys.add(query)
            self.assertEqual(set(index.queries()), expected_keys)

    def test_random_8mer_whitelists_against_levenshtein(self):
        seen_minimum = set()
        seen_indel_only = False
        seen_multiple = False
        for seed, max_distance in itertools.product((1, 2), (0, 1, 2)):
            rng = random.Random(100 * seed + max_distance)
            whitelist = random_whitelist(rng, 20)
            # Planted close pairs so that several candidates share a distance.
            whitelist.append(whitelist[0][:-1] + ("A" if whitelist[0][-1] != "A" else "C"))
            whitelist.append(whitelist[1][1:] + whitelist[1][0])
            whitelist = list(dict.fromkeys(whitelist))
            index = bd.RoundIndex.build(whitelist, max_distance)
            queries = set(whitelist)
            for reference in whitelist:
                queries.update(mutate(rng, reference) for _ in range(40))
            queries.update("".join(rng.choice("ACGT") for _ in range(8)) for _ in range(300))
            for query in sorted(queries):
                neighbours, candidates = brute_force(whitelist, query, max_distance)
                self.assertEqual(index.neighbours(query), neighbours, (query, max_distance))
                self.assertEqual(index.candidates(query), candidates, (query, max_distance))
                if candidates is None:
                    seen_minimum.add(None)
                else:
                    seen_minimum.add(candidates[0])
                    seen_multiple |= len(candidates[1]) > 1
                seen_indel_only |= any(d == 2 and not same for _r, d, same in neighbours)
        self.assertEqual(seen_minimum, {0, 1, 2, None})
        self.assertTrue(seen_indel_only, "no delete+insert neighbour was exercised")
        self.assertTrue(seen_multiple, "no multi-candidate query was exercised")

    def test_candidates_are_minimum_distance_subset_of_neighbours(self):
        rng = random.Random(5)
        whitelist = random_whitelist(rng, 48)
        for max_distance in (0, 1, 2):
            index = bd.RoundIndex.build(whitelist, max_distance)
            order = {sequence: position for position, sequence in enumerate(whitelist)}
            self.assertGreaterEqual(len(index.queries()), len(whitelist))
            for query in index.queries():
                neighbours = index.neighbours(query)
                self.assertTrue(neighbours)
                keys = [(d, order[reference]) for reference, d, _same in neighbours]
                self.assertEqual(keys, sorted(keys))
                minimum = neighbours[0][1]
                self.assertLessEqual(max(d for _r, d, _s in neighbours), max_distance)
                self.assertEqual(
                    index.candidates(query),
                    (minimum, tuple(r for r, d, _s in neighbours if d == minimum)),
                )

    def test_queries_that_never_match(self):
        index = bd.RoundIndex.build(["ACGTACGT", "TTTTCCCC"], 2)
        for query in (
            "ACGTACGN",    # N: one substitution away, still no match
            "acgtacgt",    # lower case is not folded
            "ACGTACGt",
            "ACGTACG",     # one base short
            "ACGTACGTA",   # one base long
            "",
            "ACGTAC.T",
            "ACGTACGU",
        ):
            self.assertIsNone(index.candidates(query), query)
            self.assertEqual(index.neighbours(query), (), query)
        self.assertEqual(index.candidates("ACGTACGT"), (0, ("ACGTACGT",)))
        self.assertEqual(index.neighbours("ACGTACGT"), (("ACGTACGT", 0, True),))

    def test_distance_two_classes(self):
        index = bd.RoundIndex.build(["ACGTACGT"], 2)
        # Deleting the first base and appending one is two edits but eight mismatches.
        self.assertEqual(levenshtein("CGTACGTA", "ACGTACGT"), 2)
        self.assertEqual(index.neighbours("CGTACGTA"), (("ACGTACGT", 2, False),))
        self.assertEqual(index.neighbours("TTGTACGT"), (("ACGTACGT", 2, True),))
        # A delete+insert script that is really one substitution is filed at distance 1.
        self.assertEqual(index.neighbours("ACGTACGA"), (("ACGTACGT", 1, True),))
        self.assertIsNone(bd.RoundIndex.build(["ACGTACGT"], 1).candidates("CGTACGTA"))
        self.assertIsNone(bd.RoundIndex.build(["ACGTACGT"], 0).candidates("ACGTACGA"))

    def test_candidate_order_follows_the_whitelist(self):
        forward = bd.RoundIndex.build(["AAAAAATT", "AAAAAAAA"], 1)
        self.assertEqual(forward.candidates("AAAAAAAT"), (1, ("AAAAAATT", "AAAAAAAA")))
        backward = bd.RoundIndex.build(["AAAAAAAA", "AAAAAATT"], 1)
        self.assertEqual(backward.candidates("AAAAAAAT"), (1, ("AAAAAAAA", "AAAAAATT")))

    def test_build_rejects_bad_input(self):
        for sequences, max_distance in (
            ([], 2),
            (["ACGT", "ACGT"], 2),
            (["ACGT", "ACGTA"], 2),
            (["ACGT", "ACGN"], 2),
            (["acgt"], 2),
            ([""], 2),
            (["ACGT"], 3),
            (["ACGT"], -1),
            (["ACGT"], True),
            (["ACGT"], "2"),
        ):
            with self.assertRaises(bd.BarcodeDecoderError, msg=(sequences, max_distance)):
                bd.RoundIndex.build(sequences, max_distance)

    def test_layer_table_comparison(self):
        rng = random.Random(3)
        full = random_whitelist(rng, 10, length=5)
        kept = full[:7]
        layers = {str(d): {} for d in range(4)}
        for query in ("".join(bases) for bases in itertools.product("ACGT", repeat=5)):
            for reference in full:
                distance = levenshtein(query, reference)
                if distance <= 3:
                    layers[str(distance)].setdefault(query, []).append(reference)
        index = bd.RoundIndex.build(kept, 2)
        self.assertEqual(bd.layer_table_mismatches(index, layers, kept), [])
        # An index built from the unfiltered list must not pass as the filtered table.
        self.assertTrue(bd.layer_table_mismatches(bd.RoundIndex.build(full, 2), layers, kept))
        broken = json.loads(json.dumps(layers))
        victim = next(
            query
            for query, targets in broken["1"].items()
            if set(targets) & set(kept) and query not in broken["0"]
        )
        del broken["1"][victim]
        self.assertTrue(bd.layer_table_mismatches(index, broken, kept))
        self.assertEqual(
            bd.layer_table_mismatches(index, {"0": layers["0"]}, kept),
            ["the table has no layer 1"],
        )


def _shipped_barcode_directory():
    for candidate in sorted(ROOT.glob("ParseBiosciences-Pipeline*/splitpipe/barcodes")):
        if any(candidate.glob("bc_dict_*.json")):
            return candidate
    return None


class ShippedNeighbourhoodTableTest(unittest.TestCase):
    """Native index versus the vendored `bc_dict_<name>.json` tables (read as data)."""

    PILOT_SETS = ("n141_R1_v3_8", "v1", "R3_v3")  # kit WT, chemistry v3
    KEPT_TYPES = ("T", "R", "L")

    def test_native_index_reproduces_filtered_tables(self):
        directory = _shipped_barcode_directory()
        if directory is None:
            self.skipTest(
                "no ParseBiosciences-Pipeline*/splitpipe/barcodes directory with "
                "bc_dict_*.json next to the repository; nothing to compare against"
            )
        names = sorted(
            path.name[len("bc_dict_"):-len(".json")] for path in directory.glob("bc_dict_*.json")
        )
        names = [name for name in names if (directory / f"bc_data_{name}.csv").is_file()]
        missing = [name for name in self.PILOT_SETS if name not in names]
        self.assertFalse(missing, f"pilot barcode sets not found in {directory.name}: {missing}")
        for name in names:
            with self.subTest(barcode_set=name):
                with open(directory / f"bc_data_{name}.csv", newline="") as handle:
                    rows = [
                        {key: (value or "").strip() for key, value in row.items()}
                        for row in csv.DictReader(handle)
                    ]
                kept = [row["sequence"] for row in rows if row["stype"] in self.KEPT_TYPES]
                self.assertTrue(kept, name)
                with open(directory / f"bc_dict_{name}.json") as handle:
                    table = json.load(handle)
                kept_set = set(kept)
                layers = []
                for distance in (0, 1, 2):
                    layer = {}
                    for query, targets in table[str(distance)].items():
                        remaining = set(targets) & kept_set
                        if remaining:
                            layer[query] = remaining
                    layers.append(layer)
                index = bd.RoundIndex.build(kept, 2)

                self.assertEqual(
                    set(index.queries()), set().union(*layers), "key sets differ"
                )
                differences = 0
                for query in index.queries():
                    lowest = next(d for d in (0, 1, 2) if query in layers[d])
                    distance, nearest = index.candidates(query)
                    expected_all = {
                        (target, d) for d in (0, 1, 2) for target in layers[d].get(query, ())
                    }
                    found_all = {(target, d) for target, d, _same in index.neighbours(query)}
                    if (
                        distance != lowest
                        or set(nearest) != layers[lowest][query]
                        or found_all != expected_all
                    ):
                        differences += 1
                self.assertEqual(differences, 0, f"{differences} keys differ")
                self.assertEqual(bd.layer_table_mismatches(index, table, kept), [])


class WindowTest(unittest.TestCase):
    def test_extract_windows_on_text_and_bytes(self):
        read = barcode_read("AAAAAAAA", "CACACACA", "TTGGCCAA")
        self.assertEqual(len(read), 58)
        self.assertEqual(
            bd.extract_windows(read, V3), (UMI, "AAAAAAAA", "CACACACA", "TTGGCCAA")
        )
        self.assertEqual(
            bd.extract_windows(read.encode(), V3),
            (UMI.encode(), b"AAAAAAAA", b"CACACACA", b"TTGGCCAA"),
        )
        # Bases past the structure are ignored; a short read gives short windows.
        self.assertEqual(bd.extract_windows(read + "GGGG", V3)[1], "AAAAAAAA")
        self.assertEqual(bd.extract_windows(read[:52], V3), (UMI, "AA", "CACACACA", "TTGGCCAA"))
        self.assertEqual(bd.extract_windows(read[:5], V3), ("ACGTA", "", "", ""))


BACKGROUND = (ROUND1[2], ROUND2[1], ROUND3[0])
MARK_A = (ROUND1[0], ROUND2[0], ROUND3[0])
MARK_B = (ROUND1[3], ROUND2[2], ROUND3[1])
MARK_C = (ROUND1[4], ROUND2[0], ROUND3[2])
MARK_D = (ROUND1[1], ROUND2[2], ROUND3[2])


class CalibrationSampleTest(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)
        self.layout = make_layout()

    def fastq(self, total, markers, name="r2.fastq.gz"):
        reads = [barcode_read(*markers.get(index, BACKGROUND)) for index in range(total)]
        return write_fastq(self.tmp / name, reads)

    def test_primary_window_is_inclusive_at_first_record_and_exclusive_at_the_end(self):
        """Scaled-down form of the GEX window 2,999,999 .. 3,999,998 (0-based)."""
        first, wanted = 299, 100
        path = self.fastq(
            500,
            {
                first - 1: MARK_C,           # last record before the window
                first: MARK_A,               # first included (2,999,999 at full scale)
                first + wanted - 1: MARK_D,  # last included
                first + wanted: MARK_B,      # first excluded (3,999,999 at full scale)
            },
        )
        profile = make_profile(
            calibration_first_record=first,
            calibration_n_records=wanted,
            calibration_fallback_head=True,
        )
        sample = bd.read_calibration_sample([path], self.layout, profile)
        self.assertEqual(sample.window_used, "primary")
        self.assertEqual(sample.first_record, first)
        self.assertEqual(sample.n_sampled, wanted)
        self.assertEqual(
            dict(sample.triples), {MARK_A: 1, MARK_D: 1, BACKGROUND: wanted - 2}
        )
        self.assertEqual(sample.round_exact, (wanted, wanted, wanted))
        self.assertEqual(sample.round_q30, (1.0, 1.0, 1.0))
        self.assertEqual(sample.source, path)

    def test_gex_window_at_full_scale(self):
        """Records 2,999,999 .. 3,999,998 (0-based) of pair 0, on a compressible file."""
        first, wanted = 2_999_999, 1_000_000
        markers = {
            first - 1: MARK_C,
            first: MARK_A,
            first + wanted - 1: MARK_D,
            first + wanted: MARK_B,
        }
        self.assertEqual(sorted(markers), [2_999_998, 2_999_999, 3_999_998, 3_999_999])
        quality = "I" * 58
        background = f"@r\n{barcode_read(*BACKGROUND)}\n+\n{quality}\n".encode()
        path = str(self.tmp / "full_scale_R2.fastq.gz")
        with gzip.open(path, "wb", compresslevel=1) as handle:
            for index in range(first + wanted + 2):
                if index in markers:
                    handle.write(f"@r\n{barcode_read(*markers[index])}\n+\n{quality}\n".encode())
                else:
                    handle.write(background)
        profile = make_profile(
            calibration_first_record=first,
            calibration_n_records=wanted,
            calibration_fallback_head=True,
        )
        sample = bd.read_calibration_sample([path], self.layout, profile)
        self.assertEqual((sample.window_used, sample.first_record, sample.n_sampled), ("primary", first, wanted))
        self.assertEqual(dict(sample.triples), {MARK_A: 1, MARK_D: 1, BACKGROUND: wanted - 2})

    def test_file_ending_exactly_at_the_window_end_is_primary(self):
        first, wanted = 30, 20
        path = self.fastq(first + wanted, {first: MARK_A})
        profile = make_profile(
            calibration_first_record=first,
            calibration_n_records=wanted,
            calibration_fallback_head=True,
        )
        sample = bd.read_calibration_sample([path], self.layout, profile)
        self.assertEqual((sample.window_used, sample.first_record, sample.n_sampled), ("primary", first, wanted))

    def test_fallback_head_discards_the_partial_window(self):
        first, wanted = 299, 100
        path = self.fastq(
            first + wanted - 1,  # one record short of a full window
            {
                0: MARK_A,
                wanted - 1: MARK_D,  # last record of the head
                wanted: MARK_B,      # first record after the head
                first: MARK_C,       # inside the discarded partial window
            },
        )
        profile = make_profile(
            calibration_first_record=first,
            calibration_n_records=wanted,
            calibration_fallback_head=True,
        )
        sample = bd.read_calibration_sample([path], self.layout, profile)
        self.assertEqual(sample.window_used, "fallback_head")
        self.assertEqual(sample.first_record, 0)
        self.assertEqual(sample.n_sampled, wanted)
        self.assertEqual(
            dict(sample.triples), {MARK_A: 1, MARK_D: 1, BACKGROUND: wanted - 2}
        )

    def test_short_input_uses_every_record(self):
        first, wanted = 299, 100
        path = self.fastq(wanted - 1, {0: MARK_A, wanted - 2: MARK_D})
        profile = make_profile(
            calibration_first_record=first,
            calibration_n_records=wanted,
            calibration_fallback_head=True,
        )
        sample = bd.read_calibration_sample([path], self.layout, profile)
        self.assertEqual(sample.window_used, "short")
        self.assertEqual(sample.first_record, 0)
        self.assertEqual(sample.n_sampled, wanted - 1)
        self.assertEqual(
            dict(sample.triples), {MARK_A: 1, MARK_D: 1, BACKGROUND: wanted - 3}
        )
        calibration = bd.calibrate(sample, self.layout, profile)
        self.assertTrue(calibration.short_input)
        self.assertEqual(calibration.window_used, "short")

    def test_head_profile_reads_the_first_records(self):
        """gRNA form: the first N records of pair 0, no fallback."""
        wanted = 100
        profile = make_profile(arm="grna", calibration_first_record=0, calibration_n_records=wanted)
        path = self.fastq(150, {0: MARK_A, wanted - 1: MARK_D, wanted: MARK_B})
        sample = bd.read_calibration_sample([path], self.layout, profile)
        self.assertEqual((sample.window_used, sample.first_record, sample.n_sampled), ("primary", 0, wanted))
        self.assertEqual(dict(sample.triples), {MARK_A: 1, MARK_D: 1, BACKGROUND: wanted - 2})

        short = self.fastq(60, {0: MARK_A}, name="short.fastq.gz")
        sample = bd.read_calibration_sample([short], self.layout, profile)
        self.assertEqual((sample.window_used, sample.first_record, sample.n_sampled), ("short", 0, 60))

    def test_short_window_without_fallback_is_used_as_it_is(self):
        profile = make_profile(calibration_first_record=50, calibration_n_records=100)
        path = self.fastq(120, {49: MARK_C, 50: MARK_A})
        sample = bd.read_calibration_sample([path], self.layout, profile)
        self.assertEqual((sample.window_used, sample.first_record, sample.n_sampled), ("short", 50, 70))
        self.assertEqual(dict(sample.triples), {MARK_A: 1, BACKGROUND: 69})

    def test_only_pair_zero_is_read(self):
        path = self.fastq(10, {})
        opened = []
        original = bd.open_fastq_records

        def recording(target, **keywords):
            opened.append(target)
            return original(target, **keywords)

        bd.open_fastq_records = recording
        self.addCleanup(setattr, bd, "open_fastq_records", original)
        profile = make_profile(
            calibration_first_record=299, calibration_n_records=100, calibration_fallback_head=True
        )
        # The second and third files do not exist: opening them would fail.
        sample = bd.read_calibration_sample(
            [path, str(self.tmp / "missing_lane2.fastq.gz"), str(self.tmp / "missing_lane3.fastq.gz")],
            self.layout,
            profile,
        )
        self.assertEqual(opened, [path])
        self.assertEqual((sample.window_used, sample.n_sampled), ("short", 10))
        with self.assertRaises(bd.BarcodeDecoderError):
            bd.read_calibration_sample([], self.layout, profile)

    def test_every_sampled_record_counts_whatever_its_content(self):
        exact = barcode_read(*MARK_A)
        reads = [
            exact,
            barcode_read(*MARK_A, umi="NNNNNNNNNN"),          # N in the UMI still contributes
            exact[:40],                                        # truncated: BC1 window missing
            exact.lower(),                                     # no case folding
            barcode_read("AAAAAAAT", MARK_A[1], MARK_A[2]),    # Round 1 one base off
            "",                                                # empty sequence line
            barcode_read(MARK_A[0], "NACACACA", MARK_A[2]),    # N inside a window
        ]
        low = "#" * 58
        qualities = ["I" * len(read) for read in reads]
        # Round-1 window (50..58) half below Q30 in the first record.
        qualities[0] = "I" * 50 + "####" + "IIII"
        # '?' is Q30 (counts), '>' is Q29 (does not): Round-3 window 10..18.
        qualities[1] = "I" * 10 + "????>>>>" + "I" * 40
        qualities[4] = low
        path = write_fastq(self.tmp / "mixed.fastq.gz", reads, qualities)
        sample = bd.read_calibration_sample(
            [path], self.layout, make_profile(calibration_n_records=len(reads))
        )
        self.assertEqual(sample.n_sampled, len(reads))
        self.assertEqual(dict(sample.triples), {MARK_A: 2})
        self.assertEqual(sample.round_exact, (3, 4, 5))
        # Mean over all seven records of the per-record fraction; a record without
        # the window (the truncated and the empty one) contributes zero.
        self.assertAlmostEqual(sample.round_q30[0], (0.5 + 1 + 0 + 1 + 0 + 0 + 1) / 7)
        self.assertAlmostEqual(sample.round_q30[1], (1 + 1 + 1 + 1 + 0 + 0 + 1) / 7)
        self.assertAlmostEqual(sample.round_q30[2], (1 + 0.5 + 1 + 1 + 0 + 0 + 1) / 7)

    def test_profile_values_are_checked(self):
        path = self.fastq(5, {})
        for overrides in (
            {"calibration_first_record": -1},
            {"calibration_n_records": 0},
            {"calibration_n_records": 2.5},
            {"calibration_first_record": True},
        ):
            with self.assertRaises(bd.BarcodeDecoderError, msg=overrides):
                bd.read_calibration_sample([path], self.layout, make_profile(**overrides))


def sample_of(counts, n_sampled=None):
    total = sum(counts.values())
    return bd.CalibrationSample(
        triples=dict(counts),
        window_used="primary",
        first_record=0,
        n_sampled=total if n_sampled is None else n_sampled,
        round_exact=(total, total, total),
        round_q30=(1.0, 1.0, 1.0),
        source="synthetic.fastq.gz",
    )


def triples_with_counts(counts):
    pool = list(itertools.product(ROUND1, ROUND2, ROUND3))
    return {pool[index]: count for index, count in enumerate(counts)}


class ThresholdTest(unittest.TestCase):
    def test_closest_rank_may_lie_below_the_target(self):
        # Cumulative shares 0.90, 0.95, 1.00: closest to 0.92 is the first rank
        # (0.02 away); the first rank reaching 0.92 would be the second.
        self.assertEqual(bd.calibration_threshold([90, 5, 5]), 90)
        # 0.60, 0.90, 0.96, 1.00: closest is 0.90 (count 30); first reaching is 0.96 (count 6).
        self.assertEqual(bd.calibration_threshold([60, 30, 6, 4]), 30)

    def test_closest_rank_above_the_target(self):
        # 0.85, 0.95, 1.00: closest is 0.95.
        self.assertEqual(bd.calibration_threshold([85, 10, 5]), 10)
        # 0.50, 0.80, 0.92, 1.00: exact hit.
        self.assertEqual(bd.calibration_threshold([50, 30, 12, 8]), 12)

    def test_order_of_the_input_does_not_matter(self):
        self.assertEqual(bd.calibration_threshold([5, 90, 5]), 90)
        self.assertEqual(bd.calibration_threshold(iter([4, 6, 30, 60])), 30)

    def test_tie_takes_the_smallest_rank(self):
        # 0.91 and 0.93 are equally far from 0.92 in double arithmetic.
        self.assertEqual(abs(91 / 100 - 0.92), abs(93 / 100 - 0.92))
        self.assertEqual(bd.calibration_threshold([91, 2, 7]), 91)
        self.assertEqual(abs(114 / 125 - 0.92), abs(116 / 125 - 0.92))
        self.assertEqual(bd.calibration_threshold([114, 2, 9]), 114)

    def test_floor_of_five(self):
        self.assertEqual(bd.calibration_threshold([1] * 100), 5)
        self.assertEqual(bd.calibration_threshold([4, 3, 2]), 5)
        self.assertEqual(bd.calibration_threshold([6]), 6)

    def test_matches_the_formula_on_random_counts(self):
        rng = random.Random(8)
        for _ in range(200):
            counts = sorted((rng.randint(1, 60) for _ in range(rng.randint(1, 40))), reverse=True)
            total = sum(counts)
            differences = [
                abs(sum(counts[: k + 1]) / total - 0.92) for k in range(len(counts))
            ]
            expected = max(5, counts[differences.index(min(differences))])
            self.assertEqual(bd.calibration_threshold(counts), expected, counts)

    def test_rejects_empty_or_non_positive_counts(self):
        for counts in ([], [0], [3, 0]):
            with self.assertRaises(bd.CalibrationError):
                bd.calibration_threshold(counts)

    def test_calibrate_builds_ordered_counts_and_threshold(self):
        counts = triples_with_counts([5, 90, 5])
        calibration = bd.calibrate(sample_of(counts, n_sampled=400), make_layout(), make_profile())
        self.assertEqual(calibration.threshold, 90)
        self.assertEqual(list(calibration.counts.values()), [90, 5, 5])
        ties = [triple for triple, count in calibration.counts.items() if count == 5]
        self.assertEqual(ties, sorted(ties))
        self.assertEqual(calibration.n_perfect, 100)
        self.assertEqual(calibration.n_sampled, 400)
        self.assertFalse(calibration.short_input)
        self.assertEqual(
            calibration.summary(),
            {
                "n_sampled": 400,
                "n_perfect": 100,
                "threshold": 90,
                "window_used": "primary",
                "first_record": 0,
                "short_input": False,
            },
        )
        self.assertEqual(calibration.perfect_fractions(), (0.25, 0.25, 0.25))

    def test_fewer_than_one_percent_perfect_triples_is_an_error(self):
        layout, profile = make_layout(), make_profile()
        nine = triples_with_counts([5, 4])
        with self.assertRaises(bd.CalibrationError) as caught:
            bd.calibrate(sample_of(nine, n_sampled=1000), layout, profile)
        message = str(caught.exception)
        for expected in ("LIBX", "v3", "9 of 1000", "1 %", "barcode_layout"):
            self.assertIn(expected, message)
        ten = triples_with_counts([5, 5])
        self.assertEqual(bd.calibrate(sample_of(ten, n_sampled=1000), layout, profile).threshold, 5)
        with self.assertRaises(bd.CalibrationError):
            bd.calibrate(sample_of({}, n_sampled=1000), layout, profile)

    def test_empty_sample_is_an_error(self):
        with self.assertRaises(bd.CalibrationError) as caught:
            bd.calibrate(sample_of({}, n_sampled=0), make_layout(), make_profile())
        self.assertIn("no record", str(caught.exception))


class CalibrationFileTest(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)
        sample = bd.CalibrationSample(
            triples=triples_with_counts([7, 40, 3, 40]),
            window_used="fallback_head",
            first_record=0,
            n_sampled=200,
            round_exact=(150, 160, 170),
            round_q30=(0.9123456789012345, 1 / 3, 1.0),
            source="x",
        )
        self.calibration = bd.calibrate(sample, make_layout(), make_profile())

    def test_round_trip(self):
        path = self.tmp / "barcode_calibration.tsv.gz"
        self.assertEqual(bd.write_calibration(self.calibration, path), str(path))
        loaded = bd.read_calibration(path)
        self.assertEqual(loaded, self.calibration)
        self.assertEqual(list(loaded.counts.items()), list(self.calibration.counts.items()))
        self.assertEqual(loaded.window_used, "fallback_head")
        self.assertEqual([p.name for p in self.tmp.iterdir()], [path.name])

    def test_bytes_are_reproducible_and_table_is_plain(self):
        first = self.tmp / "a.tsv.gz"
        second = self.tmp / "b.tsv.gz"
        bd.write_calibration(self.calibration, first)
        bd.write_calibration(self.calibration, second)
        self.assertEqual(first.read_bytes(), second.read_bytes())
        lines = gzip.decompress(first.read_bytes()).decode("ascii").split("\n")
        table = [line for line in lines if line and not line.startswith("#")]
        self.assertEqual(table[0], "bc1\tbc2\tbc3\tcount")
        self.assertEqual(len(table), 1 + len(self.calibration.counts))
        self.assertEqual([int(row.split("\t")[3]) for row in table[1:]], [40, 40, 7, 3])
        self.assertIn("# threshold=40", lines)
        self.assertIn("# window_used=fallback_head", lines)
        self.assertIn("# short_input=false", lines)

    def test_readable_with_pandas(self):
        try:
            import pandas
        except ImportError:
            self.skipTest("pandas is not installed")
        path = self.tmp / "c.tsv.gz"
        bd.write_calibration(self.calibration, path)
        frame = pandas.read_csv(path, sep="\t", comment="#")
        self.assertEqual(list(frame.columns), ["bc1", "bc2", "bc3", "count"])
        self.assertEqual(int(frame["count"].sum()), self.calibration.n_perfect)

    def test_damaged_files_are_rejected(self):
        path = self.tmp / "d.tsv.gz"
        bd.write_calibration(self.calibration, path)
        text = gzip.decompress(path.read_bytes()).decode("ascii")
        for damaged in (
            text.replace("# csm-barcode-calibration v1\n", ""),
            text.replace("# threshold=40\n", ""),
            text.replace("# n_perfect=90\n", "# n_perfect=91\n"),
            text.replace("bc1\tbc2\tbc3\tcount\n", "bc1\tbc2\tcount\n"),
            text.replace("# window_used=fallback_head", "# window_used=tail"),
        ):
            self.assertNotEqual(damaged, text)
            bad = self.tmp / "bad.tsv.gz"
            bad.write_bytes(gzip.compress(damaged.encode("ascii")))
            with self.assertRaises(bd.CalibrationError):
                bd.read_calibration(bad)

    def test_unreadable_files_name_the_file_and_the_remedy(self):
        path = self.tmp / "e.tsv.gz"
        bd.write_calibration(self.calibration, path)
        packed = path.read_bytes()
        text = gzip.decompress(packed).decode("ascii")
        column_line = "bc1\tbc2\tbc3\tcount\n"
        bad = self.tmp / "bad.tsv.gz"
        for label, payload in (
            ("count is not a number", gzip.compress(text.replace("\t40\n", "\tmany\n", 1).encode("ascii"))),
            ("count is negative", gzip.compress(text.replace("\t40\n", "\t-40\n", 1).encode("ascii"))),
            ("column line twice", gzip.compress(text.replace(column_line, column_line * 2).encode("ascii"))),
            ("not gzip", text.encode("ascii")),
            ("truncated gzip", packed[: len(packed) // 2]),
            ("not ASCII", gzip.compress(text.replace("# threshold", "# thr\u00e9shold").encode("utf-8"))),
        ):
            with self.subTest(label):
                bad.write_bytes(payload)
                with self.assertRaises(bd.CalibrationError) as caught:
                    bd.read_calibration(bad)
                self.assertIn(str(bad), str(caught.exception))
                self.assertIn("re-run the preprocess stage", str(caught.exception))


TRIPLE_A = ("AAAAAAAA", "TTTTTTTT", "AACCGGTT")
TRIPLE_B = ("AAAAAATT", "TTTTTTTT", "AACCGGTT")
TRIPLE_S = ("ACGTACGT", "TTTTTTTT", "AACCGGTT")


class JointRuleTest(unittest.TestCase):
    def decoder(self, counts, threshold=5, max_distance=2):
        return bd.make_decoder(
            make_layout(), make_calibration(counts, threshold), make_profile(max_distance=max_distance)
        )

    def test_exact_needs_no_calibration_support(self):
        decision = self.decoder({}).decode(*TRIPLE_A)
        self.assertEqual(decision, bd.Decision("exact", TRIPLE_A, (0, 0, 0), None))

    def test_corrected_when_exactly_one_triple_is_above_threshold(self):
        decoder = self.decoder({TRIPLE_A: 6, TRIPLE_B: 5})
        # AAAAAAAT is one substitution from AAAAAAAA and from AAAAAATT.
        decision = decoder.decode("AAAAAAAT", "TTTTTTTT", "AACCGGTT")
        self.assertEqual(decision, bd.Decision("corrected", TRIPLE_A, (1, 0, 0), None))
        decision = self.decoder({TRIPLE_A: 5, TRIPLE_B: 6}).decode("AAAAAAAT", "TTTTTTTT", "AACCGGTT")
        self.assertEqual(decision.sequences, TRIPLE_B)

    def test_ambiguous_when_several_triples_are_above_threshold(self):
        decision = self.decoder({TRIPLE_A: 6, TRIPLE_B: 6}).decode("AAAAAAAT", "TTTTTTTT", "AACCGGTT")
        self.assertEqual(decision, bd.Decision("ambiguous", None, (1, 0, 0), None))

    def test_below_threshold_is_strict(self):
        decoder = self.decoder({TRIPLE_A: 5, TRIPLE_B: 5})
        decision = decoder.decode("AAAAAAAT", "TTTTTTTT", "AACCGGTT")
        self.assertEqual(decision, bd.Decision("below_threshold", None, (1, 0, 0), None))
        # A single nearest barcode is not enough either.
        decision = self.decoder({}).decode("CCCCCCCA", "TTTTTTTT", "AACCGGTT")
        self.assertEqual(decision, bd.Decision("below_threshold", None, (1, 0, 0), None))

    def test_no_match_reports_the_rounds_that_were_found(self):
        decoder = self.decoder({TRIPLE_A: 100})
        decision = decoder.decode("TGTGTGTG", "TTTTTTTA", "AACCGGTT")
        self.assertEqual(decision, bd.Decision("no_match", None, (None, 1, 0), None))
        for raw1 in ("AAAAAAAN", "aaaaaaaa", "AAAAAAA", "AAAAAAAAA", ""):
            self.assertEqual(decoder.decode(raw1, "TTTTTTTT", "AACCGGTT").status, "no_match", raw1)

    def test_corrections_in_several_rounds(self):
        decoder = self.decoder({TRIPLE_A: 6})
        decision = decoder.decode("AAAAAAAT", "TTTTTTTA", "AACCGGTA")
        self.assertEqual(decision, bd.Decision("corrected", TRIPLE_A, (1, 1, 1), None))

    def test_maximum_distance_bounds_the_candidates(self):
        shifted = "CGTACGTA"  # ACGTACGT minus its first base plus a trailing A
        decision = self.decoder({TRIPLE_S: 6}, max_distance=2).decode(shifted, "TTTTTTTT", "AACCGGTT")
        self.assertEqual(decision, bd.Decision("corrected", TRIPLE_S, (2, 0, 0), None))
        decision = self.decoder({TRIPLE_S: 6}, max_distance=1).decode(shifted, "TTTTTTTT", "AACCGGTT")
        self.assertEqual(decision, bd.Decision("no_match", None, (None, 0, 0), None))
        exact_only = self.decoder({TRIPLE_A: 100}, max_distance=0)
        self.assertEqual(exact_only.decode(*TRIPLE_A).status, "exact")
        self.assertEqual(exact_only.decode("AAAAAAAC", "TTTTTTTT", "AACCGGTT").status, "no_match")

    def test_minimum_distance_candidates_only(self):
        # A supported triple that needs a non-minimal candidate is never considered:
        # TTTTTTTT is exact in Round 2, so CACACACA (distance > 0) is not a candidate.
        far = ("AAAAAAAA", "CACACACA", "AACCGGTT")
        decision = self.decoder({far: 100}).decode("AAAAAAAT", "TTTTTTTT", "AACCGGTT")
        self.assertEqual(decision.status, "below_threshold")

    def test_bytes_entry_point_agrees_with_text(self):
        rng = random.Random(21)
        counts = {TRIPLE_A: 50, TRIPLE_B: 50, TRIPLE_S: 3}
        decoder = self.decoder(counts)
        statuses = set()
        queries = [
            TRIPLE_A,                                    # exact
            ("AAAAAAAC", "TTTTTTTT", "AACCGGTT"),        # corrected
            ("AAAAAAAT", "TTTTTTTT", "AACCGGTT"),        # ambiguous
            ("CGTACGTA", "TTTTTTTT", "AACCGGTT"),        # below threshold
            ("TGTGTGTG", "TTTTTTTT", "AACCGGTT"),        # no match
        ]
        for _ in range(3000):
            raws = []
            for whitelist in (ROUND1, ROUND2, ROUND3):
                raw = rng.choice(whitelist)
                roll = rng.random()
                if roll < 0.35:
                    raw = mutate(rng, raw)
                elif roll < 0.40:
                    raw = raw[:-1] + "N"
                raws.append(raw)
            queries.append(tuple(raws))
        for raws in queries:
            text = decoder.decode(*raws)
            data = decoder.decode_bytes(*(raw.encode() for raw in raws))
            self.assertEqual(text, data, raws)
            statuses.add(text.status)
            if text.sequences is not None:
                self.assertTrue(all(isinstance(part, str) for part in data.sequences))
        self.assertEqual(statuses, set(bd.DECISION_STATUSES))

    def test_make_decoder_checks_the_profile(self):
        layout, calibration = make_layout(), make_calibration({TRIPLE_A: 9}, 5)
        for overrides, expected in (
            ({"max_distance": 3}, "barcode_decoding.gex.max_distance"),
            ({"max_distance": -1}, "barcode_decoding.gex.max_distance"),
            ({"max_distance": True}, "barcode_decoding.gex.max_distance"),
            ({"max_distance": "2"}, "barcode_decoding.gex.max_distance"),
            ({"mode": "fuzzy"}, "barcode_decoding.gex.mode"),
            ({"arm": "grna", "max_distance": 3}, "barcode_decoding.grna.max_distance"),
        ):
            with self.assertRaises(bd.BarcodeDecoderError) as caught:
                bd.make_decoder(layout, calibration, make_profile(**overrides))
            self.assertIn(expected, str(caught.exception))

    def test_unknown_mode_names_the_config_key_of_its_arm(self):
        layout, calibration = make_layout(), make_calibration({TRIPLE_A: 9}, 5)
        for arm in ("gex", "grna"):
            with self.subTest(arm=arm):
                with self.assertRaises(bd.BarcodeDecoderError) as caught:
                    bd.make_decoder(layout, calibration, make_profile(arm=arm, mode="fuzzy"))
                self.assertIn(f"config key barcode_decoding.{arm}.mode", str(caught.exception))
                self.assertIn("'fuzzy'", str(caught.exception))

    def test_make_decoder_checks_window_length(self):
        sets = {1: ["ACGTAC", "TTTTTT"], 2: ROUND2, 3: ROUND3}
        with self.assertRaises(bd.BarcodeDecoderError) as caught:
            bd.make_decoder(make_layout(sets), make_calibration({}, 5), make_profile())
        self.assertIn("round 1", str(caught.exception))

    def test_decoder_uses_the_layout_whitelist_as_given(self):
        """The index is built from `by_sequence`, the final whitelist of the layout."""
        sets = {1: ["AAAAAAAA", "CCCCCCCC"], 2: ROUND2, 3: ROUND3}
        decoder = bd.make_decoder(make_layout(sets), make_calibration({TRIPLE_A: 9}, 5), make_profile())
        self.assertEqual(decoder.indexes[1].sequences, ("AAAAAAAA", "CCCCCCCC"))
        # AAAAAATT is not in this layout: it is now a distance-2 query, not exact.
        decision = decoder.decode("AAAAAATT", "TTTTTTTT", "AACCGGTT")
        self.assertEqual(decision, bd.Decision("corrected", TRIPLE_A, (2, 0, 0), None))

    def test_quality_mode_is_imported_on_demand(self):
        layout, calibration = make_layout(), make_calibration({TRIPLE_A: 9}, 5)
        profile = make_profile(mode="quality")
        original = bd._import_quality_module
        self.addCleanup(setattr, bd, "_import_quality_module", original)

        def absent():
            raise ImportError("No module named 'barcode_decoder_quality'")

        bd._import_quality_module = absent
        with self.assertRaises(bd.BarcodeDecoderError) as caught:
            bd.make_decoder(layout, calibration, profile)
        self.assertIn("barcode_decoder_quality.py", str(caught.exception))
        self.assertIn("config key barcode_decoding.gex.mode", str(caught.exception))

        received = []

        class FakeQualityDecoder:
            def __init__(self, *arguments):
                received.extend(arguments)

        bd._import_quality_module = lambda: SimpleNamespace(QualityDecoder=FakeQualityDecoder)
        decoder = bd.make_decoder(layout, calibration, profile)
        self.assertIsInstance(decoder, FakeQualityDecoder)
        self.assertIs(received[0], layout)
        self.assertIs(received[1], calibration)
        self.assertIs(received[2], profile)
        self.assertIsInstance(received[3], bd.ParityDecoder)
        self.assertEqual(received[3].threshold, 5)
        self.assertEqual(sorted(received[3].indexes), [1, 2, 3])


class GatesAndStatisticsTest(unittest.TestCase):
    def reader(self, counts=None, **profile_overrides):
        layout = make_layout()
        profile = make_profile(**profile_overrides)
        decoder = bd.make_decoder(layout, make_calibration(counts or {TRIPLE_A: 9}, 5), profile)
        return bd.BarcodeReadDecoder(layout, decoder, profile)

    def test_gate_order(self):
        reader = self.reader()
        good = barcode_read(*TRIPLE_A)
        with_n = barcode_read(*TRIPLE_A, umi="ACGTNCGTAC")
        # Too short wins over N, for either read.
        self.assertEqual(reader.decode_read(44, with_n), bd.ReadResult("too_short", None, None))
        self.assertEqual(reader.decode_read(100, with_n[:57]).status, "too_short")
        self.assertEqual(reader.decode_read(0, good).status, "too_short")
        self.assertEqual(reader.decode_read(100, "").status, "too_short")
        # At the limits the read passes the length gate.
        self.assertEqual(reader.decode_read(45, with_n), bd.ReadResult("ambig", "ACGTNCGTAC", None))
        self.assertEqual(reader.decode_read(45, good).status, "exact")
        # N in any window is ambiguous even when the triple would not match anyway.
        junk_with_n = barcode_read("NGGGTTTA", "TTTTTTTT", "AACCGGTT")
        self.assertEqual(reader.decode_read(100, junk_with_n).status, "ambig")
        for position in (10, 17, 30, 37, 50, 57):
            read = good[:position] + "N" + good[position + 1:]
            self.assertEqual(reader.decode_read(100, read).status, "ambig", position)
        # N in a linker or past the structure is tolerated.
        for position in (18, 29, 38, 49):
            read = good[:position] + "N" + good[position + 1:]
            self.assertEqual(reader.decode_read(100, read).status, "exact", position)
        self.assertEqual(reader.decode_read(100, good + "NNNN").status, "exact")
        self.assertEqual(
            reader.stats.counts(),
            {
                "number_of_reads": 18,
                "reads_too_short": 4,
                "reads_ambig_bc": 8,
                "bc_edit_dist_0": 6,
                "bc_edit_dist_1": 0,
                "bc_edit_dist_2": 0,
                "bc_edit_dist_NA": 0,
                "reads_bc_exact": 6,
                "reads_bc_corrected": 0,
                "reads_bc_no_match": 0,
                "reads_bc_ambiguous": 0,
                "reads_bc_below_threshold": 0,
                "reads_barcode_read_truncated": 0,
            },
        )
        reader.stats.check_identity()

    def test_edit_distance_classes_are_counted_before_the_joint_rule(self):
        reader = self.reader({TRIPLE_A: 9, TRIPLE_S: 9})
        reads = {
            "exact": barcode_read(*TRIPLE_A),
            "corrected_1": barcode_read("AAAAAAAC", "TTTTTTTT", "AACCGGTT"),
            "rejected_1": barcode_read("CCCCCCCA", "TTTTTTTT", "AACCGGTT"),
            "corrected_2": barcode_read("CGTACGTA", "TTTTTTTA", "AACCGGTT"),
            "rejected_2": barcode_read("GGGGGGTT", "CACACACA", "ATATATAT"),
            "no_match": barcode_read("TGTGTGTG", "TTTTTTTT", "AACCGGTT"),
        }
        results = {name: reader.decode_read(100, read) for name, read in reads.items()}
        self.assertEqual(
            {name: result.status for name, result in results.items()},
            {
                "exact": "exact",
                "corrected_1": "corrected",
                "rejected_1": "below_threshold",
                "corrected_2": "corrected",
                "rejected_2": "below_threshold",
                "no_match": "no_match",
            },
        )
        self.assertEqual(results["corrected_2"].decision.sequences, TRIPLE_S)
        self.assertEqual(results["corrected_2"].decision.distances, (2, 1, 0))
        self.assertEqual(results["corrected_1"].umi, UMI)
        counts = reader.stats.counts()
        self.assertEqual(
            [counts[f"bc_edit_dist_{label}"] for label in ("0", "1", "2", "NA")], [1, 2, 2, 1]
        )
        self.assertEqual(reader.stats.reads_decoded, 3)
        self.assertEqual(counts["reads_bc_below_threshold"], 2)
        self.assertEqual(counts["reads_bc_no_match"], counts["bc_edit_dist_NA"])
        self.assertEqual(
            reader.stats.per_round(),
            {
                1: {"0": 1, "1": 2, "2": 2, "NA": 1},
                2: {"0": 5, "1": 1, "2": 0, "NA": 0},
                3: {"0": 6, "1": 0, "2": 0, "NA": 0},
            },
        )
        reader.stats.check_identity()

    def test_truncated_barcode_read_in_the_grna_profile(self):
        """A 50-57 nt barcode read passes the gRNA gate and fails at the BC1 window."""
        reader = self.reader(arm="grna", max_distance=1, min_cdna_length=20, min_barcode_read_length=50)
        good = barcode_read(*TRIPLE_A)
        self.assertEqual(reader.decode_read(20, good[:49]).status, "too_short")
        result = reader.decode_read(20, good[:52])
        self.assertEqual(result.status, "no_match")
        self.assertEqual(result.decision.distances, (None, 0, 0))
        self.assertEqual(reader.decode_read(20, good[:50]).status, "no_match")
        # N in the part of the BC1 window that exists is still ambiguous.
        self.assertEqual(reader.decode_read(20, good[:51] + "N").status, "ambig")
        self.assertEqual(reader.decode_read(19, good).status, "too_short")
        self.assertEqual(reader.decode_read(20, good).status, "exact")
        counts = reader.stats.counts()
        self.assertEqual(counts["reads_barcode_read_truncated"], 2)
        self.assertEqual(counts["bc_edit_dist_NA"], 2)
        self.assertEqual(counts["reads_too_short"], 2)
        self.assertEqual(counts["reads_ambig_bc"], 1)
        reader.stats.check_identity()

    def test_truncated_read_is_counted_whatever_the_decode_outcome(self):
        """A declared length past the last barcode window: a short read can decode exactly."""
        # The v3 windows followed by a 12-nt trailing segment (BC1 ends at 58).
        structure = SimpleNamespace(name="custom", length=70, umi=V3.umi, rounds=V3.rounds)
        layout = make_layout(structure=structure)
        profile = make_profile(arm="grna", max_distance=1, min_cdna_length=20, min_barcode_read_length=50)
        decoder = bd.make_decoder(layout, make_calibration({TRIPLE_A: 9}, 5), profile)
        text_reader = bd.BarcodeReadDecoder(layout, decoder, profile)
        byte_reader = bd.BarcodeReadDecoder(layout, decoder, profile)
        full = barcode_read(*TRIPLE_A) + "GATTACAGATTA"
        one_off = barcode_read("AAAAAAAC", *TRIPLE_A[1:]) + "GATTACAGATTA"
        self.assertEqual(len(full), structure.length)
        plan = [
            # (barcode read, status, counted as truncated)
            (full, "exact", False),
            (full + "ACGT", "exact", False),
            (full[:69], "exact", True),
            (full[:58], "exact", True),          # every window whole, the tail missing
            (one_off[:60], "corrected", True),
            (one_off, "corrected", False),
            (full[:55], "no_match", True),       # BC1 window cut
            (full[:51] + "N" + full[52:60], "ambig", False),
            (full[:49], "too_short", False),
        ]
        for read, status, _ in plan:
            self.assertEqual(text_reader.decode_read(20, read).status, status, read)
            self.assertEqual(byte_reader.decode_read_bytes(20, read.encode()).status, status, read)
        # A cDNA read under its gate is too short whatever the barcode read holds.
        self.assertEqual(text_reader.decode_read(19, full[:60]).status, "too_short")
        self.assertEqual(byte_reader.decode_read_bytes(19, full[:60].encode()).status, "too_short")
        counts = text_reader.stats.counts()
        self.assertEqual(counts, byte_reader.stats.counts())
        self.assertEqual(counts["reads_barcode_read_truncated"], sum(flag for _, _, flag in plan))
        self.assertEqual(counts["reads_barcode_read_truncated"], 4)
        self.assertEqual(
            (counts["reads_bc_exact"], counts["reads_bc_corrected"], counts["bc_edit_dist_NA"]), (4, 2, 1)
        )
        # Not a subset of bc_edit_dist_NA for such a structure.
        self.assertGreater(counts["reads_barcode_read_truncated"], counts["bc_edit_dist_NA"])
        self.assertEqual((counts["reads_too_short"], counts["reads_ambig_bc"]), (2, 1))
        text_reader.stats.check_identity()
        restored = bd.DecodeStats.from_dict(json.loads(json.dumps(text_reader.stats.to_dict())))
        self.assertEqual(restored.counts(), counts)

    def test_truncated_reads_are_no_match_when_the_structure_ends_with_a_barcode_window(self):
        """The v3 and v2 presets end with the BC1 window: a truncated read cannot decode."""
        v2 = SimpleNamespace(name="v2", length=86, umi=(0, 10), rounds={1: (78, 86), 2: (48, 56), 3: (10, 18)})

        def v2_read(bc1, bc2, bc3):
            return UMI + bc3 + "GTGGCCGATGTTTCGCATCGGCGTACGACT" + bc2 + "ATCCACGTGCTTGAGACTGTGG" + bc1

        rng = random.Random(2026)
        for structure, build in ((V3, barcode_read), (v2, v2_read)):
            layout = make_layout(structure=structure)
            profile = make_profile(arm="grna", max_distance=1, min_cdna_length=20, min_barcode_read_length=50)
            decoder = bd.make_decoder(layout, make_calibration({TRIPLE_A: 9, TRIPLE_B: 9}, 5), profile)
            reader = bd.BarcodeReadDecoder(layout, decoder, profile)
            self.assertEqual(structure.length, max(end for _, end in structure.rounds.values()))
            expected = 0
            statuses = set()
            for _ in range(3000):
                parts = [rng.choice(whitelist) for whitelist in (ROUND1, ROUND2, ROUND3)]
                if rng.random() < 0.3:
                    position = rng.randrange(3)
                    parts[position] = mutate(rng, parts[position])
                read = build(*parts)
                if rng.random() < 0.5:
                    read = read[: rng.randrange(45, structure.length + 1)]
                result = reader.decode_read(20, read)
                statuses.add(result.status)
                if len(read) < structure.length and result.status not in ("too_short", "ambig"):
                    self.assertEqual(result.status, "no_match", (structure.name, read))
                    expected += 1
            rows = reader.stats.counts()
            self.assertGreater(expected, 100)
            self.assertEqual(rows["reads_barcode_read_truncated"], expected)
            self.assertLessEqual(rows["reads_barcode_read_truncated"], rows["bc_edit_dist_NA"])
            self.assertLessEqual({"exact", "corrected", "no_match", "too_short"}, statuses)
            reader.stats.check_identity()

    def random_reads(self, rng, n):
        reads = []
        for _ in range(n):
            parts = []
            for whitelist in (ROUND1, ROUND2, ROUND3):
                raw = rng.choice(whitelist)
                roll = rng.random()
                if roll < 0.3:
                    raw = mutate(rng, raw)
                elif roll < 0.33:
                    raw = "N" + raw[1:]
                parts.append(raw)
            read = barcode_read(*parts)
            if rng.random() < 0.05:
                read = read[: rng.randrange(0, 58)]
            cdna_length = rng.choice((0, 30, 44, 45, 60, 100))
            reads.append((cdna_length, read))
        return reads

    def test_identity_on_a_random_stream_and_bytes_agreement(self):
        rng = random.Random(77)
        reads = self.random_reads(rng, 4000)
        counts = {TRIPLE_A: 9, TRIPLE_B: 9, TRIPLE_S: 2}
        for overrides in ({}, {"arm": "grna", "max_distance": 1, "min_cdna_length": 20, "min_barcode_read_length": 50}):
            text_reader = self.reader(counts, **overrides)
            byte_reader = self.reader(counts, **overrides)
            for cdna_length, read in reads:
                text = text_reader.decode_read(cdna_length, read)
                data = byte_reader.decode_read_bytes(cdna_length, read.encode())
                self.assertEqual(text.status, data.status)
                self.assertEqual(text.decision, data.decision)
                self.assertEqual(None if text.umi is None else text.umi.encode(), data.umi)
            rows = text_reader.stats.counts()
            self.assertEqual(rows, byte_reader.stats.counts())
            self.assertEqual(text_reader.stats.per_round(), byte_reader.stats.per_round())
            self.assertEqual(rows["number_of_reads"], len(reads))
            self.assertEqual(
                rows["number_of_reads"],
                rows["reads_too_short"]
                + rows["reads_ambig_bc"]
                + rows["bc_edit_dist_NA"]
                + rows["bc_edit_dist_0"]
                + rows["bc_edit_dist_1"]
                + rows["bc_edit_dist_2"],
            )
            for key in ("reads_too_short", "reads_ambig_bc", "bc_edit_dist_NA", "bc_edit_dist_0", "bc_edit_dist_1"):
                self.assertGreater(rows[key], 0, key)
            self.assertLessEqual(
                text_reader.stats.reads_decoded,
                rows["bc_edit_dist_0"] + rows["bc_edit_dist_1"] + rows["bc_edit_dist_2"],
            )
            if overrides:
                self.assertEqual(rows["bc_edit_dist_2"], 0)
                self.assertGreater(rows["reads_barcode_read_truncated"], 0)
            else:
                self.assertGreater(rows["bc_edit_dist_2"], 0)
                self.assertEqual(rows["reads_barcode_read_truncated"], 0)
            text_reader.stats.check_identity()

    def test_merge_and_serialisation(self):
        rng = random.Random(5)
        reads = self.random_reads(rng, 1500)
        whole = self.reader()
        parts = [self.reader(), self.reader(), self.reader()]
        for index, (cdna_length, read) in enumerate(reads):
            whole.decode_read(cdna_length, read)
            parts[index % 3].decode_read(cdna_length, read)
        merged = bd.DecodeStats()
        for part in parts:
            merged.merge(bd.DecodeStats.from_dict(json.loads(json.dumps(part.stats.to_dict()))))
        self.assertEqual(merged.counts(), whole.stats.counts())
        self.assertEqual(merged.per_round(), whole.stats.per_round())
        self.assertEqual(merged.to_dict(), whole.stats.to_dict())
        merged.check_identity()
        self.assertTrue(all(type(value) is int for value in merged.counts().values()))

    def test_bulk_counters_and_identity_check(self):
        stats = bd.DecodeStats()
        stats.add_too_short(3)
        stats.add_ambig(2)
        stats.add_exact(5)
        stats.add_decision(bd.Decision("no_match", None, (None, 0, 2), None), truncated=True)
        stats.add_decision(bd.Decision("ambiguous", None, (1, 0, 2), None))
        stats.check_identity()
        rows = stats.counts()
        self.assertEqual(rows["number_of_reads"], 12)
        self.assertEqual(rows["bc_edit_dist_0"], 5)
        self.assertEqual(rows["bc_edit_dist_2"], 1)
        self.assertEqual(rows["bc_edit_dist_NA"], 1)
        self.assertEqual(rows["reads_barcode_read_truncated"], 1)
        self.assertEqual(stats.per_round()[3], {"0": 5, "1": 0, "2": 2, "NA": 0})
        stats.number_of_reads += 1
        with self.assertRaises(bd.BarcodeDecoderError):
            stats.check_identity()
        broken = stats.to_dict()
        with self.assertRaises(bd.BarcodeDecoderError):
            bd.DecodeStats.from_dict(broken)

    def test_quality_strings_are_sliced_for_a_quality_decoder(self):
        calls = []

        class RecordingDecoder:
            needs_qualities = True

            def decode(self, raw1, raw2, raw3, quals=None):
                calls.append((raw1, raw2, raw3, quals))
                return bd.Decision("exact", (raw1, raw2, raw3), (0, 0, 0), 1.0)

        layout, profile = make_layout(), make_profile(mode="quality")
        reader = bd.BarcodeReadDecoder(layout, RecordingDecoder(), profile)
        read = barcode_read(*TRIPLE_A)
        quality = "".join(chr(33 + (index % 40)) for index in range(58))
        reader.decode_read(100, read, quality)
        reader.decode_read_bytes(100, read.encode(), quality.encode())
        expected = (*TRIPLE_A, (quality[50:58], quality[30:38], quality[10:18]))
        self.assertEqual(calls, [expected, expected])
        with self.assertRaises(bd.BarcodeDecoderError) as caught:
            reader.decode_read(100, read)
        self.assertIn("config key barcode_decoding.gex.mode", str(caught.exception))


class EndToEndTest(unittest.TestCase):
    """Resolve, calibrate and decode a small synthetic gzip FASTQ pair."""

    def test_decode_a_synthetic_pair(self):
        cell_x = TRIPLE_A
        cell_y = ("GGGGGGGG", "GTGTGTGT", "TTGGCCAA")
        cdna = "ACGT" * 15
        plan = (
            [("exact", cell_x, cdna)] * 30
            + [("exact", cell_y, cdna)] * 20
            + [
                ("corrected", ("AAAAAAAC", cell_x[1], cell_x[2]), cdna),
                ("corrected", (cell_x[0], "TTTTTTTA", "AACCGGTA"), cdna),
                ("below_threshold", ("GGGGGGGA", cell_y[1], cell_y[2]), cdna),
                ("no_match", ("TGTGTGTG", cell_x[1], cell_x[2]), cdna),
                ("ambig", (cell_x[0], "TTTTNTTT", cell_x[2]), cdna),
                ("too_short", cell_x, cdna[:44]),
                ("too_short", cell_x, ""),
                ("exact", ("CCCCCCCC", "CACACACA", "ATATATAT"), cdna),
            ]
        )
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            fastq_dir = tmp / "fastq"
            fastq_dir.mkdir()
            names = [f"M1:1:FC:1:1:{index}:1" for index in range(len(plan))]
            write_fastq(
                fastq_dir / "run_LIBX_S1_L001_R1_001.fastq.gz",
                [row[2] for row in plan],
                names=[f"{name} 1:N:0:ACGT" for name in names],
            )
            write_fastq(
                fastq_dir / "run_LIBX_S1_L001_R2_001.fastq.gz",
                [barcode_read(*row[1]) for row in plan],
                names=[f"{name} 2:N:0:ACGT" for name in names],
            )
            cfg = {
                "paths": {"fastq_dir": str(fastq_dir)},
                "libraries": [{"sublibrary_name": "LIBX", "gex_prefix": "LIBX"}],
            }
            pairs = fastq_inputs.resolve_fastq_pairs(cfg, "LIBX", "gex")
            self.assertEqual(len(pairs), 1)
            layout = make_layout()
            profile = make_profile(calibration_first_record=0, calibration_n_records=50)
            sample = bd.read_calibration_sample([pair.r2 for pair in pairs], layout, profile)
            calibration = bd.calibrate(sample, layout, profile)
            # Shares 0.6 and 1.0: the closest to 0.92 is the second rank (count 20).
            self.assertEqual(calibration.counts, {cell_x: 30, cell_y: 20})
            self.assertEqual(calibration.threshold, 20)
            path = bd.write_calibration(calibration, tmp / "barcode_calibration.tsv.gz")
            decoder = bd.make_decoder(layout, bd.read_calibration(path), profile)

            text_reader = bd.BarcodeReadDecoder(layout, decoder, profile)
            statuses = []
            accepted = []
            for header1, seq1, _qual1, _header2, seq2, _qual2 in fastq_inputs.open_fastq_pair_records(
                pairs[0].r1, pairs[0].r2
            ):
                result = text_reader.decode_read(len(seq1), seq2)
                statuses.append(result.status)
                if result.decision is not None and result.decision.sequences is not None:
                    accepted.append((header1.split()[0], result.decision.sequences, result.umi))
            self.assertEqual(statuses, [row[0] for row in plan])
            self.assertEqual(len(accepted), 53)
            self.assertEqual(accepted[50], ("@M1:1:FC:1:1:50:1", cell_x, UMI))
            self.assertEqual(accepted[51][1], cell_x)
            self.assertEqual(accepted[52][1], ("CCCCCCCC", "CACACACA", "ATATATAT"))

            byte_reader = bd.BarcodeReadDecoder(layout, decoder, profile)
            byte_statuses = [
                byte_reader.decode_read_bytes(len(record[1]), record[4]).status
                for record in fastq_inputs.open_fastq_pair_records(
                    pairs[0].r1, pairs[0].r2, binary=True
                )
            ]
            self.assertEqual(byte_statuses, statuses)

            expected = {
                "number_of_reads": 58,
                "reads_too_short": 2,
                "reads_ambig_bc": 1,
                "bc_edit_dist_0": 51,
                "bc_edit_dist_1": 3,
                "bc_edit_dist_2": 0,
                "bc_edit_dist_NA": 1,
                "reads_bc_exact": 51,
                "reads_bc_corrected": 2,
                "reads_bc_no_match": 1,
                "reads_bc_ambiguous": 0,
                "reads_bc_below_threshold": 1,
                "reads_barcode_read_truncated": 0,
            }
            self.assertEqual(text_reader.stats.counts(), expected)
            self.assertEqual(byte_reader.stats.counts(), expected)
            text_reader.stats.check_identity()


class RealLayoutIntegrationTest(unittest.TestCase):
    """The decoder on a layout built by scripts/barcode_layout.py, when available."""

    SETS = ("csm-B-R1-rank2", "csm-B-L-rank2", "csm-B-L-rank3")

    def test_decoder_with_a_real_layout_and_profile(self):
        try:
            from scripts import barcode_layout, pipeline_config
        except Exception as error:  # the modules belong to another work package
            self.skipTest(f"scripts/barcode_layout.py or pipeline_config.py cannot be imported: {error!r}")
        set_dir = ROOT / "references" / "barcode_sets" / "custom"
        missing = [name for name in self.SETS if not (set_dir / f"{name}.tsv").is_file()]
        if missing:
            self.skipTest(f"tracked barcode sets are not in references/barcode_sets/custom yet: {missing}")
        cfg = {
            "paths": {"fastq_dir": "fastq", "output_dir": "output"},
            "barcode_layout": {
                "schema": 1,
                "read_structure": "v3",
                "round1": {"sets": [self.SETS[0]]},
                "round2": {"sets": [self.SETS[1]]},
                "round3": {"sets": [self.SETS[2]]},
                "samples": {"ctrl": "A1:H12"},
            },
            "libraries": [{"sublibrary_name": "S1", "gex_prefix": "S1gex", "grna_prefix": "S1grna"}],
        }
        with contextlib.redirect_stdout(io.StringIO()):
            layout = barcode_layout.load_layout(cfg, str(ROOT / "config.yaml"), "S1")
        gex = pipeline_config.decoder_profile(cfg, "gex")
        grna = pipeline_config.decoder_profile(cfg, "grna")
        # The calibration windows of DESIGN.md section 5.1.
        self.assertEqual(
            (gex.calibration_first_record, gex.calibration_n_records, gex.calibration_fallback_head),
            (2_999_999, 1_000_000, True),
        )
        self.assertEqual((grna.calibration_first_record, grna.calibration_n_records), (0, 200_000))
        self.assertEqual((gex.mode, gex.max_distance, gex.min_cdna_length), ("parity", 2, 45))
        self.assertEqual(gex.min_barcode_read_length, layout.read_structure.length)
        self.assertEqual((grna.max_distance, grna.min_cdna_length, grna.min_barcode_read_length), (1, 20, 50))

        whitelists = {rnd: bd.round_sequences(layout, rnd) for rnd in (1, 2, 3)}
        self.assertEqual([len(whitelists[rnd]) for rnd in (1, 2, 3)], [192, 96, 96])
        for rnd in (1, 2, 3):
            self.assertEqual(set(whitelists[rnd]), set(layout.rounds[rnd].table["sequence"]))
        cell = tuple(whitelists[rnd][7] for rnd in (1, 2, 3))
        read = barcode_read(*cell)
        self.assertEqual(bd.extract_windows(read, layout.read_structure), (UMI, *cell))

        with tempfile.TemporaryDirectory() as tmp:
            path = write_fastq(Path(tmp) / "S1gex_R2_001.fastq.gz", [read] * 40)
            small = SimpleNamespace(
                arm="gex", mode="parity", max_distance=2,
                calibration_first_record=10, calibration_n_records=20, calibration_fallback_head=True,
                min_cdna_length=gex.min_cdna_length, min_barcode_read_length=gex.min_barcode_read_length,
            )
            sample = bd.read_calibration_sample([path], layout, small)
        self.assertEqual((sample.window_used, sample.n_sampled, dict(sample.triples)), ("primary", 20, {cell: 20}))
        calibration = bd.calibrate(sample, layout, small)
        self.assertEqual(calibration.threshold, 20)
        decoder = bd.make_decoder(layout, calibration, gex)
        self.assertIsInstance(decoder, bd.ParityDecoder)
        reader = bd.BarcodeReadDecoder(layout, decoder, gex)
        self.assertEqual(reader.decode_read(60, read).decision, bd.Decision("exact", cell, (0, 0, 0), None))
        self.assertEqual(reader.decode_read(60, read[:57]).status, "too_short")
        for rnd in (1, 2, 3):
            self.assertIn(cell[rnd - 1], layout.rounds[rnd].by_sequence)


if __name__ == "__main__":
    unittest.main()
