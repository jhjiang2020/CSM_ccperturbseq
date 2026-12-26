"""Guide UMI collapse: definition, order independence and the two counts.

Covers `scripts/guide_umi.py` (`.agents/dev/native_gex_v3/cell_calling/
BARCODE_TO_CELL_DESIGN.md` section 4.1). The reference implementation below
is the plain definition written as directly as possible; the module must agree
with it on random groups, whichever of its two search paths it takes.
"""
import random
import unittest

from scripts.guide_umi import (
    UmiCounts,
    collapse_group,
    count_umis,
    rank_umis,
    umi_cluster_map,
)


def naive_cluster_map(umi_counts, max_edits):
    """The rule of B2C 4.1, literally: rank, then every pair in rank order."""
    order = sorted(umi_counts, key=lambda u: (-umi_counts[u], u))
    parent = {}
    for i, high in enumerate(order):
        if high in parent:
            continue
        for low in order[i + 1:]:
            if low in parent:
                continue
            distance = sum(a != b for a, b in zip(high, low))
            if distance <= max_edits and umi_counts[high] >= 2 * umi_counts[low] - 1:
                parent[low] = high
    return {u: parent.get(u, u) for u in order}


def legacy_cluster_map(umi_counts, max_edits=1):
    """Re-statement of Step 4's pre-v3 `_directional_umi_cluster_map`.

    Step 4 now calls `guide_umi` and no longer defines that function; this
    copy keeps the old rule so the comparison with it stays testable. Sort by
    count only (stable on input order), then the same traversal.
    """
    if len(umi_counts) <= 1 or max_edits <= 0:
        return {u: u for u in umi_counts}
    umis = sorted(umi_counts.keys(), key=lambda u: umi_counts[u], reverse=True)
    parent = {}
    for i, high in enumerate(umis):
        if high in parent:
            continue
        for low in umis[i + 1:]:
            if low in parent:
                continue
            if sum(a != b for a, b in zip(high, low)) <= max_edits:
                if umi_counts[high] >= 2 * umi_counts[low] - 1:
                    parent[low] = high
    return {u: parent.get(u, u) for u in umis}


def random_group(rng, n_umis, length=6, alphabet="ACGT", max_reads=12, seeds=None):
    """A group with planted near neighbours so that collapses actually happen."""
    group = {}
    seeds = seeds or max(1, n_umis // 4)
    bases = ["".join(rng.choice(alphabet) for _ in range(length)) for _ in range(seeds)]
    while len(group) < n_umis:
        umi = list(rng.choice(bases))
        for _ in range(rng.choice((0, 1, 1, 2, 3))):
            umi[rng.randrange(length)] = rng.choice(alphabet)
        group["".join(umi)] = rng.randint(1, max_reads)
        if len(group) >= len(alphabet) ** length:
            break
    return group


def tie_free_group(rng, n_umis, length=6):
    group = random_group(rng, n_umis, length=length)
    counts = rng.sample(range(1, 4 * len(group) + 1), len(group))
    return dict(zip(group, counts))


class DefinitionTests(unittest.TestCase):
    def test_chain_10_3_1_gives_two(self):
        # A(10) absorbs B(3); C(1) is one edit from B only. B is absorbed, so
        # it never becomes a parent and C stays alone: two molecules.
        group = {"AAAA": 10, "AAAT": 3, "AATT": 1}
        cluster = umi_cluster_map(group, max_edits=1)
        self.assertEqual(cluster, {"AAAA": "AAAA", "AAAT": "AAAA", "AATT": "AATT"})
        self.assertEqual(count_umis(group, 1).umi_count, 2)

    def test_count_condition(self):
        # 5 >= 2*3 - 1 absorbs; 5 >= 2*4 - 1 does not.
        self.assertEqual(count_umis({"AAAA": 5, "AAAT": 3}).umi_count, 1)
        self.assertEqual(count_umis({"AAAA": 5, "AAAT": 4}).umi_count, 2)
        # Equal counts of one read each: 1 >= 1, absorbed by the smaller sequence.
        self.assertEqual(umi_cluster_map({"AAAT": 1, "AAAA": 1}),
                         {"AAAA": "AAAA", "AAAT": "AAAA"})

    def test_tie_broken_by_sequence(self):
        group = {"CCCC": 3, "ACCC": 3, "CCCA": 2}
        self.assertEqual(rank_umis(group), ["ACCC", "CCCC", "CCCA"])
        # ACCC (3) cannot absorb CCCC (3 >= 2*3 - 1 fails), so both are
        # parents; CCCA is two edits from ACCC and one from CCCC (3 >= 3).
        self.assertEqual(umi_cluster_map(group),
                         {"ACCC": "ACCC", "CCCC": "CCCC", "CCCA": "CCCC"})

    def test_max_edits_zero_is_no_collapse(self):
        group = {"AAAA": 10, "AAAT": 1, "AATT": 1}
        self.assertEqual(umi_cluster_map(group, 0), {u: u for u in group})
        self.assertEqual(count_umis(group, 0), UmiCounts(3, 1, 3, 12))

    def test_two_edits(self):
        group = {"AAAA": 10, "AATT": 2}
        self.assertEqual(count_umis(group, 1).umi_count, 2)
        self.assertEqual(count_umis(group, 2).umi_count, 1)

    def test_unequal_lengths_raise(self):
        with self.assertRaisesRegex(ValueError, "unequal length"):
            umi_cluster_map({"AAAA": 2, "AAA": 1})
        with self.assertRaisesRegex(ValueError, "unequal length"):
            count_umis({"AAAA": 2, "AAAAA": 1}, max_edits=0)

    def test_bad_input(self):
        with self.assertRaisesRegex(ValueError, "max_umi_edits"):
            umi_cluster_map({"AAAA": 1}, max_edits=-1)
        with self.assertRaisesRegex(TypeError, "max_umi_edits"):
            umi_cluster_map({"AAAA": 1}, max_edits=True)
        with self.assertRaisesRegex(ValueError, "at least 1"):
            umi_cluster_map({"AAAA": 0})
        with self.assertRaises(TypeError):
            umi_cluster_map({"AAAA": 1.5})
        with self.assertRaises(TypeError):
            umi_cluster_map([("AAAA", 1)])

    def test_empty_input(self):
        self.assertEqual(umi_cluster_map({}), {})
        cluster, counts = collapse_group({})
        self.assertEqual(cluster, {})
        self.assertEqual(counts, UmiCounts(0, 0, 0, 0))

    def test_single_umi(self):
        self.assertEqual(count_umis({"ACGT": 1}), UmiCounts(1, 0, 1, 1))
        self.assertEqual(count_umis({"ACGT": 7}), UmiCounts(1, 1, 1, 7))

    def test_counts_fields(self):
        group = {"AAAA": 10, "AAAT": 3, "AATT": 1, "GGGG": 1, "CCCC": 2}
        counts = count_umis(group)
        self.assertEqual(counts.umi_count, 4)     # AAAA, AATT, GGGG, CCCC
        self.assertEqual(counts.umi_count_r2, 2)  # AAAA, CCCC
        self.assertEqual(counts.umi_count_raw, 5)
        self.assertEqual(counts.read_count, 17)
        self.assertEqual(counts._asdict()["umi_count_r2"], 2)

    def test_r2_may_be_zero(self):
        self.assertEqual(count_umis({"AAAA": 1, "CCCC": 1}).umi_count_r2, 0)

    def test_accepts_numpy_integers(self):
        try:
            import numpy as np
        except ImportError:  # pragma: no cover - numpy is in both environments
            self.skipTest("numpy not installed")
        group = {"AAAA": np.int64(10), "AAAT": np.int32(3)}
        self.assertEqual(count_umis(group), UmiCounts(1, 1, 2, 13))
        self.assertIs(type(count_umis(group).read_count), int)


class PropertyTests(unittest.TestCase):
    def test_order_independence(self):
        rng = random.Random(20261225)
        for _ in range(200):
            group = random_group(rng, rng.randint(2, 40), length=5, max_reads=6)
            expected_map, expected_counts = collapse_group(group)
            items = list(group.items())
            for _ in range(10):
                rng.shuffle(items)
                cluster, counts = collapse_group(dict(items))
                self.assertEqual(cluster, expected_map)
                self.assertEqual(list(cluster), list(expected_map))
                self.assertEqual(counts, expected_counts)

    def test_equals_naive_reference(self):
        rng = random.Random(7)
        for trial in range(3000):
            length = rng.choice((4, 5, 6, 8))
            n_umis = rng.randint(0, 60)
            max_edits = rng.choice((0, 1, 1, 1, 2, 3))
            group = random_group(rng, n_umis, length=length, max_reads=rng.choice((2, 5, 30)))
            with self.subTest(trial=trial, max_edits=max_edits):
                self.assertEqual(umi_cluster_map(group, max_edits),
                                 naive_cluster_map(group, max_edits))

    def test_both_search_paths_equal_reference(self):
        # Large groups take the neighbour-lookup path, tiny ones the pairwise
        # scan; a 2-letter alphabet with 3 edits forces either on demand.
        rng = random.Random(11)
        for trial in range(40):
            group = random_group(rng, rng.randint(150, 400), length=10, max_reads=40)
            self.assertEqual(umi_cluster_map(group, 1), naive_cluster_map(group, 1))
        for trial in range(200):
            group = random_group(rng, rng.randint(2, 30), length=6, alphabet="AC", max_reads=8)
            for max_edits in (1, 2, 3):
                self.assertEqual(umi_cluster_map(group, max_edits),
                                 naive_cluster_map(group, max_edits))

    def test_r2_identity(self):
        rng = random.Random(3)
        for _ in range(2000):
            group = random_group(rng, rng.randint(0, 50), length=5, max_reads=4)
            max_edits = rng.choice((0, 1, 2))
            cluster, counts = collapse_group(group, max_edits)
            parents = set(cluster.values())
            self.assertEqual(counts.umi_count_r2,
                             sum(1 for p in parents if group[p] >= 2))
            supported = {u: c for u, c in group.items() if c >= 2}
            self.assertEqual(counts.umi_count_r2,
                             len(set(naive_cluster_map(supported, max_edits).values())))
            self.assertLessEqual(counts.umi_count_r2, counts.umi_count)
            self.assertLessEqual(counts.umi_count, counts.umi_count_raw)
            self.assertEqual(counts.umi_count_raw, len(group))
            self.assertEqual(counts.read_count, sum(group.values()))

    def test_equals_legacy_on_tie_free_groups(self):
        rng = random.Random(42)
        for trial in range(1000):
            group = tie_free_group(rng, rng.randint(1, 50))
            max_edits = rng.choice((0, 1, 1, 2))
            # The legacy sort was stable on input order; shuffle to show it
            # does not matter without ties.
            items = list(group.items())
            rng.shuffle(items)
            shuffled = dict(items)
            expected = umi_cluster_map(group, max_edits)
            self.assertEqual(legacy_cluster_map(shuffled, max_edits), expected)

    def test_large_group_is_fast(self):
        import time
        rng = random.Random(5)
        group = {}
        while len(group) < 5000:
            group["".join(rng.choice("ACGT") for _ in range(10))] = rng.randint(1, 50)
        start = time.perf_counter()
        count_umis(group, 1)
        self.assertLess(time.perf_counter() - start, 5.0)


if __name__ == "__main__":
    unittest.main()
