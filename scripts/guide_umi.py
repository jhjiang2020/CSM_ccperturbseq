"""Guide UMI collapse: the one shared rule for counting guide molecules.

Implements `.agents/dev/native_gex_v3/cell_calling/BARCODE_TO_CELL_DESIGN.md`
section 4.1 (decisions D12 and D13 of `.agents/dev/native_gex_v3/DESIGN.md`
section 17.1). A group is the set of UMIs observed for one group key (for
example barcode, guide and iBAR); the caller builds the groups, this module
only collapses one group at a time.

The rule (one-hop collapse with a count condition):

1. UMIs are ranked by read count, highest first; ties are broken by the UMI
   sequence in ascending order. The rank is therefore a function of the
   read counts alone and never of input order.
2. Parents are visited in rank order. A UMI that has already been absorbed is
   never a parent.
3. A parent absorbs every lower-ranked UMI that is not yet absorbed, lies
   within Hamming distance `max_edits` and satisfies
   `count_parent >= 2 * count_child - 1`.
4. Each UMI maps to its parent (a parent maps to itself); the number of
   distinct parents is the UMI count of the group.

This is *not* the UMI-tools directional method: that method follows edges
transitively through a graph, while this rule absorbs only direct neighbours
of a parent. It restates the rule Step 4 applied before v3 (its former
`_directional_umi_cluster_map`, since removed; Step 4 now calls this module).
On groups where no two UMIs tie in read count it gives the same clusters as
that historical rule; on ties the old result depended on input order and this
one does not.

Counts reported per group (`UmiCounts`):

* `umi_count`     - clusters after the collapse of all UMIs;
* `umi_count_r2`  - clusters when UMIs seen in exactly one read are dropped
  before the collapse. A 1-read UMI ranks below every UMI with more reads and
  can absorb none of them (`1 >= 2c - 1` needs `c <= 1`), so this equals the
  number of clusters of the full collapse whose parent has at least 2 reads.
  It may be 0, and `umi_count_r2 <= umi_count` always;
* `umi_count_raw` - distinct exact UMIs;
* `read_count`    - reads of the group.

Complexity, for a group of `n` UMIs of length `L` over an observed alphabet of
`A` characters and `V = sum_{k=1..max_edits} C(L, k) (A - 1)^k` neighbours per
UMI: ranking costs O(n log n). When `V <= n` (the usual case: `V = 3L = 30`
for 10-base UMIs and one edit), each parent enumerates its `V` neighbours and
looks them up in a dict, O(n V L) in all. Otherwise each parent scans the
lower-ranked UMIs whose count can satisfy the count condition, O(n^2 L) in
the worst case. Both paths implement the same definition and return the same
map (checked against a plain reference implementation in
`tests/test_guide_umi.py`).

The module is pure: standard library only, no configuration, no file access.
The configuration key behind `max_edits` is `guide_assignment.max_umi_edits`.
"""
from __future__ import annotations

import bisect
import itertools
import math
import numbers
import operator
from typing import Dict, List, Mapping, NamedTuple, Tuple

MAX_EDITS_KEY = "guide_assignment.max_umi_edits"


class UmiCounts(NamedTuple):
    """The four per-group counts of B2C section 4.1."""

    umi_count: int
    umi_count_r2: int
    umi_count_raw: int
    read_count: int


def _validated_counts(umi_counts: Mapping[str, int]) -> Dict[str, int]:
    """Return `{umi: int(reads)}` after checking types, counts and lengths."""
    if not isinstance(umi_counts, Mapping):
        raise TypeError(
            f"umi_counts must be a mapping of UMI sequence to read count, "
            f"got {type(umi_counts).__name__}"
        )
    counts: Dict[str, int] = {}
    length = None
    for umi, reads in umi_counts.items():
        if not isinstance(umi, str):
            raise TypeError(f"UMI {umi!r} is not a string")
        if isinstance(reads, bool) or not isinstance(reads, numbers.Integral):
            raise TypeError(f"read count of UMI {umi!r} is not an integer: {reads!r}")
        if reads < 1:
            raise ValueError(f"read count of UMI {umi!r} must be at least 1, got {reads}")
        if length is None:
            length = len(umi)
        elif len(umi) != length:
            raise ValueError(
                f"UMIs of unequal length in one group: {umi!r} has length {len(umi)}, "
                f"expected {length}"
            )
        counts[umi] = int(reads)
    return counts


def _validated_max_edits(max_edits) -> int:
    if isinstance(max_edits, bool) or not isinstance(max_edits, numbers.Integral):
        raise TypeError(f"{MAX_EDITS_KEY} must be a non-negative integer, got {max_edits!r}")
    if max_edits < 0:
        raise ValueError(f"{MAX_EDITS_KEY} must be a non-negative integer, got {max_edits}")
    return int(max_edits)


def rank_umis(umi_counts: Mapping[str, int]) -> List[str]:
    """UMIs ordered by read count descending, ties by ascending sequence."""
    counts = _validated_counts(umi_counts)
    return _rank(counts)


def _rank(counts: Dict[str, int]) -> List[str]:
    return sorted(counts, key=lambda umi: (-counts[umi], umi))


def _hamming(a: str, b: str) -> int:
    return sum(map(operator.ne, a, b))


def _neighbour_count(length: int, alphabet_size: int, max_edits: int) -> int:
    """Number of strings at Hamming distance 1..max_edits from one UMI."""
    return sum(
        math.comb(length, k) * (alphabet_size - 1) ** k
        for k in range(1, min(max_edits, length) + 1)
    )


def _neighbours(umi: str, alphabet: Tuple[str, ...], max_edits: int):
    """Yield every distinct string at Hamming distance 1..max_edits from `umi`."""
    chars = list(umi)
    for k in range(1, min(max_edits, len(umi)) + 1):
        for positions in itertools.combinations(range(len(umi)), k):
            choices = [[c for c in alphabet if c != umi[p]] for p in positions]
            for replacement in itertools.product(*choices):
                variant = chars[:]
                for position, char in zip(positions, replacement):
                    variant[position] = char
                yield "".join(variant)


def _cluster(counts: Dict[str, int], max_edits: int) -> Dict[str, str]:
    """The collapse on validated input; returns the map in rank order."""
    order = _rank(counts)
    if max_edits == 0 or len(order) <= 1:
        return {umi: umi for umi in order}

    rank = {umi: index for index, umi in enumerate(order)}
    parent: Dict[str, str] = {}
    length = len(order[0])
    alphabet = tuple(sorted(set("".join(order))))
    use_neighbours = _neighbour_count(length, len(alphabet), max_edits) <= len(order)
    # Descending counts as an ascending key, for the start of the pairwise scan.
    negative_counts = [-counts[umi] for umi in order]

    for index, umi in enumerate(order):
        if umi in parent:
            continue
        # count_parent >= 2 * count_child - 1  <=>  count_child <= (count_parent + 1) // 2
        child_cap = (counts[umi] + 1) // 2
        if use_neighbours:
            for other in _neighbours(umi, alphabet, max_edits):
                other_rank = rank.get(other)
                if (other_rank is not None and other_rank > index
                        and other not in parent and counts[other] <= child_cap):
                    parent[other] = umi
        else:
            start = max(index + 1, bisect.bisect_left(negative_counts, -child_cap))
            for other in order[start:]:
                if other not in parent and _hamming(umi, other) <= max_edits:
                    parent[other] = umi
    return {umi: parent.get(umi, umi) for umi in order}


def umi_cluster_map(umi_counts: Mapping[str, int], max_edits: int = 1) -> Dict[str, str]:
    """Return `{umi: parent_umi}` for one group (B2C section 4.1).

    `umi_counts` maps each observed UMI to its read count (a positive
    integer). UMIs of unequal length raise `ValueError`. `max_edits` is
    `guide_assignment.max_umi_edits`; 0 switches the collapse off and every
    UMI is its own parent. The returned dict lists UMIs in rank order.
    """
    counts = _validated_counts(umi_counts)
    return _cluster(counts, _validated_max_edits(max_edits))


def collapse_group(umi_counts: Mapping[str, int],
                   max_edits: int = 1) -> Tuple[Dict[str, str], UmiCounts]:
    """Return `(cluster_map, UmiCounts)` for one group."""
    counts = _validated_counts(umi_counts)
    max_edits = _validated_max_edits(max_edits)
    cluster_map = _cluster(counts, max_edits)
    supported = {umi: reads for umi, reads in counts.items() if reads >= 2}
    umi_count_r2 = len(set(_cluster(supported, max_edits).values()))
    result = UmiCounts(
        umi_count=len(set(cluster_map.values())),
        umi_count_r2=umi_count_r2,
        umi_count_raw=len(counts),
        read_count=sum(counts.values()),
    )
    return cluster_map, result


def count_umis(umi_counts: Mapping[str, int], max_edits: int = 1) -> UmiCounts:
    """Return the four counts of one group; see the module docstring."""
    return collapse_group(umi_counts, max_edits)[1]
