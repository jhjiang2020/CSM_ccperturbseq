#!/usr/bin/env python3
"""Native cell-barcode decoder shared by the GEX and gRNA arms.

Implements DESIGN.md section 5.1 (`.agents/dev/native_gex_v3/DESIGN.md`):

* `RoundIndex` — the Levenshtein neighbourhood of one round's whitelist, built
  from the final whitelist (never filtered after building).
* `read_calibration_sample` — the only function that chooses calibration
  records — and `calibrate`, which turns the sample into perfect-triple counts
  and the acceptance threshold; `write_calibration` / `read_calibration` for
  `process/barcode_calibration.tsv.gz`.
* `ParityDecoder` (through `make_decoder`) — the default decoder. A read whose
  three barcodes are exact whitelist members is accepted; otherwise it is
  accepted only when exactly one combination of nearest whitelist barcodes was
  seen more often than the threshold in the calibration sample.
* `BarcodeReadDecoder` and `DecodeStats` — the gates, the decode call and the
  read statistics in one place, so both arms count reads the same way.

Barcodes are compared as read: no case folding, and a window of the wrong
length or with a character other than A, C, G, T never matches.

Run ``python scripts/barcode_decoder.py`` for a decode-throughput benchmark on
synthetic reads.
"""

from __future__ import annotations

import gzip
import itertools
import os
import zlib
from dataclasses import dataclass
from typing import Iterable, KeysView, Mapping, NamedTuple, Protocol, Sequence

# Fall back to the bare name (executed from inside scripts/) only when the
# sibling itself is what is missing; a sibling whose own import fails keeps its
# real error.
try:
    from scripts.fastq_inputs import open_fastq_records
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.fastq_inputs"):
        raise
    from fastq_inputs import open_fastq_records

ROUNDS = (1, 2, 3)
SUPPORTED_MAX_DISTANCES = (0, 1, 2)
CELL_FRACTION = 0.92  # cumulative share of perfect-triple reads that sets the threshold
MIN_THRESHOLD = 5
MIN_PERFECT_PERCENT = 1  # perfect-triple reads required among the sampled records
CALIBRATION_FORMAT = "csm-barcode-calibration v1"
CALIBRATION_COLUMNS = ("bc1", "bc2", "bc3", "count")
WINDOWS_USED = ("primary", "fallback_head", "short")
DECISION_STATUSES = ("exact", "corrected", "ambiguous", "below_threshold", "no_match")

_BASES = "ACGT"
_LOW_QUALITY = bytes(range(63))  # Phred+33 codes of Q29 and below
_EDIT_CLASSES = ("0", "1", "2", "NA")
_N_BYTE = ord("N")

Triple = tuple[str, str, str]


class BarcodeDecoderError(ValueError):
    """The decoder cannot be built or used with the given layout or profile."""


class CalibrationError(BarcodeDecoderError):
    """The calibration sample cannot support a decoding threshold."""


# ---------------------------------------------------------------------------
# Layout access
# ---------------------------------------------------------------------------

def _windows(structure) -> tuple[tuple[int, int], ...]:
    """0-based half-open spans of the UMI and of rounds 1, 2, 3."""
    spans = [structure.umi] + [structure.rounds[rnd] for rnd in ROUNDS]
    return tuple((int(start), int(end)) for start, end in spans)


def round_sequences(layout, rnd: int) -> tuple[str, ...]:
    """The decoding whitelist of one round, in layout order.

    These are the keys of ``layout.rounds[rnd].by_sequence``: the layout owns
    the final whitelist (including any restriction to declared wells), and the
    index and the calibration are always built from exactly this list.
    """
    sequences = tuple(layout.rounds[rnd].by_sequence)
    if not sequences:
        raise BarcodeDecoderError(
            f"round {rnd} of the barcode layout has no barcode to decode against; "
            f"check barcode_layout.round{rnd}"
        )
    return sequences


def extract_windows(barcode_read, structure):
    """Slice a barcode read into (umi, raw1, raw2, raw3) at the fixed offsets.

    Works on `str` and on `bytes`. A read shorter than the structure gives
    short or empty windows; nothing is padded.
    """
    (u0, u1), (a1, b1), (a2, b2), (a3, b3) = _windows(structure)
    return barcode_read[u0:u1], barcode_read[a1:b1], barcode_read[a2:b2], barcode_read[a3:b3]


# ---------------------------------------------------------------------------
# Neighbourhood index
# ---------------------------------------------------------------------------

class RoundIndex:
    """Levenshtein neighbourhood of one round's whitelist, up to distance 2.

    For barcodes and queries of one length, distance 1 is a substitution and
    distance 2 is either two substitutions or one deletion plus one insertion.
    The index enumerates those neighbourhoods once and files every query under
    its true distance to each whitelist barcode, so a lookup is one dictionary
    access. Queries are matched as given: lower case, ``N``, any other
    character and any other length have no neighbour.
    """

    __slots__ = ("sequences", "length", "max_distance", "_best", "_all")

    def __init__(
        self,
        sequences: tuple[str, ...],
        max_distance: int,
        best: dict[str, tuple[int, tuple[str, ...]]],
        neighbours: dict[str, tuple[tuple[str, int, bool], ...]],
    ):
        self.sequences = sequences
        self.length = len(sequences[0])
        self.max_distance = max_distance
        self._best = best
        self._all = neighbours

    @classmethod
    def build(cls, sequences: Sequence[str], max_distance: int) -> "RoundIndex":
        """Build the index of `sequences` for distances 0..`max_distance` (at most 2)."""
        if isinstance(max_distance, bool) or max_distance not in SUPPORTED_MAX_DISTANCES:
            raise BarcodeDecoderError(
                f"max_distance must be 0, 1 or 2; got {max_distance!r}"
            )
        whitelist = tuple(sequences)
        if not whitelist:
            raise BarcodeDecoderError("a round whitelist needs at least one barcode")
        if len(set(whitelist)) != len(whitelist):
            repeated = sorted({s for s in whitelist if whitelist.count(s) > 1})
            raise BarcodeDecoderError(
                "a round whitelist must not repeat a barcode: " + ", ".join(repeated[:5])
            )
        lengths = {len(sequence) for sequence in whitelist}
        if len(lengths) != 1 or 0 in lengths:
            raise BarcodeDecoderError(
                f"all barcodes of a round must have one non-zero length; got {sorted(lengths)}"
            )
        invalid = [s for s in whitelist if not isinstance(s, str) or set(s) - set(_BASES)]
        if invalid:
            raise BarcodeDecoderError(
                "whitelist barcodes must be upper-case A/C/G/T only: "
                + ", ".join(map(repr, invalid[:5]))
            )

        # query -> {whitelist barcode: [distance, reachable by substitutions alone]}
        found: dict[str, dict[str, list]] = {}

        def add(query: str, reference: str, distance: int, substitutions: bool) -> None:
            per_reference = found.setdefault(query, {})
            entry = per_reference.get(reference)
            if entry is None or distance < entry[0]:
                per_reference[reference] = [distance, substitutions]
            elif distance == entry[0] and substitutions:
                entry[1] = True

        length = lengths.pop()
        for reference in whitelist:
            add(reference, reference, 0, True)
            if max_distance >= 1:
                for position in range(length):
                    head, tail = reference[:position], reference[position + 1:]
                    for base in _BASES:
                        if base != reference[position]:
                            add(head + base + tail, reference, 1, True)
            if max_distance >= 2:
                for first in range(length):
                    for second in range(first + 1, length):
                        head = reference[:first]
                        middle = reference[first + 1:second]
                        tail = reference[second + 1:]
                        for first_base in _BASES:
                            if first_base == reference[first]:
                                continue
                            for second_base in _BASES:
                                if second_base != reference[second]:
                                    add(
                                        head + first_base + middle + second_base + tail,
                                        reference,
                                        2,
                                        True,
                                    )
                for deleted in range(length):
                    shortened = reference[:deleted] + reference[deleted + 1:]
                    for inserted in range(length):
                        head, tail = shortened[:inserted], shortened[inserted:]
                        for base in _BASES:
                            add(head + base + tail, reference, 2, False)

        rank = {sequence: position for position, sequence in enumerate(whitelist)}
        shared: dict[tuple, tuple] = {}  # equal tuples are stored once
        best: dict[str, tuple[int, tuple[str, ...]]] = {}
        neighbours: dict[str, tuple[tuple[str, int, bool], ...]] = {}
        for query, per_reference in found.items():
            ordered = tuple(
                sorted(
                    (
                        (reference, distance, substitutions)
                        for reference, (distance, substitutions) in per_reference.items()
                    ),
                    key=lambda item: (item[1], rank[item[0]]),
                )
            )
            ordered = tuple(shared.setdefault(item, item) for item in ordered)
            minimum = ordered[0][1]
            nearest = (minimum, tuple(item[0] for item in ordered if item[1] == minimum))
            neighbours[query] = shared.setdefault(ordered, ordered)
            best[query] = shared.setdefault(nearest, nearest)
        return cls(whitelist, max_distance, best, neighbours)

    def candidates(self, raw: str) -> tuple[int, tuple[str, ...]] | None:
        """Whitelist barcodes at the minimum distance from `raw`, or None.

        Returns ``(distance, sequences)`` with the sequences in whitelist
        order, or None when no barcode lies within `max_distance`.
        """
        return self._best.get(raw)

    def neighbours(self, raw: str) -> tuple[tuple[str, int, bool], ...]:
        """Every whitelist barcode within `max_distance` of `raw`.

        Each item is ``(sequence, Levenshtein distance, hamming_equal)``, where
        `hamming_equal` says that the Hamming distance equals the Levenshtein
        distance (the barcode is reachable by substitutions alone). Items are
        ordered by distance, then whitelist order; `candidates` is the
        minimum-distance subset.
        """
        return self._all.get(raw, ())

    def queries(self) -> KeysView[str]:
        """Every string that has at least one neighbour (the keys of the index)."""
        return self._best.keys()

    def nearest_table(self) -> Mapping[str, tuple[int, tuple[str, ...]]]:
        """The mapping behind `candidates` (read-only use), for hot loops."""
        return self._best


def layer_table_mismatches(
    index: RoundIndex,
    layers: Mapping,
    keep: Iterable[str],
    *,
    limit: int = 20,
) -> list[str]:
    """Compare a shipped layered neighbourhood table with a native index.

    `layers` maps a distance (int or decimal string) to ``{query: [whitelist
    sequences at exactly that distance]}``; `keep` is the set of whitelist
    sequences that survive the target filter. After dropping the other targets
    and the keys left empty, every key of layers 0..`index.max_distance` must
    get from the index the lowest layer that contains it and the same set of
    sequences, and the index must have no other key. Returns up to `limit`
    descriptions of differences; an empty list means the tables agree.
    """
    kept = set(keep)
    expected: dict[str, tuple[int, frozenset[str]]] = {}
    for distance in range(index.max_distance + 1):
        layer = layers.get(distance, layers.get(str(distance)))
        if layer is None:
            return [f"the table has no layer {distance}"]
        for query, targets in layer.items():
            remaining = frozenset(targets) & kept
            if remaining and query not in expected:
                expected[query] = (distance, remaining)
    problems: list[str] = []
    for query, (distance, targets) in expected.items():
        found = index.candidates(query)
        if found is None:
            problems.append(f"{query}: in layer {distance} of the table, absent from the index")
        elif found[0] != distance or frozenset(found[1]) != targets:
            problems.append(
                f"{query}: table layer {distance} {sorted(targets)}, "
                f"index distance {found[0]} {sorted(found[1])}"
            )
        if len(problems) >= limit:
            return problems
    for query in index.queries():
        if query not in expected:
            problems.append(f"{query}: in the index, absent from the table")
            if len(problems) >= limit:
                break
    return problems


# ---------------------------------------------------------------------------
# Calibration
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class CalibrationSample:
    """What `read_calibration_sample` saw in the calibration window.

    `triples` maps each raw triple ``(bc1, bc2, bc3)`` whose three windows are
    exact whitelist members to the number of sampled records carrying it.
    `round_exact` counts, per round, the sampled records whose window is an
    exact whitelist member; `round_q30` is, per round, the mean over sampled
    records of the fraction of window bases with Phred quality above 29.
    """

    triples: Mapping[Triple, int]
    window_used: str
    first_record: int
    n_sampled: int
    round_exact: tuple[int, int, int]
    round_q30: tuple[float, float, float]
    source: str


@dataclass(frozen=True)
class Calibration:
    """Perfect-triple counts of the calibration sample and the threshold.

    A corrected triple is accepted only when its count is strictly greater
    than `threshold`. `counts` is ordered by decreasing count.
    """

    counts: Mapping[Triple, int]
    threshold: int
    n_sampled: int
    n_perfect: int
    window_used: str
    first_record: int
    round_exact: tuple[int, int, int]
    round_q30: tuple[float, float, float]

    @property
    def short_input(self) -> bool:
        """True when the input had fewer records than the calibration asks for."""
        return self.window_used == "short"

    def perfect_fractions(self) -> tuple[float, float, float]:
        """Per round, the share of sampled records with an exact whitelist barcode."""
        return tuple(count / self.n_sampled for count in self.round_exact)

    def summary(self) -> dict:
        """The calibration block of the run definition (DESIGN.md section 6 item 8)."""
        return {
            "n_sampled": self.n_sampled,
            "n_perfect": self.n_perfect,
            "threshold": self.threshold,
            "window_used": self.window_used,
            "first_record": self.first_record,
            "short_input": self.short_input,
        }


class _SampleTally:
    """Running statistics of the records of one candidate calibration window."""

    __slots__ = ("spans", "whitelists", "n", "triples", "exact", "q30")

    def __init__(self, spans: Sequence[tuple[int, int]], whitelists: Sequence[frozenset]):
        self.spans = tuple(spans)
        self.whitelists = tuple(whitelists)
        self.n = 0
        self.triples: dict[tuple[bytes, bytes, bytes], int] = {}
        self.exact = [0, 0, 0]
        self.q30 = [0.0, 0.0, 0.0]

    def add(self, sequence: bytes, quality: bytes) -> None:
        self.n += 1
        raws = []
        all_exact = True
        for position, (start, end) in enumerate(self.spans):
            raw = sequence[start:end]
            raws.append(raw)
            if raw in self.whitelists[position]:
                self.exact[position] += 1
            else:
                all_exact = False
            window = quality[start:end]
            if window:
                self.q30[position] += len(window.translate(None, _LOW_QUALITY)) / len(window)
        if all_exact:
            triple = tuple(raws)
            self.triples[triple] = self.triples.get(triple, 0) + 1

    def sample(self, window_used: str, first_record: int, source: str) -> CalibrationSample:
        return CalibrationSample(
            triples={
                tuple(raw.decode("ascii") for raw in triple): count
                for triple, count in self.triples.items()
            },
            window_used=window_used,
            first_record=first_record,
            n_sampled=self.n,
            round_exact=tuple(self.exact),
            round_q30=tuple(total / self.n if self.n else 0.0 for total in self.q30),
            source=source,
        )


def read_calibration_sample(barcode_fastqs: Sequence[str], layout, profile) -> CalibrationSample:
    """Read the calibration sample of one library. The only chooser of records.

    `barcode_fastqs` are the barcode-read files of the resolved FASTQ pairs in
    order; only the first one is opened. The window is the
    `profile.calibration_n_records` consecutive records starting at 0-based
    record `profile.calibration_first_record`. If the file ends before the
    window is full and `profile.calibration_fallback_head` is set, the partial
    window is discarded and the first `calibration_n_records` records of the
    same file are used (``fallback_head``); if the file is shorter than that
    too, every record of it is used (``short``). Without the fallback a short
    window is used as it is (``short``).

    Every sampled record counts in `n_sampled`, whatever its length and
    whether or not it contains ``N``; it contributes a triple only when its
    three barcode windows are all exact whitelist members.
    """
    if not barcode_fastqs:
        raise BarcodeDecoderError("read_calibration_sample needs at least one barcode FASTQ")
    source = str(barcode_fastqs[0])
    arm = getattr(profile, "arm", "?")
    first = profile.calibration_first_record
    wanted = profile.calibration_n_records
    for key, value, minimum in (
        ("calibration_first_record", first, 0),
        ("calibration_n_records", wanted, 1),
    ):
        if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
            raise BarcodeDecoderError(
                f"barcode_decoding.{arm}: {key} must be an integer of at least "
                f"{minimum}; got {value!r}"
            )
    spans = _windows(layout.read_structure)[1:]
    whitelists = [
        frozenset(sequence.encode("ascii") for sequence in round_sequences(layout, rnd))
        for rnd in ROUNDS
    ]
    primary = _SampleTally(spans, whitelists)
    use_head = bool(profile.calibration_fallback_head) and first > 0
    head = _SampleTally(spans, whitelists) if use_head else None
    stop = first + wanted
    index = 0
    records = open_fastq_records(source, binary=True)
    try:
        for _header, sequence, quality in records:
            if head is not None and index < wanted:
                head.add(sequence, quality)
            if index >= first:
                primary.add(sequence, quality)
            index += 1
            if index == stop:
                break
    finally:
        records.close()
    if primary.n == wanted:
        return primary.sample("primary", first, source)
    if head is not None:
        return head.sample("fallback_head" if head.n == wanted else "short", 0, source)
    return primary.sample("short", first, source)


def calibration_threshold(counts: Iterable[int]) -> int:
    """Acceptance threshold from the perfect-triple counts.

    With the counts in decreasing order ``c[0] >= c[1] >= ...``, total ``T``
    and partial sums ``S[k]``, take the smallest ``k`` that minimises
    ``abs(S[k] / T - 0.92)`` in double arithmetic; the threshold is
    ``max(5, c[k])``. The chosen rank is the one closest to 0.92, which may
    lie below it.
    """
    ordered = sorted((int(count) for count in counts), reverse=True)
    total = sum(ordered)
    if not ordered or ordered[-1] <= 0:
        raise CalibrationError("the calibration threshold needs positive triple counts")
    best_difference = None
    chosen = ordered[0]
    running = 0
    for count in ordered:
        running += count
        difference = abs(running / total - CELL_FRACTION)
        if best_difference is None or difference < best_difference:
            best_difference = difference
            chosen = count
    return max(MIN_THRESHOLD, chosen)


def calibrate(sample: CalibrationSample, layout, profile) -> Calibration:
    """Turn a calibration sample into counts and the acceptance threshold.

    Raises `CalibrationError` when the sample is empty or when fewer than 1 %
    of the sampled records carry three exact whitelist barcodes: the layout
    then does not describe the reads, and a threshold would be meaningless.
    """
    library = getattr(layout, "library", "?")
    arm = getattr(profile, "arm", "?")
    structure = getattr(layout.read_structure, "name", "custom")
    described = (
        f"library {library!r}, arm {arm}, read structure {structure!r}, "
        f"whitelist identity {getattr(layout, 'whitelist_identity', 'n/a')}"
    )
    if sample.n_sampled <= 0:
        raise CalibrationError(
            f"calibration of {described}: no record could be sampled from "
            f"{sample.source}; the barcode FASTQ is empty or shorter than the "
            f"calibration window (barcode_decoding.{arm}.calibration)"
        )
    n_perfect = sum(sample.triples.values())
    if n_perfect * 100 < sample.n_sampled * MIN_PERFECT_PERCENT:
        fractions = ", ".join(
            f"round {rnd} {count / sample.n_sampled:.4f}"
            for rnd, count in zip(ROUNDS, sample.round_exact)
        )
        raise CalibrationError(
            f"calibration of {described}: only {n_perfect} of {sample.n_sampled} "
            f"sampled barcode reads ({100 * n_perfect / sample.n_sampled:.3f} %) carry "
            f"three exact whitelist barcodes; at least {MIN_PERFECT_PERCENT} % is "
            f"required. Exact fraction per round: {fractions}. The barcode layout does "
            "not describe these reads: check barcode_layout.read_structure, the sets "
            "declared for each round and which read is the barcode read "
            f"(sampled file: {sample.source}). `python scripts/barcode_detect.py "
            "--suggest` proposes a layout from the reads."
        )
    counts = dict(sorted(sample.triples.items(), key=lambda item: (-item[1], item[0])))
    return Calibration(
        counts=counts,
        threshold=calibration_threshold(counts.values()),
        n_sampled=sample.n_sampled,
        n_perfect=n_perfect,
        window_used=sample.window_used,
        first_record=sample.first_record,
        round_exact=tuple(sample.round_exact),
        round_q30=tuple(sample.round_q30),
    )


def write_calibration(cal: Calibration, path: str) -> str:
    """Write `process/barcode_calibration.tsv.gz` atomically; return the path.

    Layout: ``#`` comment lines with the calibration summary, the column line
    ``bc1 bc2 bc3 count`` (tab-separated), then one row per perfect triple in
    decreasing count. The bytes depend only on the calibration. Read it back
    with `read_calibration`, or with ``pandas.read_csv(path, sep="\\t",
    comment="#")``.
    """
    path = os.fspath(path)
    lines = [
        f"# {CALIBRATION_FORMAT}",
        f"# n_sampled={cal.n_sampled}",
        f"# n_perfect={cal.n_perfect}",
        f"# threshold={cal.threshold}",
        f"# window_used={cal.window_used}",
        f"# first_record={cal.first_record}",
        f"# short_input={'true' if cal.short_input else 'false'}",
        "# round_exact=" + ",".join(str(count) for count in cal.round_exact),
        "# round_q30=" + ",".join(repr(float(value)) for value in cal.round_q30),
        "\t".join(CALIBRATION_COLUMNS),
    ]
    lines.extend(f"{bc1}\t{bc2}\t{bc3}\t{count}" for (bc1, bc2, bc3), count in cal.counts.items())
    payload = ("\n".join(lines) + "\n").encode("ascii")
    temporary = f"{path}.tmp.{os.getpid()}"
    try:
        with open(temporary, "wb") as raw:
            with gzip.GzipFile(filename="", fileobj=raw, mode="wb", compresslevel=6, mtime=0) as packed:
                packed.write(payload)
            raw.flush()
            os.fsync(raw.fileno())
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
    return path


def read_calibration(path: str) -> Calibration:
    """Read a calibration written by `write_calibration`."""
    path = os.fspath(path)
    try:
        with gzip.open(path, "rt", encoding="ascii", newline="") as handle:
            lines = handle.read().splitlines()
    except (gzip.BadGzipFile, EOFError, zlib.error, UnicodeDecodeError) as error:
        raise CalibrationError(
            f"{path}: not a readable gzip text table ({error}); the file is damaged, "
            "re-run the preprocess stage"
        ) from error
    if not lines or lines[0] != f"# {CALIBRATION_FORMAT}":
        raise CalibrationError(
            f"{path}: not a barcode calibration table (first line must be "
            f"'# {CALIBRATION_FORMAT}'); re-run the preprocess stage"
        )
    summary: dict[str, str] = {}
    counts: dict[Triple, int] = {}
    columns_seen = False
    for number, line in enumerate(lines[1:], start=2):
        if line.startswith("#"):
            key, _separator, value = line[1:].strip().partition("=")
            summary[key] = value
        elif not columns_seen:
            if tuple(line.split("\t")) != CALIBRATION_COLUMNS:
                raise CalibrationError(
                    f"{path}: line {number} must name the columns "
                    f"{', '.join(CALIBRATION_COLUMNS)}; the file is damaged, "
                    "re-run the preprocess stage"
                )
            columns_seen = True
        elif line:
            fields = line.split("\t")
            if (
                len(fields) != 4
                or not fields[3].isdigit()
                or (fields[0], fields[1], fields[2]) in counts
            ):
                raise CalibrationError(
                    f"{path}: line {number} is malformed or repeated; the file is "
                    "damaged, re-run the preprocess stage"
                )
            counts[(fields[0], fields[1], fields[2])] = int(fields[3])
    try:
        cal = Calibration(
            counts=counts,
            threshold=int(summary["threshold"]),
            n_sampled=int(summary["n_sampled"]),
            n_perfect=int(summary["n_perfect"]),
            window_used=summary["window_used"],
            first_record=int(summary["first_record"]),
            round_exact=tuple(int(value) for value in summary["round_exact"].split(",")),
            round_q30=tuple(float(value) for value in summary["round_q30"].split(",")),
        )
    except (KeyError, ValueError) as error:
        raise CalibrationError(
            f"{path}: calibration summary is incomplete or malformed ({error!r}); the "
            "file is damaged, re-run the preprocess stage"
        ) from error
    if (
        cal.window_used not in WINDOWS_USED
        or cal.n_perfect != sum(counts.values())
        or len(cal.round_exact) != 3
        or len(cal.round_q30) != 3
    ):
        raise CalibrationError(
            f"{path}: calibration summary does not agree with the table; the file is "
            "damaged, re-run the preprocess stage"
        )
    return cal


# ---------------------------------------------------------------------------
# Decoding
# ---------------------------------------------------------------------------

class Decision(NamedTuple):
    """Outcome of decoding one barcode triple.

    `sequences` holds the whitelist barcodes of rounds 1, 2, 3 when the read is
    accepted (``exact`` or ``corrected``), else None. `distances` holds the
    minimum distance per round, None for a round without a candidate.
    `posterior` is filled by the quality-aware decoder only.
    """

    status: str
    sequences: Triple | None
    distances: tuple[int | None, int | None, int | None]
    posterior: float | None


class Decoder(Protocol):
    """What `make_decoder` returns."""

    def decode(
        self, raw1: str, raw2: str, raw3: str, quals: tuple[str, str, str] | None = None
    ) -> Decision:
        ...


_EXACT_DISTANCES = (0, 0, 0)


class ParityDecoder:
    """Decoder that reproduces the accept/reject decisions of Parse 1.6.4.

    Per round the candidates are the whitelist barcodes at the minimum
    distance. All three at distance 0: accepted. Otherwise the read is accepted
    only when exactly one combination of candidates has a calibration count
    strictly greater than the threshold.
    """

    mode = "parity"
    needs_qualities = False

    def __init__(
        self,
        indexes: Mapping[int, RoundIndex],
        counts: Mapping[Triple, int],
        threshold: int,
    ):
        self.indexes = {rnd: indexes[rnd] for rnd in ROUNDS}
        self.counts = counts
        self.threshold = int(threshold)
        self._supported = frozenset(
            triple for triple, count in counts.items() if count > self.threshold
        )
        self._tables = tuple(self.indexes[rnd].nearest_table() for rnd in ROUNDS)
        self._byte_tables = tuple(
            {query.encode("ascii"): nearest for query, nearest in table.items()}
            for table in self._tables
        )

    def decode(
        self, raw1: str, raw2: str, raw3: str, quals: tuple[str, str, str] | None = None
    ) -> Decision:
        """Decode three raw barcode windows given as `str` (`quals` is unused)."""
        table1, table2, table3 = self._tables
        return self._joint(table1.get(raw1), table2.get(raw2), table3.get(raw3))

    def decode_bytes(
        self, raw1: bytes, raw2: bytes, raw3: bytes, quals: tuple | None = None
    ) -> Decision:
        """As `decode`, for windows given as `bytes`; the decision holds `str`."""
        table1, table2, table3 = self._byte_tables
        return self._joint(table1.get(raw1), table2.get(raw2), table3.get(raw3))

    def _joint(self, found1, found2, found3) -> Decision:
        if found1 is None or found2 is None or found3 is None:
            return Decision(
                "no_match",
                None,
                (
                    None if found1 is None else found1[0],
                    None if found2 is None else found2[0],
                    None if found3 is None else found3[0],
                ),
                None,
            )
        distance1, nearest1 = found1
        distance2, nearest2 = found2
        distance3, nearest3 = found3
        if not (distance1 or distance2 or distance3):
            return Decision(
                "exact", (nearest1[0], nearest2[0], nearest3[0]), _EXACT_DISTANCES, None
            )
        distances = (distance1, distance2, distance3)
        supported = self._supported
        accepted = None
        for triple in itertools.product(nearest1, nearest2, nearest3):
            if triple in supported:
                if accepted is not None:
                    return Decision("ambiguous", None, distances, None)
                accepted = triple
        if accepted is None:
            return Decision("below_threshold", None, distances, None)
        return Decision("corrected", accepted, distances, None)


def _import_quality_module():
    try:
        import scripts.barcode_decoder_quality as module
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.barcode_decoder_quality"):
            raise
        import barcode_decoder_quality as module
    return module


def make_decoder(layout, calibration: Calibration, profile) -> Decoder:
    """Build the decoder of one library and arm.

    ``profile.mode == "parity"`` returns a `ParityDecoder`. ``"quality"``
    imports `scripts/barcode_decoder_quality.py` on demand and returns
    ``QualityDecoder(layout, calibration, profile, parity_decoder)``; the
    parity decoder passed along carries the round indexes (`.indexes`), the
    calibration counts and the threshold.
    """
    arm = getattr(profile, "arm", "?")
    mode = profile.mode
    if mode not in ("parity", "quality"):
        raise BarcodeDecoderError(
            f"config key barcode_decoding.{arm}.mode must be 'parity' or 'quality'; "
            f"got {mode!r}"
        )
    max_distance = profile.max_distance
    if isinstance(max_distance, bool) or max_distance not in SUPPORTED_MAX_DISTANCES:
        raise BarcodeDecoderError(
            f"barcode_decoding.{arm}.max_distance must be 0, 1 or 2; got {max_distance!r}"
        )
    spans = _windows(layout.read_structure)[1:]
    indexes = {}
    for rnd, (start, end) in zip(ROUNDS, spans):
        index = RoundIndex.build(round_sequences(layout, rnd), max_distance)
        if index.length != end - start:
            raise BarcodeDecoderError(
                f"round {rnd}: the read structure window [{start}, {end}) is "
                f"{end - start} nt but the barcodes of barcode_layout.round{rnd} are "
                f"{index.length} nt"
            )
        indexes[rnd] = index
    parity = ParityDecoder(indexes, calibration.counts, calibration.threshold)
    if mode == "parity":
        return parity
    try:
        module = _import_quality_module()
    except ImportError as error:
        raise BarcodeDecoderError(
            f"config key barcode_decoding.{arm}.mode is 'quality' but "
            "scripts/barcode_decoder_quality.py cannot be imported "
            f"({error}); restore that module or set barcode_decoding.{arm}.mode "
            "to 'parity'"
        ) from error
    return module.QualityDecoder(layout, calibration, profile, parity)


# ---------------------------------------------------------------------------
# Read statistics and the per-read entry point
# ---------------------------------------------------------------------------

class DecodeStats:
    """Read counters with the statistics semantics of DESIGN.md section 5.1.

    Every read is counted once in `number_of_reads` and in exactly one of
    `reads_too_short`, `reads_ambig_bc` and ``bc_edit_dist_{0,1,2,NA}``.
    ``bc_edit_dist_k`` counts reads that passed the gates and have a candidate
    in every round, by the largest per-round distance, **before** the joint
    rule; ``bc_edit_dist_NA`` counts reads with a round without candidate.

    `reads_barcode_read_truncated` is an additional counter outside that
    partition: reads that passed both gates (length, then ``N``) and whose
    barcode read is shorter than the declared length of the read structure,
    whatever the decode outcome. Whether it is a subset of ``bc_edit_dist_NA``
    depends on the structure. When the declared length is the end of the last
    barcode window (the ``v3`` and ``v2`` presets), a truncated read lacks part
    of a window, a window of another length has no candidate, and the read is
    ``no_match``: the counter is then a subset of ``bc_edit_dist_NA``. When an
    explicit structure extends past its last barcode window (a trailing linker
    or UMI), a truncated read can keep all three windows and decode in any
    class, so the counter is not a subset of ``bc_edit_dist_NA`` and may exceed
    it. `BarcodeReadDecoder` maintains it; `add_exact` never touches it.

    Counters of different workers are combined with `merge`.
    """

    __slots__ = (
        "number_of_reads",
        "reads_too_short",
        "reads_ambig_bc",
        "reads_barcode_read_truncated",
        "_status",
        "_edit",
        "_round",
    )

    def __init__(self) -> None:
        self.number_of_reads = 0
        self.reads_too_short = 0
        self.reads_ambig_bc = 0
        self.reads_barcode_read_truncated = 0
        self._status = dict.fromkeys(DECISION_STATUSES, 0)
        self._edit = [0, 0, 0, 0]  # largest per-round distance 0, 1, 2; no match
        self._round = {rnd: [0, 0, 0, 0] for rnd in ROUNDS}

    def add_too_short(self, n: int = 1) -> None:
        """Count reads that failed a length gate."""
        self.number_of_reads += n
        self.reads_too_short += n

    def add_ambig(self, n: int = 1) -> None:
        """Count reads with ``N`` in the UMI or a barcode window."""
        self.number_of_reads += n
        self.reads_ambig_bc += n

    def add_exact(self, n: int = 1) -> None:
        """Count reads whose three barcodes are exact (bulk form of `add_decision`)."""
        self.number_of_reads += n
        self._status["exact"] += n
        self._edit[0] += n
        per_round = self._round
        per_round[1][0] += n
        per_round[2][0] += n
        per_round[3][0] += n

    def add_decision(self, decision: Decision, *, truncated: bool = False) -> None:
        """Count one read that passed the gates and was decoded.

        `truncated` marks a barcode read shorter than the declared length of
        the read structure and adds it to `reads_barcode_read_truncated`.
        `BarcodeReadDecoder` does not pass it: it counts truncated reads itself,
        for every decode outcome including ``exact``.
        """
        self.number_of_reads += 1
        self._status[decision.status] += 1
        largest = 0
        for rnd, distance in zip(ROUNDS, decision.distances):
            if distance is None:
                self._round[rnd][3] += 1
                largest = 3
            else:
                self._round[rnd][distance] += 1
                if distance > largest:
                    largest = distance
        self._edit[largest] += 1
        if truncated:
            self.reads_barcode_read_truncated += 1

    @property
    def reads_decoded(self) -> int:
        """Reads the decoder accepted (exact plus corrected)."""
        return self._status["exact"] + self._status["corrected"]

    def counts(self) -> dict[str, int]:
        """The counters as statistic rows; every key is always present."""
        rows = {
            "number_of_reads": self.number_of_reads,
            "reads_too_short": self.reads_too_short,
            "reads_ambig_bc": self.reads_ambig_bc,
        }
        for label, count in zip(_EDIT_CLASSES, self._edit):
            rows[f"bc_edit_dist_{label}"] = count
        rows["reads_bc_exact"] = self._status["exact"]
        rows["reads_bc_corrected"] = self._status["corrected"]
        rows["reads_bc_no_match"] = self._status["no_match"]
        rows["reads_bc_ambiguous"] = self._status["ambiguous"]
        rows["reads_bc_below_threshold"] = self._status["below_threshold"]
        rows["reads_barcode_read_truncated"] = self.reads_barcode_read_truncated
        return rows

    def per_round(self) -> dict[int, dict[str, int]]:
        """Per round, reads that passed the gates by distance class (0, 1, 2, NA)."""
        return {rnd: dict(zip(_EDIT_CLASSES, counts)) for rnd, counts in self._round.items()}

    def to_dict(self) -> dict:
        """JSON-serialisable form, accepted by `from_dict`."""
        return {
            "counts": self.counts(),
            "per_round": {str(rnd): classes for rnd, classes in self.per_round().items()},
        }

    @classmethod
    def from_dict(cls, payload: Mapping) -> "DecodeStats":
        """Rebuild counters from `to_dict` output."""
        stats = cls()
        rows = payload["counts"]
        stats.number_of_reads = int(rows["number_of_reads"])
        stats.reads_too_short = int(rows["reads_too_short"])
        stats.reads_ambig_bc = int(rows["reads_ambig_bc"])
        stats.reads_barcode_read_truncated = int(rows["reads_barcode_read_truncated"])
        stats._edit = [int(rows[f"bc_edit_dist_{label}"]) for label in _EDIT_CLASSES]
        for status in DECISION_STATUSES:
            stats._status[status] = int(rows[f"reads_bc_{status}"])
        for rnd in ROUNDS:
            classes = payload["per_round"][str(rnd)]
            stats._round[rnd] = [int(classes[label]) for label in _EDIT_CLASSES]
        stats.check_identity()
        return stats

    def merge(self, other: "DecodeStats") -> None:
        """Add the counters of `other` to this object."""
        self.number_of_reads += other.number_of_reads
        self.reads_too_short += other.reads_too_short
        self.reads_ambig_bc += other.reads_ambig_bc
        self.reads_barcode_read_truncated += other.reads_barcode_read_truncated
        for status, count in other._status.items():
            self._status[status] += count
        self._edit = [mine + theirs for mine, theirs in zip(self._edit, other._edit)]
        for rnd in ROUNDS:
            self._round[rnd] = [
                mine + theirs for mine, theirs in zip(self._round[rnd], other._round[rnd])
            ]

    def check_identity(self) -> None:
        """Raise when the counters break the accounting identities."""
        decoded = sum(self._edit)
        status = self._status
        problems = []
        if self.number_of_reads != self.reads_too_short + self.reads_ambig_bc + decoded:
            problems.append(
                "number_of_reads != reads_too_short + reads_ambig_bc + bc_edit_dist_{NA,0,1,2}"
            )
        if self._edit[3] != status["no_match"] or decoded != sum(status.values()):
            problems.append("bc_edit_dist classes disagree with the decision statuses")
        if any(sum(counts) != decoded for counts in self._round.values()):
            problems.append("per-round classes do not sum to the decoded reads")
        if self._edit[0] != status["exact"]:
            problems.append("bc_edit_dist_0 != exact reads")
        if problems:
            raise BarcodeDecoderError(
                "decode statistics are inconsistent: " + "; ".join(problems)
            )


class ReadResult(NamedTuple):
    """Outcome of one read pair at the barcode stage.

    `status` is ``too_short``, ``ambig`` or a `Decision.status`. `umi` is the
    raw UMI window (None when too short); `decision` is None for the two gate
    outcomes.
    """

    status: str
    umi: object
    decision: Decision | None


class BarcodeReadDecoder:
    """Gates, window extraction, decoding and statistics for one read pair.

    Order (DESIGN.md section 5.1): (1) a cDNA read shorter than
    `profile.min_cdna_length` or a barcode read shorter than
    `profile.min_barcode_read_length` is ``too_short``; (2) ``N`` in the part
    of the UMI and of the three windows that exists is ``ambig``; (3) decode.
    Every call updates `stats`. A read that passes both gates and whose barcode
    read is shorter than ``layout.read_structure.length`` is also counted in
    `stats.reads_barcode_read_truncated`, whatever its decode outcome (see
    `DecodeStats` for how that counter relates to ``bc_edit_dist_NA``).
    """

    def __init__(self, layout, decoder: Decoder, profile, stats: DecodeStats | None = None):
        self.stats = stats if stats is not None else DecodeStats()
        self.decoder = decoder
        structure = layout.read_structure
        self._spans = _windows(structure)
        self._structure_length = int(structure.length)
        self._min_cdna = int(profile.min_cdna_length)
        self._min_barcode = int(profile.min_barcode_read_length)
        self._needs_qualities = bool(
            getattr(decoder, "needs_qualities", profile.mode == "quality")
        )
        self._decode_bytes = getattr(decoder, "decode_bytes", None)
        self._arm = getattr(profile, "arm", "?")

    def decode_read(
        self, cdna_length: int, barcode_read: str, barcode_quality: str | None = None
    ) -> ReadResult:
        """Classify one pair from the cDNA read length and the barcode read (`str`)."""
        return self._run(cdna_length, barcode_read, barcode_quality, "N", self.decoder.decode)

    def decode_read_bytes(
        self, cdna_length: int, barcode_read: bytes, barcode_quality: bytes | None = None
    ) -> ReadResult:
        """As `decode_read` for a barcode read given as `bytes`; the UMI stays `bytes`."""
        decode = self._decode_bytes if self._decode_bytes is not None else self._decode_as_text
        return self._run(cdna_length, barcode_read, barcode_quality, _N_BYTE, decode)

    def _decode_as_text(self, raw1: bytes, raw2: bytes, raw3: bytes, quals=None) -> Decision:
        if quals is not None:
            quals = tuple(window.decode("latin-1") for window in quals)
        return self.decoder.decode(
            raw1.decode("latin-1"), raw2.decode("latin-1"), raw3.decode("latin-1"), quals
        )

    def _run(self, cdna_length, barcode_read, barcode_quality, ambiguous, decode) -> ReadResult:
        stats = self.stats
        read_length = len(barcode_read)
        if cdna_length < self._min_cdna or read_length < self._min_barcode:
            stats.add_too_short()
            return ReadResult("too_short", None, None)
        (u0, u1), (a1, b1), (a2, b2), (a3, b3) = self._spans
        umi = barcode_read[u0:u1]
        raw1 = barcode_read[a1:b1]
        raw2 = barcode_read[a2:b2]
        raw3 = barcode_read[a3:b3]
        if ambiguous in umi or ambiguous in raw1 or ambiguous in raw2 or ambiguous in raw3:
            stats.add_ambig()
            return ReadResult("ambig", umi, None)
        if self._needs_qualities:
            if barcode_quality is None:
                raise BarcodeDecoderError(
                    f"config key barcode_decoding.{self._arm}.mode is 'quality', which "
                    "needs the quality string of the barcode read; the caller passed "
                    "none (pass the R2 quality or set "
                    f"barcode_decoding.{self._arm}.mode to 'parity')"
                )
            quals = (barcode_quality[a1:b1], barcode_quality[a2:b2], barcode_quality[a3:b3])
            decision = decode(raw1, raw2, raw3, quals)
        else:
            decision = decode(raw1, raw2, raw3)
        if decision.status == "exact":
            stats.add_exact()
        else:
            stats.add_decision(decision)
        if read_length < self._structure_length:
            # Every outcome: an explicit structure may extend past its last
            # barcode window, and such a read can still decode exactly.
            stats.reads_barcode_read_truncated += 1
        return ReadResult(decision.status, umi, decision)


# ---------------------------------------------------------------------------
# Micro-benchmark
# ---------------------------------------------------------------------------

def benchmark(n_reads: int = 200_000, seed: int = 1, repeats: int = 3) -> dict[str, float]:
    """Measure decode throughput (reads per second) on synthetic v3-like reads.

    Three synthetic rounds of 96 barcodes each (pairwise Hamming distance at
    least 3), exact reads and reads with one substituted base in one round.
    Returns the best of `repeats` timings per case.
    """
    import random
    import time
    from types import SimpleNamespace

    rng = random.Random(seed)

    def whitelist() -> list[str]:
        chosen: list[str] = []
        while len(chosen) < 96:
            candidate = "".join(rng.choice(_BASES) for _ in range(8))
            if all(sum(x != y for x, y in zip(candidate, other)) >= 3 for other in chosen):
                chosen.append(candidate)
        return chosen

    sets = {rnd: whitelist() for rnd in ROUNDS}
    layout = SimpleNamespace(
        library="benchmark",
        restrict_to_declared_wells=False,
        read_structure=SimpleNamespace(
            name="v3", length=58, umi=(0, 10), rounds={1: (50, 58), 2: (30, 38), 3: (10, 18)}
        ),
        rounds={rnd: SimpleNamespace(by_sequence=dict.fromkeys(sets[rnd])) for rnd in ROUNDS},
    )
    profile = SimpleNamespace(
        arm="gex", mode="parity", max_distance=2, min_cdna_length=45, min_barcode_read_length=58
    )
    cells = [tuple(rng.choice(sets[rnd]) for rnd in ROUNDS) for _ in range(2000)]
    counts = {cell: 50 for cell in cells}
    decoder = ParityDecoder(
        {rnd: RoundIndex.build(sets[rnd], 2) for rnd in ROUNDS}, counts, MIN_THRESHOLD
    )

    def mutate(barcode: str) -> str:
        position = rng.randrange(len(barcode))
        base = rng.choice([b for b in _BASES if b != barcode[position]])
        return barcode[:position] + base + barcode[position + 1:]

    def read_of(triple: Triple) -> str:
        umi = "".join(rng.choice(_BASES) for _ in range(10))
        return umi + triple[2] + "ATGAGGGGTCAG" + triple[1] + "TCCAACCACCTC" + triple[0]

    exact_triples = [rng.choice(cells) for _ in range(n_reads)]
    inexact_triples = []
    for triple in exact_triples:
        changed = list(triple)
        rnd = rng.randrange(3)
        changed[rnd] = mutate(changed[rnd])
        inexact_triples.append(tuple(changed))
    cases = {"exact": exact_triples, "one_substitution": inexact_triples}
    results: dict[str, float] = {}

    def best_rate(function, items) -> float:
        best = 0.0
        for _ in range(repeats):
            started = time.perf_counter()
            for item in items:
                function(item)
            best = max(best, len(items) / (time.perf_counter() - started))
        return best

    for name, triples in cases.items():
        byte_triples = [tuple(part.encode() for part in triple) for triple in triples]
        reads = [read_of(triple) for triple in triples]
        byte_reads = [read.encode() for read in reads]
        reader = BarcodeReadDecoder(layout, decoder, profile)
        results[f"{name}.decode"] = best_rate(lambda t: decoder.decode(t[0], t[1], t[2]), triples)
        results[f"{name}.decode_bytes"] = best_rate(
            lambda t: decoder.decode_bytes(t[0], t[1], t[2]), byte_triples
        )
        results[f"{name}.decode_read"] = best_rate(lambda r: reader.decode_read(100, r), reads)
        results[f"{name}.decode_read_bytes"] = best_rate(
            lambda r: reader.decode_read_bytes(100, r), byte_reads
        )
        reader.stats.check_identity()
    return results


def _main() -> None:
    import argparse

    parser = argparse.ArgumentParser(
        description="Decode-throughput benchmark of the parity decoder on synthetic reads."
    )
    parser.add_argument("--reads", type=int, default=200_000, help="reads per case")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--repeats", type=int, default=3)
    arguments = parser.parse_args()
    for name, rate in benchmark(arguments.reads, arguments.seed, arguments.repeats).items():
        print(f"{name}\t{rate:,.0f} reads/s")


if __name__ == "__main__":
    _main()
