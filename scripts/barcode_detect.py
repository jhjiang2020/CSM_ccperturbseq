#!/usr/bin/env python3
"""Auto-detection and error-proofing of the barcode layout (DESIGN.md section 8).

Two families of checks:

* **A checks** (``run_detection``) read a small sample of the FASTQ pairs of one
  library and arm before any processing and test the declared layout against
  the reads: pairing and integrity (A1, with the per-lane Round-1 occupancy
  correlation A1b), read roles and structure (A2, A3, A3b), declared sets and
  undeclared barcodes (A4, A4b), well occupancy (A5, which exempts the
  Round-1 wells declared in ``libraries[].excluded_round1_wells``, B2C section
  3.5), whitelist geometry (A6), orientation (A7), cross-arm identity and
  concordance for the gRNA arm (A8, A8b) and arm identity (A9). For the gRNA
  arm the guide-layout checks A10-A15 (``scripts/guide_layout.py``) run on the
  same sample; a GEX library whose guide reads Step 1c takes gets a
  ``not checked (Step 1c)`` row.
* **B assertions** are pure functions over statistics that the processing
  steps call after their run: B1 valid-barcode fraction and B2 off-layout reads
  (``post_run_assertions``), B3 cell calling (``check_cell_calls``), B4 arm
  overlap on barcodes with a detected guide (``check_arm_overlap``,
  ``check_distinct_inputs``, ``check_calibration_overlap``), B5 stale outputs
  (``check_stale_output``) and B6 alignment (``check_alignment``).

Every threshold is an ``auto_detect`` key of ``pipeline_config.AUTO_DETECT_SPEC``.

Command line::

    python scripts/barcode_detect.py --config C --library L --arm gex|grna [--suggest]
        [--out-dir DIR] [--write-baseline --stats FILE]

Exit status: 0 = no blocking finding; 1 = a blocking finding; 2 = the config,
the FASTQ inputs or the arguments are invalid.
"""

from __future__ import annotations

import argparse
import collections
import csv
import dataclasses
import json
import math
import os
import re
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import numpy as np
import yaml

try:
    import scripts.pipeline_config as pipeline_config
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.pipeline_config"):
        raise
    import pipeline_config
try:
    import scripts.barcode_layout as barcode_layout
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_layout"):
        raise
    import barcode_layout
try:
    import scripts.barcode_sets as barcode_sets
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_sets"):
        raise
    import barcode_sets
try:
    import scripts.fastq_inputs as fastq_inputs
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.fastq_inputs"):
        raise
    import fastq_inputs
try:
    import scripts.barcode_decoder as barcode_decoder
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_decoder"):
        raise
    import barcode_decoder

REPORT_SCHEMA = 1
ROUNDS = (1, 2, 3)

STATUS_OK = "ok"
STATUS_WARN = "warn"
STATUS_ERROR = "error"
STATUS_INSUFFICIENT = "insufficient"
STATUS_SKIPPED = "skipped"  # not evaluated (inputs absent); never blocks
STATUSES = (STATUS_OK, STATUS_WARN, STATUS_ERROR, STATUS_INSUFFICIENT, STATUS_SKIPPED)

LEVEL_OCCUPIED = "occupied"
LEVEL_LOW = "low"
LEVEL_EMPTY = "empty"

# A2/A3: the first 10 nt of the BC3-BC2 linker, within 1 mismatch.
LINKER_PREFIX_LENGTH = 10
LINKER_MAX_MISMATCHES = 1
MAX_SHIFT = 4

# A9: the gRNA template-switching oligo (grna_structure.fixed_seq_1) at the
# dedicated gRNA arm's offset (N7 random prefix). Offset, tolerance and edit
# limit are the auto_detect keys grna_tso_offset (7),
# grna_tso_offset_tolerance (1) and grna_tso_max_edit (3).
SPLIT_TSO = "AAGCAGTGGTATCAACGCAGAGTGAATGGG"
A9_MAX_READS = 20_000

# A1b reads auto_detect.lane_noise_factor (2.0: a lane whose Round-1 well
# distribution is within this factor of the total-variation distance expected
# from read sampling alone matches pair 0) and auto_detect.lane_min_dispersion
# (3.0: the correlation with pair 0 is trusted only when pair 0's Round-1 well
# counts are over-dispersed, variance / mean at least this; on an evenly
# loaded plate the correlation is noise and could pass a wrong lane by chance).
# B3 reads auto_detect.cells_per_well_gross_factor (3.0): a sample's called
# cells per Round-1 well against the median over its sublibrary's samples.


def _spec_default(name: str) -> Any:
    """Default of an ``auto_detect`` key (``pipeline_config.AUTO_DETECT_SPEC``)."""
    return pipeline_config.AUTO_DETECT_SPEC[name][0]


def chance_corrected_share(share: float, chance: float) -> float:
    """``e = (share - chance) / (1 - chance)`` (A8b and B4, amended 2026-12-25).

    ``e`` is 0 at the share expected by chance and 1 when every item is
    shared. When chance is 1 (or more) the share cannot be told apart from
    chance and ``e`` is 0.
    """
    if chance >= 1.0:
        return 0.0
    return (share - chance) / (1.0 - chance)

BASELINE_DIR_RELATIVE = "references/barcode_baselines"


class DetectionError(RuntimeError):
    """A blocking detection finding; the message lists the checks and remedies."""


# --------------------------------------------------------------------------
# Results and report
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class CheckResult:
    """One check outcome. ``status``: ok | warn | error | insufficient | skipped."""

    id: str
    status: str
    observed: Any
    threshold: Any
    remedy: str = ""
    message: str = ""
    scope: str = ""

    def __post_init__(self) -> None:
        if self.status not in STATUSES:
            raise ValueError(f"check {self.id}: unknown status {self.status!r}")

    def to_dict(self) -> dict[str, Any]:
        return {
            "id": self.id,
            "status": self.status,
            "scope": self.scope,
            "observed": _jsonable(self.observed),
            "threshold": _jsonable(self.threshold),
            "message": self.message,
            "remedy": self.remedy,
        }

    def line(self) -> str:
        scope = f" ({self.scope})" if self.scope else ""
        text = f"[{self.id}] {self.status}{scope}: {self.message}"
        if self.remedy and self.status != STATUS_OK:
            text += f" -- remedy: {self.remedy}"
        return text


def _jsonable(value: Any) -> Any:
    if isinstance(value, Mapping):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, set, frozenset)):
        items = [_jsonable(item) for item in value]
        return sorted(items, key=str) if isinstance(value, (set, frozenset)) else items
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        value = float(value)
        return value if math.isfinite(value) else None
    if isinstance(value, bytes):
        return value.decode("ascii", "replace")
    return value


@dataclass
class DetectionReport:
    """Results of a detection run (kind ``detection``) or of post-run assertions
    (kind ``assertions``).

    Blocking rule: ``error`` blocks, ``insufficient`` blocks unless
    ``auto_detect.allow_small_input``. For detection runs,
    ``auto_detect.on_mismatch: warn`` makes every finding non-blocking; the
    downgraded findings are listed in ``overrides``. Assertions ignore
    ``on_mismatch`` (DESIGN.md section 8: B assertions always run).
    """

    results: list[CheckResult]
    summary: dict[str, Any]
    library: str = ""
    arm: str = ""
    kind: str = "detection"
    enabled: bool = True
    on_mismatch: str = "error"
    allow_small_input: bool = False
    # {auto_detect key: value} for every key that differs from its default
    # (DESIGN.md 18.2 item 6, thresholds in force)
    auto_detect_overrides: dict = field(default_factory=dict)

    def _would_block(self, result: CheckResult) -> bool:
        if result.status == STATUS_ERROR:
            return True
        return result.status == STATUS_INSUFFICIENT and not self.allow_small_input

    def blocking(self) -> list[CheckResult]:
        if self.kind == "detection" and (not self.enabled or self.on_mismatch == "warn"):
            return []
        return [result for result in self.results if self._would_block(result)]

    @property
    def overrides(self) -> list[str]:
        """Findings that would block but were let through by a config key."""
        blocking = set(map(id, self.blocking()))
        found = []
        for result in self.results:
            if result.status in (STATUS_ERROR, STATUS_INSUFFICIENT) and id(result) not in blocking:
                if result.status == STATUS_INSUFFICIENT and self.allow_small_input:
                    key = "auto_detect.allow_small_input"
                else:
                    key = "auto_detect.on_mismatch"
                found.append(f"{result.id}{':' + result.scope if result.scope else ''} ({key})")
        return found

    @property
    def verdict(self) -> str:
        if self.kind == "detection" and not self.enabled:
            return "disabled"
        if self.blocking():
            return "error"
        if any(result.status in (STATUS_WARN, STATUS_ERROR, STATUS_INSUFFICIENT)
               for result in self.results):
            return "warn"
        return "ok"

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": REPORT_SCHEMA,
            "kind": self.kind,
            "library": self.library,
            "arm": self.arm,
            "verdict": self.verdict,
            "enabled": self.enabled,
            "on_mismatch": self.on_mismatch,
            "allow_small_input": self.allow_small_input,
            "overrides": self.overrides,
            "auto_detect_overrides": _jsonable(self.auto_detect_overrides),
            "summary": _jsonable(self.summary),
            "results": [result.to_dict() for result in self.results],
        }

    def text(self) -> str:
        lines = [
            f"barcode_detect {self.kind}: library {self.library}, arm {self.arm}: "
            f"verdict {self.verdict}"
        ]
        if self.overrides:
            lines.append("overridden: " + "; ".join(self.overrides))
        if self.auto_detect_overrides:
            lines.append("auto_detect keys off their defaults: " + json.dumps(
                _jsonable(self.auto_detect_overrides), sort_keys=True))
        for key, value in self.summary.items():
            if key == "guide_layout" and isinstance(value, Mapping):
                # The full record is in the JSON report; the text gives its lines.
                lines.append("  guide_layout: " + guide_layout_module().text(value).replace("\n", "\n    "))
                continue
            lines.append(f"  {key}: {json.dumps(_jsonable(value), sort_keys=True)}")
        lines.extend(result.line() for result in self.results)
        return "\n".join(lines) + "\n"

    def run_definition_record(self, report_path: str = "") -> dict[str, Any]:
        """The ``detection`` block of ``run_definition.json`` (DESIGN.md 6.8)."""
        return {
            "verdict": self.verdict,
            "enabled": self.enabled,
            "on_mismatch": self.on_mismatch,
            "overrides": self.overrides,
            "report": str(report_path),
            "auto_detect_overrides": _jsonable(self.auto_detect_overrides),
        }

    def write(self, json_path: str | os.PathLike, text_path: str | os.PathLike) -> tuple[str, str]:
        """Write the JSON report and its plain-text twin atomically."""
        json_text = json.dumps(self.to_dict(), indent=2, sort_keys=False) + "\n"
        return _write_atomic(json_path, json_text), _write_atomic(text_path, self.text())

    def raise_if_blocking(self) -> None:
        blocking = self.blocking()
        if blocking:
            raise DetectionError(
                f"barcode detection ({self.kind}) stopped library {self.library}, arm "
                f"{self.arm}:\n" + "\n".join("  " + result.line() for result in blocking)
                + "\nTo continue knowingly, fix the config or set auto_detect.on_mismatch: "
                "warn (detection) / auto_detect.allow_small_input: true (small inputs)."
            )


def _write_atomic(path: str | os.PathLike, text: str) -> str:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    handle, temporary = tempfile.mkstemp(prefix=f".{target.name}.", dir=str(target.parent))
    try:
        with os.fdopen(handle, "w", encoding="utf-8") as stream:
            stream.write(text)
        os.replace(temporary, target)
    except BaseException:
        if os.path.exists(temporary):
            os.unlink(temporary)
        raise
    return str(target)


def _options(cfg: Mapping | None) -> dict[str, Any]:
    return pipeline_config.auto_detect_options(cfg or {})


def assertion_report(results: Sequence[CheckResult], *, library: str, arm: str,
                     cfg: Mapping | None = None) -> DetectionReport:
    """Wrap B-assertion results so a caller can ``write`` and ``raise_if_blocking``."""
    options = _options(cfg)
    return DetectionReport(
        results=list(results), summary={}, library=library, arm=arm, kind="assertions",
        allow_small_input=options["allow_small_input"],
        auto_detect_overrides=pipeline_config.auto_detect_overrides(cfg),
    )


# --------------------------------------------------------------------------
# Read sample
# --------------------------------------------------------------------------


@dataclass
class PairSample:
    """Sampled records of one FASTQ pair (R1 = cDNA read, R2 = barcode read)."""

    index: int
    r1: str
    r2: str
    cdna: list[bytes] = field(default_factory=list)
    barcode: list[bytes] = field(default_factory=list)
    window_first_record: int | None = None
    problem: str | None = None

    @property
    def n(self) -> int:
        return len(self.barcode)


def _read_pair(index: int, r1: str, r2: str, head: int, window_first: int,
               window_records: int) -> PairSample:
    """Records 0..head-1, plus (when ``window_records``) the window of
    ``window_records`` records from ``window_first`` (the tail of the file when
    it is shorter). Checks header pairing on every sampled record and that both
    mates end together within the part read."""
    sample = PairSample(index=index, r1=str(r1), r2=str(r2))
    tail: collections.deque = collections.deque(maxlen=max(window_records, 1))
    stop = head if window_records == 0 else max(head, window_first + window_records)
    records1 = records2 = None
    position = 0
    try:
        records1 = fastq_inputs.open_fastq_records(str(r1), binary=True)
        records2 = fastq_inputs.open_fastq_records(str(r2), binary=True)
        while position < stop:
            record1 = next(records1, None)
            record2 = next(records2, None)
            if record1 is None and record2 is None:
                break
            if record1 is None or record2 is None:
                short, other = (r1, r2) if record1 is None else (r2, r1)
                sample.problem = (
                    f"R1 and R2 differ in length: {short} ends after {position} records "
                    f"but {other} has more. The pair is truncated or mismatched"
                )
                break
            if not fastq_inputs.headers_match(record1[0], record2[0]):
                sample.problem = (
                    f"read names differ at record {position} (0-based): "
                    f"{record1[0][:60]!r} in {r1} versus {record2[0][:60]!r} in {r2}"
                )
                break
            if position < head:
                sample.cdna.append(record1[1])
                sample.barcode.append(record2[1])
            elif window_records:
                tail.append((record1[1], record2[1]))
            position += 1
    except fastq_inputs.FastqInputError as error:
        sample.problem = str(error)
    finally:
        for records in (records1, records2):
            if records is not None:
                records.close()
    if window_records and tail:
        sample.window_first_record = position - len(tail)
        for cdna, barcode in tail:
            sample.cdna.append(cdna)
            sample.barcode.append(barcode)
    if sample.problem is None and not sample.barcode:
        sample.problem = f"no record could be read from {r1} / {r2} (empty files)"
    return sample


def read_detection_sample(fastq_pairs: Sequence[Any], options: Mapping[str, Any]) -> list[PairSample]:
    """The detection sample (DESIGN.md section 8, "Sample").

    Pair 0: records 0..``sample_head_records``-1 and the
    ``sample_window_records`` records from ``sample_window_first_record`` (the
    tail of the file when shorter). Every other pair: its first
    ``other_pair_records`` records.
    """
    samples = []
    for index, pair in enumerate(fastq_pairs):
        r1, r2 = (pair.r1, pair.r2) if hasattr(pair, "r1") else (pair[0], pair[1])
        if index == 0:
            samples.append(_read_pair(
                0, r1, r2, options["sample_head_records"],
                options["sample_window_first_record"], options["sample_window_records"]))
        else:
            samples.append(_read_pair(index, r1, r2, options["other_pair_records"], 0, 0))
    return samples


# --------------------------------------------------------------------------
# Small helpers
# --------------------------------------------------------------------------


def _reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def _hamming1_neighbours(sequence: str, alphabet: str = "ACGTN") -> frozenset[bytes]:
    found = {sequence}
    for position, base in enumerate(sequence):
        for other in alphabet:
            if other != base:
                found.add(sequence[:position] + other + sequence[position + 1:])
    return frozenset(item.encode("ascii") for item in found)


def _window_counts(reads: Sequence[bytes], span: tuple[int, int]) -> collections.Counter:
    start, end = span
    return collections.Counter(read[start:end] for read in reads)


def occupancy_reference(counts: Iterable[float], options: Mapping[str, Any]) -> float:
    """Mean of the top ``max(3, ceil(occupancy_top_fraction * wells))`` well counts."""
    values = sorted((float(value) for value in counts), reverse=True)
    if not values:
        return 0.0
    top = max(3, math.ceil(options["occupancy_top_fraction"] * len(values)))
    top = min(top, len(values))
    return sum(values[:top]) / top


def occupancy_level(count: float, reference: float, options: Mapping[str, Any]) -> str:
    """``occupied`` (>= occupied_fraction x reference), ``empty`` (<
    empty_fraction x reference) or ``low`` in between; everything is empty when
    the reference is zero."""
    if reference <= 0:
        return LEVEL_EMPTY
    if count >= options["occupied_fraction"] * reference:
        return LEVEL_OCCUPIED
    if count < options["empty_fraction"] * reference:
        return LEVEL_EMPTY
    return LEVEL_LOW


def _round_rows(layout, rnd: int):
    return layout.rounds[rnd].barcode_rows


def _well_counts(layout, rnd: int, counter: Mapping[bytes, int]) -> dict[int, int]:
    """Exact reads per well index of a round (Round 1: T and R summed)."""
    counts: dict[int, int] = {}
    for row in _round_rows(layout, rnd):
        counts[row.wind] = counts.get(row.wind, 0) + counter.get(row.sequence.encode("ascii"), 0)
    return counts


def _declared_winds(layout, rnd: int) -> frozenset[int]:
    if rnd == 1:
        kept = getattr(layout, "kept_round1_winds", None)
        return frozenset(kept() if callable(kept) else layout.allowed_round1_winds())
    return frozenset(row.wind for row in _round_rows(layout, rnd) if row.declared)


def _declared_barcode_count(layout, rnd: int) -> int:
    winds = _declared_winds(layout, rnd)
    return max(1, sum(1 for row in _round_rows(layout, rnd) if row.wind in winds))


def _label(layout, rnd: int, wind: int) -> str:
    return layout.rounds[rnd].label_by_wind.get(wind, str(wind))


def _labels(layout, rnd: int, winds: Iterable[int], limit: int = 24) -> str:
    ordered = sorted(winds)
    text = ", ".join(_label(layout, rnd, wind) for wind in ordered[:limit])
    return text + (f", ... ({len(ordered)} wells)" if len(ordered) > limit else "")


def _sufficient(n_reads: int, layout, rnd: int, options: Mapping[str, Any]) -> tuple[bool, float]:
    expected = n_reads / _declared_barcode_count(layout, rnd)
    return expected >= options["min_expected_exact_per_barcode"], expected


def _insufficient(check_id: str, scope: str, expected: float, options,
                  remedy: str = "add reads to the input or set auto_detect.allow_small_input: true",
                  ) -> CheckResult:
    return CheckResult(
        check_id, STATUS_INSUFFICIENT, round(expected, 3), options["min_expected_exact_per_barcode"],
        remedy,
        f"expected exact reads per declared barcode {expected:.1f} is below "
        f"auto_detect.min_expected_exact_per_barcode "
        f"{options['min_expected_exact_per_barcode']}; not evaluated", scope)


def _below_floor(reference: float, options: Mapping[str, Any]) -> bool:
    """True when a round's occupancy reference (reads per well) is below the
    absolute floor ``min_expected_exact_per_barcode``: the round then holds no
    barcode of the compared whitelist at a level that occupancy can be judged
    against, and single error reads must not count as occupied."""
    return reference < options["min_expected_exact_per_barcode"]


def other_pair_records(layout, options: Mapping[str, Any]) -> int:
    """Records sampled from every pair after the first: ``other_pair_records``,
    raised when needed so that A1b expects at least
    ``min_expected_exact_per_barcode`` reads per declared Round-1 barcode (a
    layout with many declared Round-1 wells would otherwise always be
    ``insufficient``)."""
    needed = math.ceil(options["min_expected_exact_per_barcode"] * _declared_barcode_count(layout, 1))
    return max(int(options["other_pair_records"]), needed)


def _linker_between(structure, first: int, second: int):
    spans = (structure.rounds[first], structure.rounds[second])
    low = min(span[1] for span in spans)
    high = max(span[0] for span in spans)
    for linker in structure.linkers:
        if linker.span[0] >= low and linker.span[1] <= high:
            return linker
    return None


def _gate_linker(structure):
    """The BC3-BC2 linker, or the BC2-BC1 linker when a structure has none."""
    return _linker_between(structure, 3, 2) or _linker_between(structure, 2, 1)


# --------------------------------------------------------------------------
# A1: pairing and integrity; A1b: per-lane Round-1 occupancy correlation
# --------------------------------------------------------------------------


def check_pairing(samples: Sequence[PairSample], *, arm: str = "") -> list[CheckResult]:
    """A1 on the sample: every pair opens, its mates pair record by record and
    end together within the part read."""
    remedy = (f"check libraries[].{arm}_prefix / libraries[].{arm}_fastqs and the FASTQ files"
              if arm else "check the FASTQ inputs")
    if not samples:
        return [CheckResult("A1", STATUS_ERROR, 0, ">= 1 pair", remedy,
                            "no FASTQ pair was resolved for this library and arm")]
    results = []
    for sample in samples:
        scope = f"pair {sample.index}"
        if sample.problem:
            results.append(CheckResult("A1", STATUS_ERROR, sample.n, None, remedy,
                                       sample.problem, scope))
        else:
            results.append(CheckResult("A1", STATUS_OK, sample.n, None, "",
                                       f"{sample.n} records sampled, mates paired", scope))
    return results


def lane_distance(first: Sequence[float], other: Sequence[float]) -> tuple[float, float]:
    """Total-variation distance between two lanes' normalised Round-1 well
    distributions, and the distance expected from read sampling alone when
    both lanes are multinomial samples of one distribution (estimated by
    pooling the lanes; normal approximation, which is lenient for sparse
    wells)."""
    a, b = np.asarray(first, dtype=float), np.asarray(other, dtype=float)
    n1, n2 = a.sum(), b.sum()
    if n1 <= 0 or n2 <= 0:
        return 1.0, 0.0
    distance = 0.5 * float(np.abs(a / n1 - b / n2).sum())
    pooled = (a + b) / (n1 + n2)
    expected = 0.5 * math.sqrt(2 / math.pi) * float(
        np.sqrt(pooled * (1 - pooled) * (1 / n1 + 1 / n2)).sum())
    return distance, expected


def check_lane_correlation(samples: Sequence[PairSample], layout, options: Mapping[str, Any],
                           *, arm: str = "") -> list[CheckResult]:
    """A1b: the Round-1 well occupancy of every other pair matches pair 0.

    Passes when the two normalised well distributions differ by no more than
    ``auto_detect.lane_noise_factor`` x the total-variation distance expected
    from read sampling alone, **or** when pair 0 shows real between-well spread
    (index of dispersion at least ``auto_detect.lane_min_dispersion``) and the
    correlation with
    pair 0 reaches ``min_lane_correlation``. This makes the rule noise-aware:
    on an evenly loaded plate pair 0 has no spread to correlate with, two lanes
    of one library show a correlation near zero, and a high correlation would
    be chance (a different sublibrary of such a plate cannot be told apart from
    reads at all).
    """
    if len(samples) < 2 or not samples[0].n:
        return []
    span = layout.read_structure.rounds[1]
    winds = sorted(layout.rounds[1].label_by_wind)
    reference = _well_counts(layout, 1, _window_counts(samples[0].barcode, span))
    first = np.array([reference[w] for w in winds], dtype=float)
    mean = float(first.mean()) if len(first) else 0.0
    dispersion = float(first.var(ddof=1)) / mean if len(first) > 1 and mean > 0 else 0.0
    noise_factor = options["lane_noise_factor"]
    min_dispersion = options["lane_min_dispersion"]
    threshold = {"min_lane_correlation": options["min_lane_correlation"],
                 "noise_factor": noise_factor, "min_dispersion": min_dispersion}
    results = []
    for sample in samples[1:]:
        scope = f"pair {sample.index}"
        enough, expected = _sufficient(sample.n, layout, 1, options)
        if not enough:
            results.append(_insufficient(
                "A1b", scope, expected, options,
                "raise auto_detect.other_pair_records (records sampled from every pair after "
                "the first), or set auto_detect.allow_small_input: true when the lane is "
                "really this small"))
            continue
        counts = _well_counts(layout, 1, _window_counts(sample.barcode, span))
        other = np.array([counts[w] for w in winds], dtype=float)
        if first.std() == 0 or other.std() == 0:
            correlation = None
        else:
            correlation = float(np.corrcoef(first, other)[0, 1])
        distance, noise = lane_distance(first, other)
        observed = {"correlation": correlation, "distance": distance,
                    "sampling_noise_distance": noise, "pair0_dispersion": dispersion}
        shown = "undefined" if correlation is None else f"{correlation:.3f}"
        message = (f"Round-1 well occupancy against pair 0: distance {distance:.4f} (sampling "
                   f"noise alone {noise:.4f}); correlation {shown} (pair-0 dispersion "
                   f"{dispersion:.1f})")
        correlated = (dispersion >= min_dispersion and correlation is not None
                      and correlation >= options["min_lane_correlation"])
        if distance <= noise_factor * noise or correlated:
            results.append(CheckResult("A1b", STATUS_OK, observed, threshold, "", message, scope))
        else:
            results.append(CheckResult(
                "A1b", STATUS_ERROR, observed, threshold,
                f"check that every file of libraries[].{arm}_prefix (or {arm}_fastqs) "
                "belongs to this sublibrary",
                message + f"; need distance <= auto_detect.lane_noise_factor {noise_factor:g} x "
                "the sampling noise, or correlation >= auto_detect.min_lane_correlation "
                f"{options['min_lane_correlation']:g} with pair-0 dispersion >= "
                f"auto_detect.lane_min_dispersion {min_dispersion:g}: this lane looks like "
                "another sublibrary", scope))
    return results


# --------------------------------------------------------------------------
# A2/A3/A3b: read roles, structure, lengths
# --------------------------------------------------------------------------


def _linker_score(counters: dict[int, collections.Counter], reads: Sequence[bytes], offset: int,
                  neighbours: frozenset[bytes]) -> float:
    if not reads:
        return 0.0
    counter = counters.get(offset)
    if counter is None:
        counter = counters[offset] = _window_counts(reads, (offset, offset + LINKER_PREFIX_LENGTH))
    return sum(counter.get(item, 0) for item in neighbours) / len(reads)


def linker_scores(cdna: Sequence[bytes], barcode: Sequence[bytes], structure) -> dict[str, Any]:
    """Scores of the declared gate linker and of every alternative (other read,
    other presets, shifts of 1-4 nt)."""
    declared_linker = _gate_linker(structure)
    declared_key = (declared_linker.sequence[:LINKER_PREFIX_LENGTH], declared_linker.span[0])
    combos: dict[tuple[str, int], str] = {}
    candidates = [(structure.name, structure)] + sorted(barcode_layout.READ_STRUCTURE_PRESETS.items())
    for name, candidate in candidates:
        linker = _gate_linker(candidate)
        if linker is None:
            continue
        prefix = linker.sequence[:LINKER_PREFIX_LENGTH]
        for shift in range(-MAX_SHIFT, MAX_SHIFT + 1):
            offset = linker.span[0] + shift
            if offset >= 0:
                combos.setdefault((prefix, offset), f"{name} shift {shift:+d}")
    reads = {"R1": cdna, "R2": barcode}
    counters: dict[str, dict[int, collections.Counter]] = {"R1": {}, "R2": {}}
    neighbourhoods = {prefix: _hamming1_neighbours(prefix) for prefix, _ in combos}
    scores = {}
    for role in ("R1", "R2"):
        for (prefix, offset), label in combos.items():
            scores[(role, prefix, offset)] = (
                label, _linker_score(counters[role], reads[role], offset, neighbourhoods[prefix]))
    declared = scores[("R2",) + declared_key][1]
    role_alternatives = {f"R1 {label}": score for (role, _, _), (label, score) in scores.items()
                         if role == "R1"}
    structure_alternatives = {
        f"R2 {label}": score for (role, prefix, offset), (label, score) in scores.items()
        if role == "R2" and (prefix, offset) != declared_key
    }
    other_linker = _linker_between(structure, 2, 1)
    reported = None
    if other_linker is not None and other_linker is not declared_linker:
        prefix = other_linker.sequence[:LINKER_PREFIX_LENGTH]
        reported = _linker_score(counters["R2"], barcode, other_linker.span[0],
                                 _hamming1_neighbours(prefix))
    return {"declared": declared, "role_alternatives": role_alternatives,
            "structure_alternatives": structure_alternatives, "bc2_bc1_linker": reported}


def _best(alternatives: Mapping[str, float]) -> tuple[str, float]:
    if not alternatives:
        return "none", 0.0
    name = max(sorted(alternatives), key=lambda key: alternatives[key])
    return name, alternatives[name]


def check_read_structure(samples: Sequence[PairSample], layout, options: Mapping[str, Any],
                         *, arm: str = "") -> list[CheckResult]:
    """A2 (read roles) and A3 (structure) per pair, from the gate-linker score.

    Attribution (DESIGN.md 18.2 item 4): when both fail, the check whose
    alternative family holds the evidence is primary -- the linker found in
    the other read (best role alternative at least ``min_linker_score`` and
    not below the best structure alternative): A2; found in the same read at
    another offset or with another chemistry: A3. The other check keeps its
    status, but its message begins "follows from A2" (or A3) and its remedy
    points to the primary. When neither family reaches ``min_linker_score``
    no check is primary.
    """
    structure = layout.read_structure
    minimum, ratio = options["min_linker_score"], options["min_linker_ratio"]
    threshold = {"min_linker_score": minimum, "min_linker_ratio": ratio}
    families = (
        ("A2", "role_alternatives",
         f"R1 must be the cDNA read and R2 the barcode read: check the files of "
         f"libraries[].{arm}_prefix / {arm}_fastqs (swapped R1/R2?)", "the other read"),
        ("A3", "structure_alternatives",
         "check barcode_layout.read_structure (preset v3 or v2, or the explicit spans)",
         "other structures and shifts"),
    )
    results = []
    for sample in samples:
        if not sample.n:
            continue
        scope = f"pair {sample.index}"
        scores = linker_scores(sample.cdna, sample.barcode, structure)
        declared = scores["declared"]
        outcome = {}
        for check_id, key, remedy, what in families:
            name, best = _best(scores[key])
            outcome[check_id] = (name, best, declared >= minimum and declared >= ratio * best)
        primary = None
        if not outcome["A2"][2] and not outcome["A3"][2]:
            role_best, structure_best = outcome["A2"][1], outcome["A3"][1]
            if max(role_best, structure_best) >= minimum:
                primary = "A2" if role_best >= structure_best else "A3"
        remedies = {check_id: remedy for check_id, _, remedy, _ in families}
        for check_id, key, remedy, what in families:
            name, best, passed = outcome[check_id]
            observed = {"declared": declared, "best_alternative": name,
                        "best_alternative_score": best,
                        "bc2_bc1_linker_score": scores["bc2_bc1_linker"]}
            message = (f"linker score {declared:.3f} on R2 at the declared offset "
                       f"(structure {structure.name}); best of {what}: {name} {best:.3f}")
            if passed:
                results.append(CheckResult(check_id, STATUS_OK, observed, threshold, "", message, scope))
                continue
            message += (f"; need >= auto_detect.min_linker_score {minimum:g} and >= "
                        f"auto_detect.min_linker_ratio {ratio:g} x the best alternative")
            if primary is not None and primary != check_id:
                observed["primary"] = primary
                message = f"follows from {primary}: " + message
                remedy = f"see {primary}: {remedies[primary]}"
            elif primary == check_id:
                observed["primary"] = primary
            results.append(CheckResult(check_id, STATUS_ERROR, observed, threshold, remedy,
                                       message, scope))
    return results


def check_read_lengths(samples: Sequence[PairSample], layout, profile, options: Mapping[str, Any],
                       *, arm: str = "") -> list[CheckResult]:
    """A3b: barcode reads reach the structure length; cDNA reads reach
    ``min_cdna_length``."""
    length = layout.read_structure.length
    results = []
    for sample in samples:
        if not sample.n:
            continue
        barcode_share = sum(len(read) >= length for read in sample.barcode) / sample.n
        cdna_share = sum(len(read) >= profile.min_cdna_length for read in sample.cdna) / sample.n
        observed = {"barcode_read_full_length": barcode_share, "cdna_min_length": cdna_share}
        threshold = {"min_barcode_read_length_fraction": options["min_barcode_read_length_fraction"],
                     "min_cdna_length_fraction": options["min_cdna_length_fraction"]}
        problems = []
        if barcode_share < options["min_barcode_read_length_fraction"]:
            problems.append(f"only {barcode_share:.3f} of barcode reads reach {length} nt "
                            f"(auto_detect.min_barcode_read_length_fraction "
                            f"{options['min_barcode_read_length_fraction']:g})")
        if cdna_share < options["min_cdna_length_fraction"]:
            problems.append(f"only {cdna_share:.3f} of cDNA reads reach "
                            f"barcode_decoding.{arm}.min_cdna_length {profile.min_cdna_length} nt "
                            f"(auto_detect.min_cdna_length_fraction "
                            f"{options['min_cdna_length_fraction']:g})")
        if problems:
            results.append(CheckResult(
                "A3b", STATUS_ERROR, observed, threshold,
                "check the sequencing read lengths, barcode_layout.read_structure and "
                f"barcode_decoding.{arm}.min_cdna_length", "; ".join(problems),
                f"pair {sample.index}"))
        else:
            results.append(CheckResult("A3b", STATUS_OK, observed, threshold, "",
                                       f"barcode reads full length {barcode_share:.3f}, cDNA "
                                       f"reads long enough {cdna_share:.3f}", f"pair {sample.index}"))
    return results


# --------------------------------------------------------------------------
# A4, A4b, A5, A6, A7: whitelist against the reads
# --------------------------------------------------------------------------


def _round_stypes(rnd: int) -> frozenset[str]:
    return barcode_sets.ROUND1_STYPES if rnd == 1 else barcode_sets.LIGATION_STYPES


def _set_well_label(barcode_set, plate: int, well: str) -> str:
    return well if barcode_set.plates == 1 else f"p{plate}.{well}"


def check_declared_sets(barcode_reads: Sequence[bytes], layout, set_library,
                        options: Mapping[str, Any]) -> list[CheckResult]:
    """A4 per round: (i) declared sets occupied, (ii) no occupied barcode of a
    library set outside the declared whitelist, (iii) same-sequence sets."""
    results = []
    n_reads = len(barcode_reads)
    library_sets = dict(getattr(set_library, "sets", {}) or {})
    same_pairs = set_library.same_sequences_different_wells() if set_library is not None else []
    for rnd in ROUNDS:
        scope = f"round {rnd}"
        enough, expected = _sufficient(n_reads, layout, rnd, options)
        if not enough:
            results.append(_insufficient("A4", scope, expected, options))
            continue
        whitelist = layout.rounds[rnd]
        counter = _window_counts(barcode_reads, layout.read_structure.rounds[rnd])
        wells = _well_counts(layout, rnd, counter)
        declared_winds = _declared_winds(layout, rnd)
        declared_sequences = {row.sequence for row in whitelist.barcode_rows}
        declared_ids = set(whitelist.set_ids)
        length = whitelist.sequence_length
        undeclared_wells: dict[str, dict[tuple[int, str], int]] = {}
        for set_id in sorted(library_sets):
            barcode_set = library_sets[set_id]
            if set_id in declared_ids or barcode_set.sequence_length != length:
                continue
            if not barcode_set.stypes <= _round_stypes(rnd):
                continue
            per_well: dict[tuple[int, str], int] = {}
            for row in barcode_set.rows:
                if row.sequence in declared_sequences:
                    continue
                key = (row.plate, row.well)
                per_well[key] = per_well.get(key, 0) + counter.get(row.sequence.encode("ascii"), 0)
            if per_well:
                undeclared_wells[set_id] = per_well
        # The reference is the larger of the declared wells' and the undeclared
        # library-set wells' references, so a wholly wrong whitelist (whose own
        # reference is zero) does not hide the set that was really used.
        reference = max(
            occupancy_reference(wells.values(), options),
            occupancy_reference([c for per in undeclared_wells.values() for c in per.values()],
                                options),
        )
        threshold = {"min_set_occupied_fraction": options["min_set_occupied_fraction"],
                     "occupied_fraction": options["occupied_fraction"],
                     "min_expected_exact_per_barcode": options["min_expected_exact_per_barcode"]}
        if _below_floor(reference, options):
            # Neither the declared sets nor any library set explains this
            # round; per-set occupancy against a noise-level reference would
            # name arbitrary sets.
            results.append(CheckResult(
                "A4", STATUS_ERROR, {"reference": reference}, threshold,
                f"check barcode_layout.read_structure and barcode_layout.round{rnd}.sets; if "
                "the plate used is in no set file, import or add it under "
                "paths.barcode_set_dirs (A4b lists the abundant raw sequences)",
                f"no barcode of the declared sets or of any library set is found in Round {rnd}: "
                f"the busiest wells hold {reference:.1f} reads on average, below "
                f"auto_detect.min_expected_exact_per_barcode "
                f"{options['min_expected_exact_per_barcode']}", scope))
            continue
        problems, warnings = [], []
        set_fractions = {}
        wells_remedy = ""
        for barcode_set in whitelist.sets:
            set_winds = {row.wind for row in whitelist.barcode_rows if row.set_id == barcode_set.set_id}
            expected_winds = (set_winds & declared_winds) or set_winds
            occupied = sum(1 for wind in expected_winds
                           if occupancy_level(wells[wind], reference, options) == LEVEL_OCCUPIED)
            fraction = occupied / len(expected_winds)
            set_fractions[barcode_set.set_id] = fraction
            if fraction < options["min_set_occupied_fraction"]:
                # The expected wells are the declared ones (Round 1: sample and
                # excluded wells). When the set's other wells are occupied, the
                # set is right and the declared wells are wrong.
                elsewhere = sorted(wind for wind in set_winds - expected_winds
                                   if occupancy_level(wells[wind], reference, options) == LEVEL_OCCUPIED)
                if elsewhere:
                    where = ("barcode_layout.samples / libraries[].samples / "
                             "libraries[].excluded_round1_wells" if rnd == 1
                             else f"barcode_layout.round{rnd}.wells")
                    cause = (f"{len(elsewhere)} of its undeclared wells are occupied "
                             f"({_labels(layout, rnd, elsewhere)}): the set fits, the declared wells "
                             f"in {where} do not")
                    wells_remedy = f"; or correct the declared wells in {where}"
                else:
                    cause = f"wrong set or wrong round in barcode_layout.round{rnd}.sets"
                problems.append(
                    f"declared set {barcode_set.set_id} has {occupied} of {len(expected_winds)} "
                    f"expected wells occupied ({fraction:.3f} < auto_detect.min_set_occupied_fraction "
                    f"{options['min_set_occupied_fraction']:g}): {cause}")
        undeclared = {}
        suggestions = []
        unexplained: dict[str, int] = {}
        for set_id, per_well in undeclared_wells.items():
            barcode_set = library_sets[set_id]
            occupied_wells = [key for key, count in per_well.items()
                              if occupancy_level(count, reference, options) == LEVEL_OCCUPIED]
            if occupied_wells:
                reads = sum(per_well[key] for key in occupied_wells)
                share = reads / n_reads if n_reads else 0.0
                labels = [_set_well_label(barcode_set, *key) for key in sorted(
                    occupied_wells, key=lambda key: (key[0], barcode_sets.well_position(key[1])))]
                undeclared[set_id] = {"wells": labels, "read_share": share}
                shown = ", ".join(labels[:24]) + (" ..." if len(labels) > 24 else "")
                suggestions.append((reads, set_id,
                    f"library set {set_id} has occupied barcodes outside the declared whitelist "
                    f"in {len(labels)} wells ({shown}); about {100 * share:.2f} % of sampled "
                    f"reads would be lost: declare it in barcode_layout.round{rnd}.sets"))
                occupied_keys = set(occupied_wells)
                for row in barcode_set.rows:
                    if (row.plate, row.well) in occupied_keys and row.sequence not in declared_sequences:
                        unexplained[row.sequence] = counter.get(row.sequence.encode("ascii"), 0)
        # DESIGN.md 18.2 item 4: a declared row that looks altered is named
        # before any suggestion; suggestions are ordered by reads explained.
        altered = _altered_declared_row(unexplained, layout, rnd, wells, reference, options)
        if altered is not None:
            problems.append(altered["message"])
        suggestions.sort(key=lambda item: (-item[0], item[1]))
        problems.extend(text for _, _, text in suggestions)
        undeclared = {set_id: undeclared[set_id] for _, set_id, _ in suggestions}
        for first, second in same_pairs:
            first_id, second_id = first.split(":")[0], second.split(":")[0]
            if (first_id in declared_ids) != (second_id in declared_ids):
                warnings.append(f"{first} and {second} hold the same sequences in different "
                                "wells; reads cannot tell them apart, check the plate used")
        observed = {"declared_set_occupied_fraction": set_fractions,
                    "undeclared_occupied": undeclared, "same_sequence_sets": warnings}
        remedy = f"correct barcode_layout.round{rnd}.sets to the plates actually used" + wells_remedy
        if altered is not None:
            observed["altered_declared_row"] = altered["observed"]
            remedy = altered["remedy"] + "; otherwise " + remedy
        if problems:
            results.append(CheckResult("A4", STATUS_ERROR, observed, threshold, remedy,
                                       "; ".join(problems + warnings), scope))
        elif warnings:
            results.append(CheckResult("A4", STATUS_WARN, observed, threshold,
                                       "verify the declared set against the run sheet",
                                       "; ".join(warnings), scope))
        else:
            results.append(CheckResult("A4", STATUS_OK, observed, threshold, "",
                                       "declared sets occupied; no undeclared library set occupied",
                                       scope))
    return results


ALTERED_ROW_SHARE = 0.90       # share of a round's unexplained reads (DESIGN.md 18.2 item 4)
ALTERED_ROW_MAX_HAMMING = 2


def _hamming(first: str, second: str) -> int | None:
    if len(first) != len(second):
        return None
    return sum(a != b for a, b in zip(first, second))


def _altered_declared_row(unexplained: Mapping[str, int], layout, rnd: int, wells: Mapping[int, int],
                          reference: float, options: Mapping[str, Any]) -> dict | None:
    """A declared row that looks altered (DESIGN.md 18.2 item 4).

    ``unexplained`` maps each unexplained sequence of the round to its reads.
    When one sequence holds at least 90 % of those reads and lies within
    Hamming distance 2 of a sequence of a declared set whose well is empty,
    returns ``{"message", "remedy", "observed"}`` naming the set, the well and
    both sequences (the nearest such row; ties by well index, then sequence);
    otherwise None.
    """
    total = sum(unexplained.values())
    if total <= 0:
        return None
    sequence, reads = min(unexplained.items(), key=lambda item: (-item[1], item[0]))
    if reads < ALTERED_ROW_SHARE * total:
        return None
    candidates = []
    for row in _round_rows(layout, rnd):
        distance = _hamming(row.sequence, sequence)
        if distance is None or distance > ALTERED_ROW_MAX_HAMMING:
            continue
        if occupancy_level(wells.get(row.wind, 0), reference, options) != LEVEL_EMPTY:
            continue
        candidates.append((distance, row.wind, row.sequence, row))
    if not candidates:
        return None
    distance, _, _, row = min(candidates, key=lambda item: item[:3])
    label = _label(layout, rnd, row.wind)
    share = reads / total
    observed = {"set": row.set_id, "well": label, "declared_sequence": row.sequence,
                "read_sequence": sequence, "reads": int(reads), "share_of_unexplained": share,
                "hamming": distance}
    message = (f"sequence {row.sequence} of declared set {row.set_id} (well {label}) may be "
               f"altered: well {label} is empty while {sequence}, at Hamming distance {distance}, "
               f"holds {reads} reads ({100 * share:.1f} % of the round's unexplained reads)")
    remedy = (f"check the row of well {label} in the set file of {row.set_id} "
              f"(declared {row.sequence}, reads carry {sequence})")
    return {"message": message, "remedy": remedy, "observed": observed}


def _nearest_set(sequence: str, set_library) -> str:
    best, best_distance = "none", None
    for set_id in sorted(getattr(set_library, "sets", {}) or {}):
        for candidate in set_library.sets[set_id].sequences:
            if len(candidate) != len(sequence):
                continue
            distance = sum(a != b for a, b in zip(candidate, sequence))
            if best_distance is None or distance < best_distance:
                best, best_distance = set_id, distance
                if distance == 0:
                    return f"{set_id} (exact)"
    return best if best_distance is None else f"{best} (Hamming {best_distance})"


def count_at_cut(count: float, cut: float) -> bool:
    """A4b's abundance rule: a raw barcode at or above the occupied cut is tested."""
    return cut > 0 and count >= cut


def is_tso_derived(sequence: str, tso: str = SPLIT_TSO) -> bool:
    """True when ``sequence`` occurs in the template-switching oligo or in its
    reverse complement (A4b class ``chemistry_artifact``)."""
    reverse = tso.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    return bool(sequence) and (sequence in tso or sequence in reverse)


def check_unexplained_barcodes(barcode_reads: Sequence[bytes], layout, set_library,
                               options: Mapping[str, Any]) -> list[CheckResult]:
    """A4b: abundant raw barcodes outside the whitelist on reads whose linkers
    and other two rounds are exact. An unexplained sequence that occurs in the
    TSO or its reverse complement (``CCCATTCA``, the first 8 nt of the reverse
    complement, is the usual one in GEX Round 1) is a chemistry artefact, not a
    barcode: it is recorded under ``chemistry_artifact`` with its count and left
    out of the test. Declared barcodes are never reclassified."""
    structure = layout.read_structure
    linkers = [(linker.span, linker.sequence.encode("ascii")) for linker in structure.linkers]
    spans = {rnd: structure.rounds[rnd] for rnd in ROUNDS}
    whitelists = {rnd: {row.sequence.encode("ascii") for row in _round_rows(layout, rnd)}
                  for rnd in ROUNDS}
    clean = [read for read in barcode_reads
             if all(read[a:b] == sequence for (a, b), sequence in linkers)]
    results = []
    for rnd in ROUNDS:
        scope = f"round {rnd}"
        enough, expected = _sufficient(len(barcode_reads), layout, rnd, options)
        if not enough:
            results.append(_insufficient("A4b", scope, expected, options))
            continue
        others = [other for other in ROUNDS if other != rnd]
        # Reads that end before this round's window would give a short (or
        # empty) raw barcode, which is no barcode at all (A3b reports them).
        population = [read for read in clean
                      if len(read) >= spans[rnd][1]
                      and all(read[spans[o][0]:spans[o][1]] in whitelists[o] for o in others)]
        enough, expected = _sufficient(len(population), layout, rnd, options)
        if not enough:
            # The sample is large enough but few reads have exact linkers and
            # exact barcodes in the other two rounds: those rounds or the
            # structure are wrong, which A3, A3b, A4 and A7 report. More reads
            # would not help, so this is not "insufficient".
            results.append(CheckResult(
                "A4b", STATUS_SKIPPED, {"population": len(population)},
                options["min_expected_exact_per_barcode"], "",
                f"only {len(population)} sampled reads have exact linkers, a full Round-{rnd} "
                f"window and exact Round "
                f"{' and '.join(map(str, others))} barcodes ({expected:.1f} per declared "
                f"barcode, below auto_detect.min_expected_exact_per_barcode "
                f"{options['min_expected_exact_per_barcode']}); not evaluated, see A3, A3b, A4 "
                "and A7", scope))
            continue
        counter = _window_counts(population, spans[rnd])
        # As in A4: the larger of the declared wells' reference and that of the
        # raw barcodes outside the whitelist, so a wholly wrong whitelist does
        # not make every raw barcode look unoccupied.
        outside = [count for raw, count in counter.items()
                   if raw not in whitelists[rnd] and b"N" not in raw]
        reference = max(occupancy_reference(_well_counts(layout, rnd, counter).values(), options),
                        occupancy_reference(outside, options))
        cut = options["occupied_fraction"] * reference
        found = []
        artifacts = []
        for raw, count in counter.most_common():
            if count < cut or reference <= 0:
                break
            if raw in whitelists[rnd] or b"N" in raw:
                continue
            text = raw.decode("ascii", "replace")
            parent = max((counter.get(item, 0) for item in _hamming1_neighbours(text, "ACGT")
                          if item in whitelists[rnd]), default=0)
            if parent >= options["hamming1_abundance_ratio"] * count:
                continue
            if is_tso_derived(text):
                continue  # DESIGN 18.5 item 1: chemistry_artifact, left out of the test
            found.append({"sequence": text, "reads": count,
                          "share": count / len(population) if population else 0.0,
                          "nearest_library_set": _nearest_set(text, set_library)})
        observed = {"unexplained": found[:20], "population": len(population)}
        # DESIGN 18.5 item 1: every unexplained TSO-derived sequence is recorded with
        # its count, at any count (its count does not fall with the number of wells,
        # the cut does), so its distance from the cut stays visible; no level changes.
        for raw, count in counter.most_common():
            if raw in whitelists[rnd] or b"N" in raw:
                continue
            text = raw.decode("ascii", "replace")
            if not is_tso_derived(text):
                continue
            parent = max((counter.get(item, 0) for item in _hamming1_neighbours(text, "ACGT")
                          if item in whitelists[rnd]), default=0)
            if parent >= options["hamming1_abundance_ratio"] * count:
                continue
            artifacts.append({"sequence": text, "reads": count,
                              "share": count / len(population) if population else 0.0,
                              "reads_over_cut": count / cut if cut > 0 else None})
        if artifacts:
            observed["chemistry_artifact"] = artifacts[:20]
        threshold = {"occupied_fraction": options["occupied_fraction"],
                     "hamming1_abundance_ratio": options["hamming1_abundance_ratio"]}
        if found:
            shown = "; ".join(f"{item['sequence']} ({item['reads']} reads, nearest "
                              f"{item['nearest_library_set']})" for item in found[:10])
            message = f"{len(found)} abundant barcodes outside the whitelist: {shown}"
            remedy = (f"add the set holding these barcodes to barcode_layout.round{rnd}.sets (or "
                      "import/add its set file under paths.barcode_set_dirs)")
            # DESIGN.md 18.2 item 4: an altered declared row is named first.
            altered = _altered_declared_row({item["sequence"]: item["reads"] for item in found},
                                            layout, rnd, _well_counts(layout, rnd, counter),
                                            reference, options)
            if altered is not None:
                observed["altered_declared_row"] = altered["observed"]
                message = altered["message"] + "; " + message
                remedy = altered["remedy"] + "; otherwise " + remedy
            results.append(CheckResult("A4b", STATUS_ERROR, observed, threshold, remedy, message, scope))
        else:
            message = "no abundant barcode outside the whitelist"
            abundant = [item for item in artifacts if count_at_cut(item["reads"], cut)]
            if abundant:
                message += ("; left out as chemistry_artifact (occurs in the TSO or its reverse "
                            "complement): " + "; ".join(f"{item['sequence']} ({item['reads']} reads)"
                                                        for item in abundant[:10]))
            results.append(CheckResult("A4b", STATUS_OK, observed, threshold, "", message, scope))
    return results


# Stock Round-2 wells found empty in every library validated so far (28
# libraries of two experiments: 4 of the dual-guide pilot, 24 of the
# single-guide OPS run); F9 was empty in 7 of the 8 OPS guide arms and in the
# pilot. Marked, not decided: the whitelist is unchanged pending more libraries.
KNOWN_EMPTY_ROUND2_WELLS = ("A9", "B8", "G2", "F9")
# The stock Round-2 set of every library behind that observation.
KNOWN_EMPTY_ROUND2_SET_IDS = ("parse-v1",)


def round_wells_remedy(rnd: int, empty_labels: Iterable[str], *,
                       set_ids: Sequence[str] | None = None) -> str:
    """A5 remedy for Rounds 2/3; names the known open issue when it applies:
    Round 2, one of the known wells empty, and the Round-2 set the one those
    libraries used (``set_ids``, the layout's Round-2 set ids; None = not
    known, the note is kept). A custom Round-2 set has the same 96-well
    labels, so the note would not apply to it."""
    remedy = f"correct barcode_layout.round{rnd}.wells"
    known = [label for label in KNOWN_EMPTY_ROUND2_WELLS if label in set(empty_labels)]
    stock = set_ids is None or tuple(set_ids) == KNOWN_EMPTY_ROUND2_SET_IDS
    if rnd == 2 and known and stock:
        remedy += (f"; note: the stock Round-2 wells A9, B8, G2 (and F9 in most guide arms) were "
                   "empty in every library validated so far (28 libraries of two experiments); "
                   "this is a known open issue and the whitelist is unchanged pending more "
                   "libraries (docs/AUTO_DETECTION.md, Known open issues)")
    return remedy


def check_well_occupancy(barcode_reads: Sequence[bytes], layout,
                         options: Mapping[str, Any]) -> list[CheckResult]:
    """A5 per round. Round 1: an occupied well in no sample and not declared
    excluded is an error; an empty sample well is an error; excluded wells are
    exempt. Rounds 2/3: declared-and-empty warns; occupied-and-undeclared warns
    (error under ``restrict_to_declared_wells``)."""
    results = []
    for rnd in ROUNDS:
        scope = f"round {rnd}"
        enough, expected = _sufficient(len(barcode_reads), layout, rnd, options)
        if not enough:
            results.append(_insufficient("A5", scope, expected, options))
            continue
        counter = _window_counts(barcode_reads, layout.read_structure.rounds[rnd])
        wells = _well_counts(layout, rnd, counter)
        reference = occupancy_reference(wells.values(), options)
        if _below_floor(reference, options):
            results.append(CheckResult(
                "A5", STATUS_SKIPPED, {"reference": reference},
                options["min_expected_exact_per_barcode"], "",
                f"the busiest Round-{rnd} wells hold {reference:.1f} exact reads on average, "
                f"below auto_detect.min_expected_exact_per_barcode "
                f"{options['min_expected_exact_per_barcode']}: the whitelist does not describe "
                "this round, so well occupancy is not evaluated (see A4 and A7)", scope))
            continue
        levels = {wind: occupancy_level(count, reference, options) for wind, count in wells.items()}
        threshold = {"occupied_fraction": options["occupied_fraction"],
                     "empty_fraction": options["empty_fraction"], "reference": reference}
        errors, warnings = [], []
        observed: dict[str, Any] = {"reference": reference}
        if rnd == 1:
            state_of = layout.round1_well_state
            groups: dict[tuple[str, str], list[int]] = {}
            for wind, level in levels.items():
                groups.setdefault((state_of(wind), level), []).append(wind)
            undeclared_occupied = groups.get(("undeclared", LEVEL_OCCUPIED), [])
            sample_empty = groups.get(("sample", LEVEL_EMPTY), [])
            excluded = [w for (state, _), winds in groups.items() if state == "excluded" for w in winds]
            observed.update({
                "undeclared_occupied": [_label(layout, 1, w) for w in sorted(undeclared_occupied)],
                "sample_empty": [_label(layout, 1, w) for w in sorted(sample_empty)],
                "excluded_wells": {_label(layout, 1, w): levels[w] for w in sorted(excluded)},
            })
            if undeclared_occupied:
                errors.append(
                    f"Round-1 wells {_labels(layout, 1, undeclared_occupied)} are occupied but in "
                    "no sample and not declared excluded: add them to a sample "
                    "(barcode_layout.samples or libraries[].samples) or declare them under "
                    "libraries[].excluded_round1_wells with a reason")
            if sample_empty:
                errors.append(f"sample wells {_labels(layout, 1, sample_empty)} are empty: check "
                              "barcode_layout.samples / libraries[].samples against the run sheet")
            for key, text in ((("sample", LEVEL_LOW), "sample wells with low occupancy"),
                              (("undeclared", LEVEL_LOW), "wells in no sample with low occupancy")):
                if groups.get(key):
                    warnings.append(f"{text}: {_labels(layout, 1, groups[key])}")
            remedy = ("correct barcode_layout.samples / libraries[].samples or declare "
                      "libraries[].excluded_round1_wells")
        else:
            declared = _declared_winds(layout, rnd)
            empty = [w for w in declared if levels[w] == LEVEL_EMPTY]
            outside = [w for w in levels if w not in declared and levels[w] == LEVEL_OCCUPIED]
            observed.update({"declared_empty": [_label(layout, rnd, w) for w in sorted(empty)],
                             "undeclared_occupied": [_label(layout, rnd, w) for w in sorted(outside)]})
            if empty:
                warnings.append(f"declared wells {_labels(layout, rnd, empty)} are empty")
            if outside:
                text = (f"wells {_labels(layout, rnd, outside)} are occupied but not in "
                        f"barcode_layout.round{rnd}.wells")
                (errors if layout.restrict_to_declared_wells else warnings).append(
                    text + (" (their reads are dropped under "
                            "barcode_layout.restrict_to_declared_wells)"
                            if layout.restrict_to_declared_wells else ""))
            round_sets = getattr(getattr(layout, "rounds", {}).get(rnd), "set_ids", None)
            remedy = round_wells_remedy(rnd, observed["declared_empty"], set_ids=round_sets)
        if errors:
            results.append(CheckResult("A5", STATUS_ERROR, observed, threshold, remedy,
                                       "; ".join(errors + warnings), scope))
        elif warnings:
            results.append(CheckResult("A5", STATUS_WARN, observed, threshold, remedy,
                                       "; ".join(warnings), scope))
        else:
            results.append(CheckResult("A5", STATUS_OK, observed, threshold, "",
                                       "well occupancy matches the layout", scope))
    return results


def check_whitelist_geometry(layout) -> CheckResult:
    """A6: no duplicate sequence per round, minimum Hamming distance at least
    ``barcode_layout.min_hamming``, barcode length equal to the read window."""
    problems, observed = [], {}
    for rnd in ROUNDS:
        sequences = [row.sequence for row in _round_rows(layout, rnd)]
        repeated = sorted({s for s in sequences if sequences.count(s) > 1})
        if repeated:
            problems.append(f"Round {rnd} repeats {', '.join(repeated[:5])}")
        distance = barcode_layout.minimum_hamming(sorted(set(sequences))) if sequences else 0
        observed[f"round{rnd}_min_hamming"] = distance
        if distance < layout.min_hamming:
            problems.append(f"Round {rnd} minimum Hamming distance {distance} is below "
                            f"barcode_layout.min_hamming {layout.min_hamming}")
        start, end = layout.read_structure.rounds[rnd]
        if sequences and len(sequences[0]) != end - start:
            problems.append(f"Round {rnd} barcodes are {len(sequences[0])} nt but the read window "
                            f"is {end - start} nt")
    if problems:
        return CheckResult("A6", STATUS_ERROR, observed, layout.min_hamming,
                           "correct barcode_layout.round<N>.sets or barcode_layout.min_hamming",
                           "; ".join(problems))
    return CheckResult("A6", STATUS_OK, observed, layout.min_hamming, "", "whitelist geometry valid")


def check_orientation(barcode_reads: Sequence[bytes], layout,
                      options: Mapping[str, Any]) -> list[CheckResult]:
    """A7 per round: exact matches to the whitelist against matches to its
    reverse complement (same ratio rule as A2)."""
    results = []
    n_reads = len(barcode_reads)
    minimum, ratio = options["min_linker_score"], options["min_orientation_ratio"]
    for rnd in ROUNDS:
        counter = _window_counts(barcode_reads, layout.read_structure.rounds[rnd])
        forward_set = {row.sequence for row in _round_rows(layout, rnd)}
        reverse_set = {_reverse_complement(s) for s in forward_set} - forward_set
        forward = sum(counter.get(s.encode("ascii"), 0) for s in forward_set) / max(n_reads, 1)
        reverse = sum(counter.get(s.encode("ascii"), 0) for s in reverse_set) / max(n_reads, 1)
        observed = {"forward": forward, "reverse_complement": reverse}
        threshold = {"min_linker_score": minimum, "min_orientation_ratio": ratio}
        message = (f"exact whitelist fraction {forward:.3f}, reverse-complement fraction "
                   f"{reverse:.3f}")
        if forward >= minimum and forward >= ratio * reverse:
            results.append(CheckResult("A7", STATUS_OK, observed, threshold, "", message,
                                       f"round {rnd}"))
        else:
            results.append(CheckResult(
                "A7", STATUS_ERROR, observed, threshold,
                f"check barcode_layout.round{rnd}.sets (reverse-complemented set file?) and "
                "barcode_layout.read_structure",
                message + f"; need >= {minimum:g} and >= {ratio:g} x the reverse complement",
                f"round {rnd}"))
    return results


# --------------------------------------------------------------------------
# A8, A8b: cross-arm checks (gRNA Step 2)
# --------------------------------------------------------------------------


def _reduced_whitelist(layout) -> dict[int, dict[str, tuple[int, int]]]:
    return {rnd: {row.sequence: (row.bci, row.wind) for row in _round_rows(layout, rnd)}
            for rnd in ROUNDS}


def check_cross_arm_identity(grna_layout, gex_layout) -> CheckResult:
    """A8: the gRNA layout equals the GEX Step 1a layout (whitelist identity,
    allowed and excluded Round-1 wells); against a legacy Step 1a the reduced
    comparison (per-round sequence -> (bci, wind), spans, allowed wells)."""
    problems = []
    if getattr(gex_layout, "legacy", False):
        if _reduced_whitelist(grna_layout) != _reduced_whitelist(gex_layout):
            problems.append("per-round {sequence: (bci, wind)} differ from the legacy Step 1a")
        g, x = grna_layout.read_structure, gex_layout.read_structure
        if (g.umi, dict(g.rounds)) != (x.umi, dict(x.rounds)):
            problems.append("read-structure spans differ")
        observed = {"mode": "legacy reduced comparison"}
    else:
        if grna_layout.whitelist_identity != gex_layout.whitelist_identity:
            problems.append(f"whitelist_identity {grna_layout.whitelist_identity} differs from "
                            f"Step 1a {gex_layout.whitelist_identity}")
        if grna_layout.excluded_round1_winds() != gex_layout.excluded_round1_winds():
            problems.append("libraries[].excluded_round1_wells differ from Step 1a")
        observed = {"mode": "identity", "whitelist_identity": grna_layout.whitelist_identity}
    if grna_layout.allowed_round1_winds() != gex_layout.allowed_round1_winds():
        problems.append("the allowed Round-1 wells (samples) differ from Step 1a")
    if problems:
        return CheckResult("A8", STATUS_ERROR, observed, "equal to the GEX Step 1a layout",
                           "use the same barcode_layout and samples for both arms, or re-run Step 1a",
                           "; ".join(problems))
    return CheckResult("A8", STATUS_OK, observed, "equal to the GEX Step 1a layout", "",
                       "gRNA layout equals the GEX Step 1a layout")


def _triple_share(triples: Mapping[tuple, int], present: Mapping[tuple, int], above: int) -> float:
    total = sum(triples.values())
    if not total:
        return 0.0
    return sum(count for triple, count in triples.items()
               if present.get(tuple(triple), 0) > above) / total


def _round1_rotation(firsts: Iterable[str], layout=None) -> tuple[dict[str, str], int]:
    """Map each observed Round-1 sequence to a sequence of a *different*
    Round-1 well (A8b chance estimate) and return ``(rotation, n_wells)``.

    Round 1 carries two barcodes per well (T and R). Permuting sequences
    rather than wells would map a T barcode onto the R barcode of the same
    well, i.e. onto the same cells, so the permutation runs over well indices:
    the wells covered by the observed sequences are sorted and each sequence
    goes to the sequence of the next covered well with the same primer type
    (``stype``); when that well has no row of the type, to its first sequence.
    Sequences the layout does not know (or every sequence when ``layout`` is
    None) count as a well of their own.
    """
    info = {}
    by_well: dict[tuple, list] = {}
    if layout is not None:
        for row in _round_rows(layout, 1):
            info[row.sequence] = (("w", row.wind), row.stype)
            by_well.setdefault(("w", row.wind), []).append((row.stype, row.sequence))
    firsts = sorted(set(firsts))
    for first in firsts:
        if first not in info:
            info[first] = (("s", first), "")
            by_well.setdefault(("s", first), []).append(("", first))
    wells = sorted({info[first][0] for first in firsts})
    position = {well: i for i, well in enumerate(wells)}
    rotation = {}
    for first in firsts:
        well, stype = info[first]
        own = sorted(seq for kind, seq in by_well[well] if kind == stype)
        target = wells[(position[well] + 1) % len(wells)]
        candidates = (sorted(seq for kind, seq in by_well[target] if kind == stype)
                      or sorted(seq for _, seq in by_well[target]))
        rotation[first] = candidates[own.index(first) % len(candidates)]
    return rotation, len(wells)


def _a8b_old_fields(grna_triples: Mapping[tuple, int], gex_counts: Mapping[tuple, int],
                    gex_threshold: int, layout) -> dict[str, Any]:
    """The share-based A8b fields of the retired rule, recorded but no longer
    judged (DESIGN.md 18.6 item 8): the share of gRNA calibration reads on
    cell-level GEX triples, the same share with Round 1 permuted over wells
    (``_round1_rotation``) and ``e = (share - chance) / (1 - chance)``.
    With fewer than two covered Round-1 wells only ``round1_wells`` is set."""
    rotate, n_wells = _round1_rotation({triple[0] for triple in grna_triples}, layout)
    observed: dict[str, Any] = {"share": None, "permuted_share": None, "chance": None,
                                "chance_corrected_share": None, "round1_wells": n_wells}
    if not grna_triples or n_wells < 2:
        return observed
    permuted: dict[tuple, int] = {}
    for triple, count in grna_triples.items():
        key = (rotate[triple[0]],) + tuple(triple[1:])
        permuted[key] = permuted.get(key, 0) + count
    share = _triple_share(grna_triples, gex_counts, gex_threshold)
    chance = _triple_share(permuted, gex_counts, gex_threshold)
    observed.update({"share": share, "permuted_share": chance, "chance": chance,
                     "chance_corrected_share": chance_corrected_share(share, chance)})
    return observed


A8B_OLD_FIELDS = ("share", "permuted_share", "chance", "chance_corrected_share", "round1_wells")


def check_arm_concordance(grna_triples: Mapping[tuple, int], gex_counts: Any,
                          cfg: Mapping | None = None, *,
                          gex_threshold: int | None = None, layout=None, library: str = "",
                          grna_threshold: int | None = None, cell_bound: float | None = None,
                          cell_bound_source: str = "",
                          others: Sequence[Mapping[str, Any]] | None = None) -> CheckResult:
    """A8b: do the guide calibration sample and the GEX Step 1a calibration
    table of the library come from the same cells (DESIGN.md 18.6)?

    Both tables are collapsed from sequence triples to well triples (``layout``
    maps each sequence to its well; the Round-1 T and R sequences of a well are
    one well; a sequence the layout does not know is left out; without a
    layout every distinct sequence of a round is a well of its own). The GEX
    set holds the well triples with a sequence triple above the GEX
    calibration threshold (``gex_threshold``, default the calibration's
    ``threshold``). Two guide sets, always both: set D, the well triples with
    a sequence triple above the guide sample's own threshold
    (``grna_threshold``, default ``barcode_decoder.calibration_threshold`` of
    the sample); set R, the top ``min(n_a, n)`` well triples of the sample by
    reads (``pairing_ranked``). Each is judged by ``pairing_set_statistic``
    against the library's ``cell_bound`` (``library_cell_bound``), and set R
    is compared with the GEX calibration of every other library of the run
    (``others``: mappings with ``library``, ``calibration`` (or ``counts`` and
    ``threshold``), ``layout``, ``cell_bound``, ``cell_bound_source``; or with
    ``library`` and ``skipped`` naming why that comparison was not made).
    ``others`` None means no other library was given; an empty list is a run
    of one library. The decision is ``pairing_decision``.

    Status at Step 2: error stops; ``insufficient`` is a warning (the check
    sees fixed samples and cannot decide on very large libraries; B4 judges
    the full data at Step 5); a set larger than the cell bound is a warning
    with the reason ``sets_exceed_cell_bound`` whatever the evidence. The
    share-based fields of the retired rule stay recorded (``_a8b_old_fields``)
    and decide nothing.
    """
    options = _options(cfg)
    if gex_threshold is None:
        gex_threshold = int(getattr(gex_counts, "threshold", 0) or 0)
    gex_counts = getattr(gex_counts, "counts", gex_counts)
    if grna_threshold is None:
        grna_threshold = getattr(grna_triples, "threshold", None)
    grna_triples = getattr(grna_triples, "counts", grna_triples)
    if grna_threshold is None:
        try:
            grna_threshold = int(barcode_decoder.calibration_threshold(grna_triples.values()))
        except barcode_decoder.CalibrationError:
            grna_threshold = None          # an empty sample: set D is empty
    old = _a8b_old_fields(grna_triples, gex_counts, gex_threshold, layout)
    tables = [(other, getattr(other.get("calibration"), "counts", other.get("counts")))
              for other in others or () if not other.get("skipped")]
    # Without a layout one map over every table, so a sequence is the same well in all of them.
    lookup = _sequence_wells(layout, gex_counts, grna_triples, *(counts for _, counts in tables))
    gex_cells = _collapse_sequence_triples(gex_counts, lookup, gex_threshold)
    guide = _collapse_sequence_triples(grna_triples, lookup, grna_threshold)
    a = [well for well, (_, above) in gex_cells.items() if above]
    reads = {well: total for well, (total, _) in guide.items()}
    detected = [well for well, (_, above) in guide.items() if above]
    names = dict(PAIRING_NAMES["A8b"])
    comparisons = []
    skipped = [{"library": str(other["library"]), "reason": str(other["skipped"])}
               for other in others or () if other.get("skipped")]
    for other, counts in tables:
        calibration = other.get("calibration")
        threshold = int(getattr(calibration, "threshold", other.get("threshold", 0)) or 0)
        other_layout = other.get("layout")
        other_lookup = lookup if other_layout is None else _sequence_wells(other_layout)
        other_cells = _collapse_sequence_triples(counts, other_lookup, threshold)
        other_a = [well for well, (_, above) in other_cells.items() if above]
        comparisons.append({"library": str(other["library"]), "direction": "guide_arm_against_other_gex",
                            "gex": other_a, "guide": pairing_ranked(reads, len(other_a)),
                            "cell_bound": other.get("cell_bound"),
                            "cell_bound_source": str(other.get("cell_bound_source") or "")})
    run_state = ("not_given" if others is None else "one_library" if not others
                 else "compared" if comparisons else "all_skipped")
    threshold = {"pairing_alpha": options["pairing_alpha"], "gex_count_above": gex_threshold,
                 "guide_count_above": grna_threshold,
                 "retired_keys_not_judged": {key: options[key] for key in
                                             ("min_arm_concordance", "warn_arm_concordance")}}
    return _pairing_check(
        "A8b", library, a, {"D": detected, "R": pairing_ranked(reads, len(a))}, comparisons, skipped,
        run_state, options, cell_bound, cell_bound_source, names, old, A8B_OLD_FIELDS, threshold)


def gex_process_dir(cfg: Mapping, library: str) -> str | None:
    """Step 1a ``process`` directory of a library (``barcode_extraction.
    step1a_process_template``, default ``{output_dir}/gex_{library}/process``)."""
    paths = cfg.get("paths") if isinstance(cfg.get("paths"), Mapping) else {}
    output_dir = paths.get("output_dir")
    if not output_dir:
        return None
    extraction = cfg.get("barcode_extraction") if isinstance(cfg.get("barcode_extraction"), Mapping) else {}
    template = extraction.get("step1a_process_template") or "{output_dir}/gex_{library}/process"
    return str(template).format(output_dir=output_dir, library=library)


def step1a_unfinished(cfg: Mapping, library: str) -> str | None:
    """Why the GEX Step 1a of ``library`` has not finished, or None.

    The gRNA arm of the detector is held on Step 1a as Step 2 is (DESIGN.md
    18.4 item 13; ``submit/submit_step2_barcodes.sh``): with
    ``barcode_extraction.require_step1a_contract`` (default true), a native
    Step 1a ``process`` directory (``run_definition.json``) without
    ``barcode_calibration.tsv.gz`` has not finished. A ``process`` directory
    that holds neither ``run_definition.json`` nor a Parse
    ``run_proc_def.json`` is a Step 1a still in its first stage. An absent
    directory is not a hold: the cross-arm checks are then ``skipped``.
    """
    extraction = cfg.get("barcode_extraction") if isinstance(cfg.get("barcode_extraction"), Mapping) else {}
    if extraction.get("require_step1a_contract", True) is False:
        return None
    folder = gex_process_dir(cfg, library)
    if folder is None or not Path(folder).is_dir():
        return None
    folder = Path(folder)
    native = (folder / barcode_layout.RUN_DEFINITION_NAME).is_file()
    if not native and not (folder / barcode_layout.LEGACY_RUN_DEFINITION_NAME).is_file():
        return (f"{folder} holds no {barcode_layout.RUN_DEFINITION_NAME}: GEX Step 1a of {library} "
                "has not finished preprocessing")
    if native and not (folder / "barcode_calibration.tsv.gz").is_file():
        return (f"{folder / 'barcode_calibration.tsv.gz'} is missing although "
                f"{folder / barcode_layout.RUN_DEFINITION_NAME} exists: GEX Step 1a of {library} did not finish")
    return None


# --------------------------------------------------------------------------
# Pairing statistic of A8b and B4 (DESIGN.md 18.6)
# --------------------------------------------------------------------------

PAIRING_SETS = ("D", "R")
# The config key (and rule) behind each cell-bound source of gex_cell_calling.
CELL_BOUND_SOURCE_KEYS = {
    "loaded_cells": "libraries[].loaded_cells or cell_calling.loaded_cells_per_sublibrary",
    "expected_cells": "cell_calling.expected_cells_per_sublibrary (bound = 3 x expected cells)",
    "max_cells": "cell_calling.max_cells_per_sublibrary",
    "none": "no source: set libraries[].loaded_cells",
}
PAIRING_NAMES = {
    "B4": {"gex": "GEX cells", "D": "barcodes with a detected guide",
           "R": "top guide barcodes by guide UMIs", "step": "Step 5",
           "set_gex": "cells", "set_D": "detected_guide", "set_R": "top_guide_umis"},
    "A8b": {"gex": "GEX calibration cells", "D": "guide calibration cells",
            "R": "top guide barcodes of the calibration sample", "step": "Step 2",
            "set_gex": "calibration_cells", "set_D": "guide_calibration_cells", "set_R": "top_guide_reads"},
}
INSUFFICIENT_REASONS = {
    "no_gex_barcode": "the GEX side holds no barcode",
    "no_guide_barcode": "the guide arm has no barcode in this set",
    "no_cell_bound": "no cell bound is declared; set libraries[].loaded_cells",
    "space_not_above_cell_bound": "the cell bound is not below the effective barcode space",
    "evidence_between_levels": "too few barcodes in common to tell",
}
# DESIGN 18.6 item 6 (stated in the A8b message and docs/AUTO_DETECTION.md).
A8B_SAMPLE_LIMIT = ("at Step 2 this is a warning, not a stop: the check sees fixed samples (1,000,000 GEX and "
                    "200,000 guide records) and cannot decide above roughly 200,000-300,000 cells per "
                    "sublibrary; check B4 judges the full data at Step 5")


def cell_bound_key(source: str | None) -> str:
    """The config key(s) behind a cell-bound source (``CELL_BOUND_SOURCE_KEYS``)."""
    parts = [part for part in str(source or "none").split(",") if part]
    return "; ".join(CELL_BOUND_SOURCE_KEYS.get(part, part) for part in parts) or CELL_BOUND_SOURCE_KEYS["none"]


def key_wells(key: Any) -> tuple[int, int, int]:
    """Well triple of a cell key ``w1_w2_w3`` or ``<position>_w1_w2_w3``."""
    parts = str(key).split("_")
    if len(parts) not in (3, 4) or not all(part.isdigit() for part in parts):
        raise DetectionError(f"barcode key {key!r} is not of the form w1_w2_w3 or <position>_w1_w2_w3")
    return int(parts[-3]), int(parts[-2]), int(parts[-1])


def _sequence_wells(layout, *tables: Mapping[tuple, int] | None) -> list[dict[str, int]]:
    """Per round, sequence -> well index (Round 1: T and R to one well). Without
    a layout each distinct sequence of the round over all ``tables`` is a well
    of its own (in sorted order), so every table is read with one map."""
    if layout is not None:
        return [{row.sequence: int(row.wind) for row in _round_rows(layout, rnd)} for rnd in ROUNDS]
    return [{sequence: index for index, sequence in
             enumerate(sorted({str(t[r]) for table in tables for t in (table or {})}), 1)}
            for r in range(3)]


def _collapse_sequence_triples(counts: Mapping[tuple, int] | None, lookup: Sequence[Mapping[str, int]],
                               threshold: int | None) -> dict[tuple[int, int, int], tuple[int, bool]]:
    """``{well triple: (summed count, some sequence triple above threshold)}``
    with the map of ``_sequence_wells``; sequences it does not know are left out."""
    counts = counts or {}
    wells: dict[tuple[int, int, int], tuple[int, bool]] = {}
    for triple, count in counts.items():
        try:
            well = (lookup[0][str(triple[0])], lookup[1][str(triple[1])], lookup[2][str(triple[2])])
        except KeyError:
            continue
        total, above = wells.get(well, (0, False))
        wells[well] = (total + int(count), above or (threshold is not None and count > threshold))
    return wells


def pairing_ranked(scores: Mapping[tuple, float], n: int) -> list[tuple[int, int, int]]:
    """Set R: the top ``min(n, len(scores))`` well triples by score (reads or
    guide UMIs), descending; ties by the well triple ascending (the order of
    the zero-padded key)."""
    order = sorted(scores, key=lambda well: (-float(scores[well]), tuple(well)))
    return order[:max(0, min(int(n), len(order)))]


def _wells_array(triples: Any) -> np.ndarray:
    """Distinct well triples as an ``(n, 3)`` int64 array."""
    rows = triples if isinstance(triples, np.ndarray) else list(triples)
    array = np.asarray(rows, dtype=np.int64).reshape(-1, 3)
    return np.unique(array, axis=0) if len(array) else array


def _poisson_interval(k: int, tail: float) -> tuple[float, float]:
    """Exact two-sided Poisson interval of a count ``k``, ``tail`` on each side."""
    from scipy.stats import chi2
    low = 0.0 if k == 0 else float(chi2.ppf(tail, 2 * k)) / 2.0
    return low, float(chi2.ppf(1.0 - tail, 2 * k + 2)) / 2.0


def pairing_set_statistic(gex_wells: Any, guide_wells: Any, cell_bound: float | None, *,
                          level: float, cell_bound_source: str = "") -> dict[str, Any]:
    """The set statistic of A8b and B4 (DESIGN.md 18.6 item 1) on a GEX set A
    and a guide set B of well triples (duplicates collapse).

    ``k = |A and B|``; chance ``mu0 = n_a n_b p_1 p_2 p_3`` with
    ``p_r = sum over wells of a_r(w) b_r(w)`` (shares of A and of B in well w
    of round r); ``M = max(cell_bound, n_a, n_b)``; the least overlap of a
    correct pairing ``mu1 = n_a n_b / M``; evidence
    ``W = k ln(mu1 / mu0) - (mu1 - mu0)`` (``-mu1`` when ``mu0 = 0`` and
    ``k = 0``; unbounded when ``mu0 = 0`` and ``k > 0``, recorded as
    ``evidence_unbounded``). ``level`` is the error bound of this comparison:
    ok when ``W >= ln(1 / level)``, error when ``W <= -ln(1 / level)``,
    otherwise insufficient -- also, with ``W = 0``, when a set is empty, no
    cell bound is given or ``mu1 <= mu0`` (``insufficient_reason``). The lift
    ``k / mu0`` carries its exact Poisson interval with ``level`` in each
    tail. Values that do not exist are None, never NaN.
    """
    a, b = _wells_array(gex_wells), _wells_array(guide_wells)
    n_a, n_b = int(len(a)), int(len(b))
    k, mu0, p = 0, 0.0, None
    if n_a and n_b:
        size = int(max(a.max(), b.max())) + 1
        code_a = (a[:, 0] * size + a[:, 1]) * size + a[:, 2]
        code_b = (b[:, 0] * size + b[:, 1]) * size + b[:, 2]
        k = int(np.intersect1d(code_a, code_b, assume_unique=True).size)
        p = [float((np.bincount(a[:, r], minlength=size) / n_a) @ (np.bincount(b[:, r], minlength=size) / n_b))
             for r in range(3)]
        mu0 = n_a * n_b * p[0] * p[1] * p[2]
    record = pairing_evidence(k, n_a, n_b, mu0, cell_bound, level=level, cell_bound_source=cell_bound_source)
    record.update({"round_match_probability": p,
                   "effective_space": 1.0 / (p[0] * p[1] * p[2]) if mu0 > 0 else None})
    return record


def pairing_evidence(k: int, n_a: int, n_b: int, mu0: float, cell_bound: float | None, *,
                     level: float, cell_bound_source: str = "") -> dict[str, Any]:
    """The part of ``pairing_set_statistic`` that works on counts: from the
    overlap ``k``, the set sizes, the chance overlap ``mu0`` and the cell
    bound, the floor ``mu1``, the evidence ``W``, the lift with its interval
    and the status at ``level`` (DESIGN.md 18.6 item 1)."""
    k, n_a, n_b, mu0 = int(k), int(n_a), int(n_b), float(mu0)
    needed = math.log(1.0 / level)
    bound = None
    if cell_bound is not None and isinstance(cell_bound, (int, float, np.integer, np.floating)) \
            and math.isfinite(float(cell_bound)) and float(cell_bound) > 0:
        bound = float(cell_bound)
    record: dict[str, Any] = {
        "n_a": n_a, "n_b": n_b, "overlap": k, "chance_overlap": mu0, "round_match_probability": None,
        "effective_space": None, "cell_bound": bound, "cell_bound_source": str(cell_bound_source or "none"),
        "cell_bound_key": cell_bound_key(cell_bound_source), "cells_assumed_at_most": None,
        "min_overlap_if_same_cells": None, "lift": None, "lift_interval": None,
        "interval_level": 1.0 - 2.0 * level, "lift_floor": None, "evidence": 0.0, "evidence_log10": 0.0,
        "evidence_unbounded": False, "evidence_needed": needed, "evidence_needed_log10": needed / math.log(10),
        "level": level, "implied_cells": n_a * n_b / k if k else None, "shared_needed": None,
        "status": STATUS_INSUFFICIENT, "insufficient_reason": None,
    }
    if mu0 > 0:
        low, high = _poisson_interval(k, level)
        record.update({"lift": k / mu0, "lift_interval": [low / mu0, high / mu0]})
    if not n_a:
        record["insufficient_reason"] = "no_gex_barcode"
        return record
    if not n_b:
        record["insufficient_reason"] = "no_guide_barcode"
        return record
    if bound is None:
        record["insufficient_reason"] = "no_cell_bound"
        return record
    most = max(bound, n_a, n_b)
    mu1 = n_a * n_b / most
    record.update({"cells_assumed_at_most": most, "min_overlap_if_same_cells": mu1,
                   "lift_floor": mu1 / mu0 if mu0 > 0 else None})
    if not mu1 > mu0:
        record["insufficient_reason"] = "space_not_above_cell_bound"
        return record
    if mu0 <= 0:
        record["shared_needed"] = 1.0
        if k > 0:
            record.update({"evidence": None, "evidence_log10": None, "evidence_unbounded": True,
                           "status": STATUS_OK})
            return record
        evidence = -mu1
    else:
        evidence = k * math.log(mu1 / mu0) - (mu1 - mu0)
        record["shared_needed"] = (needed + mu1 - mu0) / math.log(mu1 / mu0)
    record.update({"evidence": evidence, "evidence_log10": evidence / math.log(10)})
    if evidence >= needed:
        record["status"] = STATUS_OK
    elif evidence <= -needed:
        record["status"] = STATUS_ERROR
    else:
        record["insufficient_reason"] = "evidence_between_levels"
    return record


def _upper(record: Mapping[str, Any]) -> float:
    interval = record.get("lift_interval")
    return interval[1] if interval else math.inf


def _lower(record: Mapping[str, Any]) -> float | None:
    interval = record.get("lift_interval")
    return interval[0] if interval else None


def pairing_decision(sets: Mapping[str, Mapping[str, Any]],
                     comparisons: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    """Decision of DESIGN.md 18.6 item 4 from the declared pairing's sets D and
    R and the run-level comparisons on set R (each with ``library``,
    ``direction`` and the fields of ``pairing_set_statistic``).

    error: set R is error, or another library is ok on set R and its lift
    interval lies wholly above the declared pairing's (a swap). Otherwise ok
    when set D or set R is ok, with a warning when set D is error although set
    R is ok, and one per other library that is also ok without lying wholly
    above (shared barcodes). Otherwise insufficient.
    """
    d, r = sets["D"], sets["R"]
    ok_others = [row for row in comparisons if row["status"] == STATUS_OK]
    swaps = [row for row in ok_others
             if _lower(row) is not None and _lower(row) > _upper(r)]
    # The guide-arm direction first (the comparison A8b and B4 share), then the larger lower bound.
    swaps.sort(key=lambda row: (row["direction"] != "guide_arm_against_other_gex", -(_lower(row) or 0.0)))
    warnings_: list[dict[str, Any]] = []
    if r["status"] == STATUS_ERROR or swaps:
        decision = STATUS_ERROR
        # A swap is named whenever one is seen, also when set R is error by itself.
        reason = "swap" if swaps else "set_r_error"
    elif STATUS_OK in (d["status"], r["status"]):
        decision, reason = STATUS_OK, None
        if d["status"] == STATUS_ERROR:
            warnings_.append({"reason": "set_d_error_set_r_ok", "library": None})
        # One warning per other library (B4 sees a library in both directions;
        # the first direction is named, every direction stays in the run-level rows).
        warned: set[str] = set()
        for row in ok_others:
            if row["library"] in warned:
                continue
            warned.add(row["library"])
            warnings_.append({"reason": "shared_barcodes", "library": row["library"],
                              "direction": row["direction"]})
    else:
        decision, reason = STATUS_INSUFFICIENT, None
    return {"decision": decision, "error_reason": reason, "swaps": swaps, "warnings": warnings_,
            "insufficient_reason": r.get("insufficient_reason") if decision == STATUS_INSUFFICIENT else None}


def _distinct(names: Iterable[str]) -> list[str]:
    """``names`` without repeats, in first-seen order."""
    return list(dict.fromkeys(names))


def _fmt(value: Any, digits: int = 2) -> str:
    if value is None:
        return "undefined"
    if isinstance(value, float) and math.isinf(value):
        return "unbounded"
    return f"{float(value):.{digits}f}"


def _evidence_text(record: Mapping[str, Any]) -> str:
    if record.get("evidence_unbounded"):
        return "unbounded (no overlap is possible by chance)"
    return _fmt(record.get("evidence_log10"))


def _interval_text(record: Mapping[str, Any], digits: int = 2) -> str:
    interval = record.get("lift_interval")
    if not interval:
        return f"lift {_fmt(record.get('lift'), digits)}"
    coverage = 100.0 * float(record["interval_level"])
    return (f"lift {_fmt(record.get('lift'), digits)} ({coverage:.4g} % interval "
            f"{_fmt(interval[0], digits)} to {_fmt(interval[1], digits)})")


def _bound_text(record: Mapping[str, Any]) -> str:
    bound = record.get("cell_bound")
    if bound is None:
        return f"no cell bound ({record.get('cell_bound_key')})"
    return (f"cell bound {bound:.0f} set by {record.get('cell_bound_key')}, cells assumed at most "
            f"{_fmt(record.get('cells_assumed_at_most'), 0)}")


def _set_text(record: Mapping[str, Any], names: Mapping[str, str], name: str) -> str:
    """One set: counts, chance, the floor of a correct pairing, lift, evidence."""
    floor = record.get("min_overlap_if_same_cells")
    empty = {"no_gex_barcode": names["gex"], "no_guide_barcode": names[name]}.get(record.get("insufficient_reason"))
    floor_text = (f"a correct pairing at least {_fmt(floor)}" if floor is not None
                  else f"no floor for a correct pairing: the set holds no {empty}" if empty is not None
                  else "no floor for a correct pairing without a cell bound")
    untested = record.get("insufficient_reason") not in (None, "evidence_between_levels")
    evidence = "not tested" if untested else _evidence_text(record)
    return (f"{record['overlap']} of {record['n_a']} {names['gex']} are among the {record['n_b']} {names[name]}; "
            f"chance gives {_fmt(record['chance_overlap'])}, {floor_text}; {_interval_text(record)}; evidence "
            f"{evidence} (ok at {_fmt(record['evidence_needed_log10'])}, error at "
            f"-{_fmt(record['evidence_needed_log10'])}, in units of ln 10)")


def _insufficient_text(record: Mapping[str, Any]) -> str:
    reason = record.get("insufficient_reason")
    if reason == "space_not_above_cell_bound":
        return (f"the cell bound {_fmt(record.get('cells_assumed_at_most'), 0)} (set by "
                f"{record.get('cell_bound_key')}) is not below the effective barcode space "
                f"{_fmt(record.get('effective_space'), 0)}, which is estimated from the wells the "
                f"{record.get('n_a')} and {record.get('n_b')} barcodes of the two sets occupy: sets this "
                "small or a few heavily used wells make it small, so either the sets are too small to "
                "tell or the cell bound is too high")
    if reason == "evidence_between_levels" and record.get("shared_needed") is not None:
        return (f"too few barcodes in common to tell: {record['overlap']} shared, about "
                f"{record['shared_needed']:.0f} needed for ok with these set sizes (more barcodes on both "
                f"arms raise both numbers; {_bound_text(record)})")
    return INSUFFICIENT_REASONS.get(reason, str(reason))


def _pairing_message(check: str, library: str, sets, decided: Mapping[str, Any], run: Mapping[str, Any],
                     names: Mapping[str, str]) -> tuple[str, str]:
    """``(message, remedy)`` of a pairing check (DESIGN.md 18.6 item 8)."""
    who = f"{check} {library}".rstrip()
    d, r = sets["D"], sets["R"]
    decision = decided["decision"]
    prefix_keys = (f"libraries[].gex_prefix and libraries[].grna_prefix of {library}" if library
                   else "libraries[].gex_prefix and libraries[].grna_prefix")
    if decision == STATUS_ERROR and decided["error_reason"] == "swap":
        other = decided["swaps"][0]
        guide_side = other["direction"] != "gex_arm_against_other_guide"
        arm, key = (("guide arm", "libraries[].grna_prefix") if guide_side
                    else ("GEX arm", "libraries[].gex_prefix"))
        others = ", ".join(_distinct(row["library"] for row in decided["swaps"]))
        message = (f"{who}: the {arm} of {library} matches the "
                   f"{'GEX' if guide_side else 'guide'} arm of {others} ({other['overlap']} of {other['n_a']} "
                   f"cells, {_interval_text(other)}, evidence {_evidence_text(other)}), wholly above its own "
                   f"({r['overlap']} of {r['n_a']}, {_interval_text(r)}, evidence {_evidence_text(r)}). ")
        remedy = f"check {key} of {library} and {other['library']}"
        if r["status"] == STATUS_OK:
            # The declared pairing is ok by itself: swapped prefixes are not the only cause.
            message += (f"Set R of the declared pairing is itself ok, so either the {arm}s of {library} and "
                        f"{other['library']} are paired with the wrong libraries, or the two sublibraries hold "
                        f"the same cells (one sublibrary listed twice, or a cell call of one with more "
                        f"non-cells than the other)")
            remedy += f", and whether {library} and {other['library']} are the same sublibrary listed twice"
        else:
            message += f"The {arm}s of {library} and {other['library']} are paired with the wrong libraries"
        return message + "." + run["text"], remedy
    if decision == STATUS_ERROR:
        floor = r.get("lift_floor")
        boundary = ((floor - 1.0) / math.log(floor)) if floor and floor > 1 else None
        message = (f"{who}: the GEX arm and the guide arm do not come from the same cells. Set R: "
                   f"{_set_text(r, names, 'R')}; {_bound_text(r)}")
        if boundary is not None:
            message += f"; a correct pairing needs a lift of about {boundary:.1f} or more"
        message += f". Set D: {_set_text(d, names, 'D')}"
        remedy = f"check {prefix_keys}"
        low = _lower(r)
        if low is not None and low > 1.0:
            message += (". The overlap is above chance (its lift interval excludes 1) but below what the same "
                        "cells would give: contamination between sublibraries or a wrong cell bound can cause "
                        "this as well as swapped prefixes")
            remedy += f", the cell bound ({r.get('cell_bound_key')}) and contamination between sublibraries"
        return message + "." + run["text"], remedy
    if decision == STATUS_OK:
        lead = "D" if d["status"] == STATUS_OK else "R"
        rest = "R" if lead == "D" else "D"
        message = (f"{who}: pairing confirmed. Set {lead}: {_set_text(sets[lead], names, lead)}; "
                   f"{_bound_text(sets[lead])}. Set {rest} ({sets[rest]['status']}): "
                   f"{_set_text(sets[rest], names, rest)}")
        notes = []
        for item in decided["warnings"]:
            if item["reason"] == "set_d_error_set_r_ok":
                notes.append(f"WARNING: set D is error (evidence {_evidence_text(d)}) although set R is ok "
                             f"(evidence {_evidence_text(r)})")
            elif item["reason"] == "shared_barcodes":
                row = next(row for row in run["rows"] if row["library"] == item["library"]
                           and row["direction"] == item["direction"])
                notes.append(f"WARNING: library {row['library']} is also ok on set R ({row['overlap']} of "
                             f"{row['n_a']}, {_interval_text(row)}) without lying wholly above the declared "
                             "pairing: the sublibraries share barcodes, for example by index hopping or "
                             "carry-over")
        message += "".join(". " + note for note in notes)
        remedy = ("check the sublibraries named above for shared barcodes (index hopping, carry-over)"
                  if notes else "")
        return message + "." + run["text"], remedy
    message = (f"{who}: the pairing of the GEX and guide arms could not be verified. Set D: "
               f"{_set_text(d, names, 'D')} ({_insufficient_text(d) if d['status'] == STATUS_INSUFFICIENT else d['status']}). "
               f"Set R: {_set_text(r, names, 'R')}. {_insufficient_text(r)[:1].upper()}{_insufficient_text(r)[1:]}")
    remedy = (f"sequence the guide arm deeper, check the cell bound ({r.get('cell_bound_key')}) and {prefix_keys}")
    return message + "." + run["text"], remedy


def _run_level(comparisons: list[dict[str, Any]], skipped: list[dict[str, str]], state: str, alpha: float,
               declared: Mapping[str, Any]) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Statistics of the run-level comparisons on set R, judged at
    ``alpha / (2 x number of comparisons)``; returns the rows and the record."""
    m = len(comparisons)
    level = alpha / (2.0 * m) if m else None
    rows = []
    for item in comparisons:
        row = pairing_set_statistic(item["gex"], item["guide"], item["cell_bound"], level=level,
                                    cell_bound_source=item["cell_bound_source"])
        row.update({"library": item["library"], "direction": item["direction"]})
        rows.append(row)

    def rank(row):
        return (row["lift"] if row["lift"] is not None else (math.inf if row["overlap"] else -1.0))
    best = max(rows, key=rank) if rows else None
    ratio = None
    if best is not None and best["lift"] is not None and declared.get("lift"):
        ratio = best["lift"] / declared["lift"]
    record = {
        "state": state, "comparisons": m, "level": level,
        "evidence_needed": math.log(1.0 / level) if level else None,
        "best_other_library": best["library"] if best else None,
        "best_other_direction": best["direction"] if best else None,
        "best_other_lift": best["lift"] if best else None,
        "best_other_lift_interval": best["lift_interval"] if best else None,
        "best_other_status": best["status"] if best else None,
        "lift_ratio": ratio, "skipped": skipped,
        "rows": [{key: row[key] for key in ("library", "direction", "n_a", "n_b", "overlap", "chance_overlap",
                                             "lift", "lift_interval", "interval_level", "evidence",
                                             "evidence_log10", "evidence_unbounded",
                                             "status", "insufficient_reason", "cell_bound",
                                             "cell_bound_source")} for row in rows],
    }
    if state == "one_library":
        text = " Run level: one library in the run, no comparison with other libraries"
    elif state == "not_given":
        text = " Run level: no other library given, no comparison"
    elif not m:
        text = " Run level: every comparison with another library was skipped"
    else:
        text = (f" Run level: {m} comparison(s) on set R at level {level:.3g}; best other library "
                f"{best['library']} ({best['direction']}): {_interval_text(best)}, {best['status']}")
        if ratio is not None:
            text += f", {ratio:.3g} times the declared lift"
    if skipped:
        text += "; skipped: " + "; ".join(f"{item['library']} ({item['reason']})" for item in skipped)
    return rows, dict(record, text=text + ".")


def _pairing_check(check: str, library: str, gex: list, guide_sets: Mapping[str, list],
                   comparisons: list[dict[str, Any]], skipped: list[dict[str, str]], run_state: str,
                   options: Mapping[str, Any], cell_bound, cell_bound_source: str, names: Mapping[str, str],
                   old: Mapping[str, Any], old_fields: Sequence[str], threshold: Mapping[str, Any]) -> CheckResult:
    """Sets D and R, the run level, the decision and the status of A8b or B4."""
    alpha = float(options["pairing_alpha"])
    scope = f"library {library}" if library else ""
    sets = {}
    for name in PAIRING_SETS:
        record = pairing_set_statistic(gex, guide_sets[name], cell_bound, level=alpha / 2.0,
                                       cell_bound_source=cell_bound_source)
        record.update({"set_gex": names["set_gex"], "set_guide": names[f"set_{name}"]})
        sets[name] = record
    rows, run = _run_level(comparisons, skipped, run_state, alpha, sets["R"])
    decided = pairing_decision(sets, rows)
    message, remedy = _pairing_message(check, library, sets, decided, run, names)
    decision = decided["decision"]
    status = decision
    warning_reasons = [item["reason"] for item in decided["warnings"]]
    if decision == STATUS_OK and warning_reasons:
        status = STATUS_WARN
    bound = sets["R"]["cell_bound"]
    if check == "A8b":
        sizes = (sets["D"]["n_a"], sets["D"]["n_b"], sets["R"]["n_b"])
        if bound is not None and any(n > bound for n in sizes):
            status = STATUS_WARN
            warning_reasons.append("sets_exceed_cell_bound")
            message = (f"A8b {library}: the sets are larger than the cell bound ({sizes[0]} GEX calibration "
                       f"cells, {sizes[1]} guide calibration cells, {sizes[2]} top guide barcodes; "
                       f"{_bound_text(sets['R'])}): they are not sets of cells (small barcode space or heavy "
                       f"ambient RNA), so Step 2 does not judge the evidence (decision {decision}); check B4 "
                       f"judges the pairing at Step 5. " + message)
            remedy = f"check the cell bound ({sets['R']['cell_bound_key']}); check B4 at Step 5 decides"
        elif decision == STATUS_INSUFFICIENT:
            status = STATUS_WARN
            warning_reasons.append("insufficient_at_step2")
            message += " " + A8B_SAMPLE_LIMIT[:1].upper() + A8B_SAMPLE_LIMIT[1:] + "."
    elif decision == STATUS_INSUFFICIENT:
        message += " Step 5 stops unless auto_detect.allow_small_input is true."
        remedy += ", or set auto_detect.allow_small_input: true to continue without a verdict of this check"
    observed = dict(old)
    observed.update({
        "not_judged": list(old_fields),
        "decision": decision, "error_reason": decided["error_reason"],
        "warnings": warning_reasons,
        "warning_libraries": [item["library"] for item in decided["warnings"] if item.get("library")],
        "swap_libraries": _distinct(row["library"] for row in decided["swaps"]),
        "insufficient_reason": decided["insufficient_reason"],
        "pairing_alpha": alpha, "level": alpha / 2.0, "evidence_needed": sets["R"]["evidence_needed"],
        "cell_bound": bound, "cell_bound_source": sets["R"]["cell_bound_source"],
        "cell_bound_key": sets["R"]["cell_bound_key"],
        "sets": sets,
        "run_level": {key: value for key, value in run.items() if key != "text"},
    })
    return CheckResult(check, status, observed, dict(threshold), remedy if status != STATUS_OK else "",
                       message, scope)


# --------------------------------------------------------------------------
# A9: arm identity
# --------------------------------------------------------------------------


def _tso_at(read: bytes, tso: bytes, offset: int, tolerance: int, max_edit: int) -> bool:
    """True when ``tso`` aligns to ``read`` starting within ``offset +-
    tolerance`` with edit distance at most ``max_edit`` (free end)."""
    low = max(0, offset - tolerance)
    high = offset + tolerance
    m = len(tso)
    for start in range(low, high + 1):
        window = read[start:start + m]
        if len(window) == m and sum(a != b for a, b in zip(window, tso)) <= max_edit:
            return True
    text = read[low:high + m + max_edit]
    free = high - low
    infinity = m + len(text) + 1
    previous = [0 if j <= free else infinity for j in range(len(text) + 1)]
    for i in range(1, m + 1):
        current = [i] + [infinity] * len(text)
        best = current[0]
        character = tso[i - 1]
        for j in range(1, len(text) + 1):
            value = previous[j - 1] + (character != text[j - 1])
            if previous[j] + 1 < value:
                value = previous[j] + 1
            if current[j - 1] + 1 < value:
                value = current[j - 1] + 1
            current[j] = value
            if value < best:
                best = value
        if best > max_edit:
            return False
        previous = current
    return min(previous) <= max_edit


def grna_tso_fraction(cdna_reads: Sequence[bytes], tso: str = SPLIT_TSO, *,
                      offset: int | None = None, tolerance: int | None = None,
                      max_edit: int | None = None) -> float:
    """Fraction of cDNA reads with ``tso`` at ``offset +- tolerance`` (edit <= ``max_edit``).

    Unset values take the defaults of ``auto_detect.grna_tso_offset``,
    ``grna_tso_offset_tolerance`` and ``grna_tso_max_edit``.
    """
    offset = _spec_default("grna_tso_offset") if offset is None else int(offset)
    tolerance = _spec_default("grna_tso_offset_tolerance") if tolerance is None else int(tolerance)
    max_edit = _spec_default("grna_tso_max_edit") if max_edit is None else int(max_edit)
    reads = cdna_reads[:A9_MAX_READS]
    if not reads:
        return 0.0
    pattern = tso.encode("ascii")
    hits = sum(_tso_at(read, pattern, offset, tolerance, max_edit) for read in reads)
    return hits / len(reads)


def check_arm_identity(cdna_reads: Sequence[bytes], arm: str, cfg: Mapping | None = None) -> CheckResult:
    """A9: the gRNA TSO at the gRNA offset is rare in GEX cDNA reads and common
    in gRNA cDNA reads."""
    options = _options(cfg)
    structure = (cfg or {}).get("grna_structure")
    tso = structure.get("fixed_seq_1", SPLIT_TSO) if isinstance(structure, Mapping) else SPLIT_TSO
    offset = options["grna_tso_offset"]
    tolerance = options["grna_tso_offset_tolerance"]
    fraction = grna_tso_fraction(cdna_reads, str(tso), offset=offset, tolerance=tolerance,
                                 max_edit=options["grna_tso_max_edit"])
    where = (f"offset {offset}+-{tolerance} (auto_detect.grna_tso_offset, "
             "grna_tso_offset_tolerance)")
    if arm == "gex":
        limit = options["max_gex_grna_tso_fraction"]
        ok = fraction < limit
        message = (f"{fraction:.3f} of cDNA reads carry the gRNA TSO at {where}; a GEX "
                   f"library needs < auto_detect.max_gex_grna_tso_fraction {limit:g}")
        remedy = "libraries[].gex_prefix points at a gRNA library: check gex_prefix / grna_prefix"
    else:
        limit = options["min_grna_tso_fraction"]
        ok = fraction >= limit
        message = (f"{fraction:.3f} of cDNA reads carry the gRNA TSO at {where}; a gRNA "
                   f"library needs >= auto_detect.min_grna_tso_fraction {limit:g}")
        remedy = "libraries[].grna_prefix points at a GEX library: check gex_prefix / grna_prefix"
    return CheckResult("A9", STATUS_OK if ok else STATUS_ERROR, fraction, limit,
                       "" if ok else remedy, message)


# --------------------------------------------------------------------------
# Detection run
# --------------------------------------------------------------------------


def load_set_library(cfg: Mapping, config_path: str | os.PathLike | None):
    """Every barcode set of ``paths.barcode_set_dirs`` (default: custom, stock)."""
    translated = pipeline_config.translate_legacy(cfg, config_path)
    block = translated.get("barcode_layout")
    accept = bool(block.get("accept_unpinned_stock", False)) if isinstance(block, Mapping) else False
    return barcode_sets.load_set_library(
        pipeline_config.barcode_set_dirs(translated, config_path), accept_unpinned_stock=accept)


# DESIGN 18.5 item 7: in a kit-style config (splitpipe.kit / chemistry /
# sample_wells) the A-check remedies name the keys the user wrote. Applied in
# order to the remedy text of every A check.
_KIT_STYLE_REMEDY_KEYS = (
    (re.compile(r"barcode_layout\.samples(?: (?:/|or) libraries\[\]\.samples)?"),
     "splitpipe.sample_wells (with libraries[].sample_name)"),
    (re.compile(r"barcode_layout\.read_structure(?: \([^)]*\))?"), "splitpipe.chemistry"),
    (re.compile(r"barcode_layout\.round(?:\d|<N>)\.sets"),
     "splitpipe.kit and splitpipe.chemistry (they select the barcode sets)"),
    (re.compile(r"barcode_layout\.round(\d)\.wells"),
     r"the declared Round-\1 wells (a kit-style config cannot declare them: replace the "
     "splitpipe layout keys by a barcode_layout block, docs/MIGRATING_TO_V3.md)"),
    (re.compile(r"barcode_layout\.(min_hamming|restrict_to_declared_wells)"),
     r"barcode_layout.\1 (only in a barcode_layout block, which replaces the splitpipe layout keys)"),
)


def kit_style_remedy(text: str) -> str:
    """``text`` with the barcode_layout keys replaced by their kit-style counterparts."""
    for pattern, replacement in _KIT_STYLE_REMEDY_KEYS:
        text = pattern.sub(replacement, text)
    return text


def run_detection(cfg: Mapping, config_path: str | os.PathLike | None, library: str, arm: str,
                  fastq_pairs: Sequence[Any], layout, *, set_library=None,
                  gex_process_dir_override: str | os.PathLike | None = None,
                  grna_calibration_sample=None) -> DetectionReport:
    """Run the A checks of one library and arm on a read sample (`_run_a_checks`);
    in a kit-style config the remedies name the kit-style keys (`kit_style_remedy`)."""
    report = _run_a_checks(cfg, config_path, library, arm, fastq_pairs, layout,
                           set_library=set_library,
                           gex_process_dir_override=gex_process_dir_override,
                           grna_calibration_sample=grna_calibration_sample)
    if pipeline_config.is_legacy_layout(cfg):
        report.results[:] = [dataclasses.replace(result, remedy=kit_style_remedy(result.remedy))
                             if result.id.startswith("A") and result.remedy else result
                             for result in report.results]
    return report


def _run_a_checks(cfg: Mapping, config_path: str | os.PathLike | None, library: str, arm: str,
                  fastq_pairs: Sequence[Any], layout, *, set_library=None,
                  gex_process_dir_override: str | os.PathLike | None = None,
                  grna_calibration_sample=None) -> DetectionReport:
    """Run the A checks of one library and arm on a read sample.

    ``set_library`` (default: loaded from ``paths.barcode_set_dirs``) is the
    library of sets A4/A4b compare against. For the gRNA arm, A8/A8b read the
    GEX Step 1a ``process`` directory (``gex_process_dir`` unless overridden);
    when it is absent they are skipped. ``grna_calibration_sample`` lets Step 2
    pass the calibration sample it already read.
    """
    if arm not in pipeline_config.ARMS:
        raise pipeline_config.ConfigError(f"arm must be gex or grna; got {arm!r}")
    options = _options(cfg)
    report = DetectionReport(results=[], summary={}, library=library, arm=arm,
                             enabled=options["enabled"], on_mismatch=options["on_mismatch"],
                             allow_small_input=options["allow_small_input"],
                             auto_detect_overrides=pipeline_config.auto_detect_overrides(cfg))
    if not options["enabled"]:
        report.summary["note"] = "auto_detect.enabled is false: no A check was run"
        return report
    profile = pipeline_config.decoder_profile(cfg, arm)
    sample_options = dict(options, other_pair_records=other_pair_records(layout, options))
    samples = read_detection_sample(fastq_pairs, sample_options)
    results = report.results
    results.extend(check_pairing(samples, arm=arm))
    report.summary.update({
        "pairs": len(samples),
        "records_sampled": [sample.n for sample in samples],
        "pair0_window_first_record": samples[0].window_first_record if samples else None,
        "read_structure": layout.read_structure.name,
        "whitelist_identity": layout.whitelist_identity,
    })
    results.append(check_whitelist_geometry(layout))
    if not samples or not samples[0].n:
        return report
    pair0 = samples[0]
    results.extend(check_lane_correlation(samples, layout, options, arm=arm))
    results.extend(check_read_structure(samples, layout, options, arm=arm))
    results.extend(check_read_lengths(samples, layout, profile, options, arm=arm))
    if set_library is None:
        set_library = load_set_library(cfg, config_path)
    results.extend(check_declared_sets(pair0.barcode, layout, set_library, options))
    results.extend(check_unexplained_barcodes(pair0.barcode, layout, set_library, options))
    results.extend(check_well_occupancy(pair0.barcode, layout, options))
    results.extend(check_orientation(pair0.barcode, layout, options))
    if arm == "grna":
        results.extend(_cross_arm_checks(cfg, library, fastq_pairs, layout, profile,
                                         gex_process_dir_override, grna_calibration_sample,
                                         config_path=config_path))
    results.append(check_arm_identity(pair0.cdna, arm, cfg))
    if arm == "grna":
        # Guide-layout checks A10-A15 on the pooled sample of pair 0 (head and window).
        record = guide_layout_module().check(pair0.cdna, cfg, library=library,
                                             sample_problem=pair0.problem)
        report.summary["guide_layout"] = record
        results.extend(guide_layout_results(record))
    elif step1c_enabled(cfg):
        # Guide reads taken from this GEX library by Step 1c are not checked.
        record = guide_layout_module().not_checked_record(library)
        report.summary["guide_layout"] = record
        results.extend(guide_layout_results(record))
    return report


def guide_layout_module():
    """``scripts/guide_layout.py``, imported on first use (it imports Step 3)."""
    try:
        import scripts.guide_layout as module
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.guide_layout"):
            raise
        import guide_layout as module
    return module


def step1c_enabled(cfg: Mapping) -> bool:
    """``gex_decontamination.step1c.enabled``: Step 1c takes guide reads from the GEX library."""
    block = cfg.get("gex_decontamination") if isinstance(cfg, Mapping) else None
    step1c = block.get("step1c") if isinstance(block, Mapping) else None
    return bool(step1c.get("enabled", False)) if isinstance(step1c, Mapping) else False


# Row statuses of the guide-layout record that are not check statuses.
_GUIDE_LAYOUT_STATUS = {"not_checked": STATUS_SKIPPED, "superseded": STATUS_SKIPPED}
_GUIDE_LAYOUT_OBSERVED = {"A10": "share", "A12": "share", "A13": "share", "A14": "share", "A15": "share"}


def guide_layout_results(record: Mapping[str, Any]) -> list[CheckResult]:
    """The rows of a guide-layout record as check results A10-A15.

    ``not_checked`` and ``superseded`` rows are ``skipped`` (the message says
    which). The A11 measured-loss row observes the loss and both measures and
    carries the measured remedy; its threshold is the stop level
    (``auto_detect.guide_layout_stop_loss``) and the warning level.
    """
    results = []
    remedy = str(record.get("remedy_text") or "")
    changes = record.get("remedy_changes") or {}
    for row in record.get("rows", []):
        status = _GUIDE_LAYOUT_STATUS.get(row["status"], row["status"])
        message = str(row.get("message", ""))
        if row["status"] == "superseded":
            message = (f"superseded by {row.get('superseded_by')} (was {row.get('status_before')}): "
                       + message)
        if row["id"] == "A11" and row.get("reason") in ("measured_loss", "measured_loss_short_reads", ""):
            observed = {key: row.get(key) for key in ("loss", "loss_U", "loss_E", "U_configured",
                                                      "E_configured", "U_winner", "E_winner",
                                                      "recovered_reads", "recovered_exact") if key in row}
            threshold = {"stop": record.get("stop_loss"), "warn": (record.get("params") or {}).get("warn_loss")}
        else:
            observed = row.get(_GUIDE_LAYOUT_OBSERVED.get(row["id"], ""), row.get("reason"))
            threshold = None
        row_remedy = ""
        if status in (STATUS_ERROR, STATUS_WARN, STATUS_INSUFFICIENT):
            if row["id"] == "A11" and row.get("reason") == "measured_loss" and changes:
                row_remedy = remedy
            elif row["id"] == "A10" and status == STATUS_ERROR and changes:
                row_remedy = remedy
            elif row["id"] == "A14" and row.get("reason") == "foreign_reference":
                row_remedy = remedy
        results.append(CheckResult(row["id"], status, observed, threshold, row_remedy, message,
                                   scope="guide layout"))
    return results


def guide_layout_summary(report: DetectionReport) -> dict | None:
    """The compact guide-layout record of a detection report (Step 2 statistics)."""
    summary = getattr(report, "summary", None)
    record = summary.get("guide_layout") if isinstance(summary, Mapping) else None
    return guide_layout_module().stats_record(record) if record else None


def _cross_arm_checks(cfg, library, fastq_pairs, layout, profile, process_dir,
                      calibration_sample, *, config_path=None) -> list[CheckResult]:
    folder = process_dir or gex_process_dir(cfg, library)
    if folder is None or not Path(folder).is_dir():
        reason = f"GEX Step 1a process directory {folder} does not exist"
        return [CheckResult(check_id, STATUS_SKIPPED, None, None, "", reason + "; not evaluated")
                for check_id in ("A8", "A8b")]
    gex_layout = barcode_layout.layout_from_run_definition(folder, cfg)
    results = [check_cross_arm_identity(layout, gex_layout)]
    calibration_path = Path(folder) / "barcode_calibration.tsv.gz"
    if not calibration_path.is_file():
        results.append(CheckResult("A8b", STATUS_SKIPPED, None, None, "",
                                   f"{calibration_path} does not exist; not evaluated"))
        return results
    gex_calibration = barcode_decoder.read_calibration(str(calibration_path))
    if calibration_sample is None:
        barcode_files = [pair.r2 if hasattr(pair, "r2") else pair[1] for pair in fastq_pairs]
        calibration_sample = barcode_decoder.read_calibration_sample(barcode_files, layout, profile)
    bound, source = _library_cell_bound(cfg, layout, library)
    others = _other_gex_calibrations(cfg, library, config_path if process_dir else None)
    for other in others:
        if other.get("skipped"):
            print(f"[A8b] notice: library {library}: the comparison with library {other['library']} is "
                  f"skipped: {other['skipped']}", flush=True)
    results.append(check_arm_concordance(calibration_sample.triples, gex_calibration, cfg,
                                         layout=layout, library=library, cell_bound=bound,
                                         cell_bound_source=source, others=others))
    return results


def _library_cell_bound(cfg: Mapping, layout, library: str) -> tuple[int | None, str]:
    """The library's cell bound from the config (``gex_run_context.library_cell_bound``);
    ``(None, "none")`` when the config gives none or the library is not configured."""
    try:
        import scripts.gex_run_context as gex_run_context
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.gex_run_context"):
            raise
        import gex_run_context
    try:
        return gex_run_context.library_cell_bound(cfg, layout, library)
    except (pipeline_config.ConfigError, AttributeError, KeyError, TypeError) as error:
        print(f"[A8b] notice: library {library}: no cell bound for the pairing check ({error})", flush=True)
        return None, "none"


def _other_gex_calibrations(cfg: Mapping, library: str,
                            config_path: str | os.PathLike | None = None) -> list[dict[str, Any]]:
    """The GEX Step 1a calibration of every other library of the run for the
    A8b run-level comparison; a library whose table is missing is returned
    with ``skipped`` naming the reason. With ``config_path`` (Step 2, which
    resolved the library's own Step 1a directory the same way) the folders come
    from ``barcode_contract.resolve_step1a_process_dir``, otherwise from
    ``gex_process_dir``."""
    others = []
    for name in pipeline_config.library_names(cfg):
        if name == library:
            continue
        if config_path is not None:
            try:
                import scripts.barcode_contract as barcode_contract
            except ModuleNotFoundError as error:
                if error.name not in ("scripts", "scripts.barcode_contract"):
                    raise
                import barcode_contract
            folder = str(barcode_contract.resolve_step1a_process_dir(cfg, Path(config_path), name))
        else:
            folder = gex_process_dir(cfg, name)
        path = Path(folder) / "barcode_calibration.tsv.gz" if folder else None
        if path is None or not path.is_file():
            others.append({"library": name, "skipped": f"its GEX calibration table {path} does not exist"})
            continue
        try:
            other_layout = barcode_layout.layout_from_run_definition(folder, cfg)
            calibration = barcode_decoder.read_calibration(str(path))
        except Exception as error:  # noqa: BLE001 - recorded as a skipped comparison
            others.append({"library": name, "skipped": f"{path} could not be read ({error})"})
            continue
        bound, source = _library_cell_bound(cfg, other_layout, name)
        others.append({"library": name, "calibration": calibration, "layout": other_layout,
                       "cell_bound": bound, "cell_bound_source": source})
    return others


# --------------------------------------------------------------------------
# Post-run assertions B1 and B2
# --------------------------------------------------------------------------


def _stat(stats: Mapping, key: str) -> float:
    if key not in stats:
        raise DetectionError(f"post-run statistics lack {key!r}; the caller must provide it")
    return stats[key]


def baseline_path(layout, arm: str, root: str | os.PathLike | None = None) -> Path:
    base = Path(root) if root is not None else barcode_sets.repository_root() / BASELINE_DIR_RELATIVE
    return base / f"{layout.whitelist_identity}.{arm}.json"


def write_baseline(stats: Mapping, layout, arm: str, *, root: str | os.PathLike | None = None) -> str:
    """Write the B1 baseline of a whitelist and arm (only on explicit request)."""
    valid = _stat(stats, "reads_valid_barcode") / max(_stat(stats, "number_of_reads"), 1)
    payload = {"whitelist_identity": layout.whitelist_identity, "arm": arm,
               "valid_fraction": valid,
               "round_exact_fraction": {str(r): stats.get(f"bc{r}_perfrac") for r in ROUNDS}}
    return _write_atomic(baseline_path(layout, arm, root), json.dumps(payload, indent=2) + "\n")


def check_valid_fraction(stats: Mapping, layout, arm: str, cfg: Mapping | None = None, *,
                         baseline_root: str | os.PathLike | None = None) -> list[CheckResult]:
    """B1: valid-barcode fraction, per-round exact fractions, optional baseline.

    Keys: ``number_of_reads``, ``reads_valid_barcode`` (required);
    ``bc1_perfrac``, ``bc2_perfrac``, ``bc3_perfrac`` or a three-item
    ``perfect_fractions`` list (optional).
    """
    options = _options(cfg)
    total = _stat(stats, "number_of_reads")
    valid = _stat(stats, "reads_valid_barcode") / total if total else 0.0
    minimum = options["min_valid_fraction"][arm]
    results = []
    if valid < minimum:
        results.append(CheckResult(
            "B1", STATUS_ERROR, valid, minimum,
            "run barcode_detect.py on this library; check barcode_layout and the FASTQ inputs",
            f"valid-barcode fraction {valid:.3f} is below auto_detect.min_valid_fraction.{arm} "
            f"{minimum:g}", "valid barcodes"))
    else:
        results.append(CheckResult("B1", STATUS_OK, valid, minimum, "",
                                   f"valid-barcode fraction {valid:.3f}", "valid barcodes"))
    for rnd, fraction in _round_exact_fractions(stats).items():
        threshold = {"min_round_exact_fraction": options["min_round_exact_fraction"],
                     "warn_round_exact_fraction": options["warn_round_exact_fraction"]}
        scope = f"round {rnd}"
        message = f"Round {rnd} exact fraction {fraction:.3f}"
        remedy = f"check barcode_layout.round{rnd}.sets"
        if fraction < options["min_round_exact_fraction"]:
            results.append(CheckResult("B1", STATUS_ERROR, fraction, threshold, remedy,
                                       message + " below auto_detect.min_round_exact_fraction", scope))
        elif fraction < options["warn_round_exact_fraction"]:
            results.append(CheckResult("B1", STATUS_WARN, fraction, threshold, remedy,
                                       message + " below auto_detect.warn_round_exact_fraction", scope))
        else:
            results.append(CheckResult("B1", STATUS_OK, fraction, threshold, "", message, scope))
    path = baseline_path(layout, arm, baseline_root)
    if path.is_file():
        baseline = json.loads(path.read_text(encoding="utf-8"))
        if baseline.get("whitelist_identity") == layout.whitelist_identity and baseline.get("arm") == arm:
            drop = float(baseline["valid_fraction"]) - valid
            status = STATUS_WARN if drop > options["max_baseline_drop"] else STATUS_OK
            results.append(CheckResult(
                "B1", status, {"valid_fraction": valid, "baseline": baseline["valid_fraction"]},
                options["max_baseline_drop"],
                "compare with the baseline run" if status == STATUS_WARN else "",
                f"valid-barcode fraction {drop:+.3f} below the baseline {path.name} "
                f"(auto_detect.max_baseline_drop {options['max_baseline_drop']:g})", "baseline"))
    return results


def _well_reads(stats: Mapping, rnd: int) -> dict[int, int] | None:
    """Decoded reads per well index of a round, from whichever form a caller
    passes: ``well_reads`` ``{round: {wind: reads}}``; Step 2's
    ``round1_well_reads_by_wind`` ``{wind: reads}`` (Round 1); or preprocess's
    ``barcode_decode_stats['wells'][round]`` rows ``{wind, total, ...}``."""
    nested = stats.get("well_reads")
    if isinstance(nested, Mapping):
        per_round = nested.get(rnd, nested.get(str(rnd)))
        if isinstance(per_round, Mapping):
            return {int(wind): int(count) for wind, count in per_round.items()}
    if rnd == 1 and isinstance(stats.get("round1_well_reads_by_wind"), Mapping):
        return {int(w): int(c) for w, c in stats["round1_well_reads_by_wind"].items()}
    decode = stats.get("barcode_decode_stats")
    wells = decode.get("wells") if isinstance(decode, Mapping) else None
    if isinstance(wells, Mapping):
        rows = wells.get(str(rnd), wells.get(rnd))
        if isinstance(rows, list):
            return {int(row["wind"]): int(row["total"]) for row in rows}
    return None


def _round_exact_fractions(stats: Mapping) -> dict[int, float]:
    """Per-round exact fractions: ``bc<r>_perfrac`` keys, else a
    ``perfect_fractions`` list (Rounds 1, 2, 3)."""
    found = {rnd: float(stats[f"bc{rnd}_perfrac"]) for rnd in ROUNDS if f"bc{rnd}_perfrac" in stats}
    listed = stats.get("perfect_fractions")
    if not found and isinstance(listed, (list, tuple)) and len(listed) == 3:
        found = {rnd: float(value) for rnd, value in zip(ROUNDS, listed)}
    return found


def check_offlayout_reads(stats: Mapping, layout, arm: str, cfg: Mapping | None = None) -> list[CheckResult]:
    """B2: reads in Round-1 wells in no sample (declared excluded wells exempt
    and reported apart), and in undeclared Round-2/3 wells under
    ``restrict_to_declared_wells``.

    Preferred input: decoded reads per well (see ``_well_reads`` for the three
    accepted forms).
    Without it the totals come from ``reads_round1_unassigned_well`` (GEX) or
    ``reads_outside_bc1_namespace`` (gRNA) over ``reads_valid_barcode`` (gRNA:
    plus the outside reads), with ``reads_excluded_wells`` reported apart.
    """
    options = _options(cfg)
    threshold = {"max_offlayout_fraction": options["max_offlayout_fraction"],
                 "warn_offlayout_fraction": options["warn_offlayout_fraction"],
                 "occupied_fraction": options["occupied_fraction"]}
    round1 = _well_reads(stats, 1)
    occupied_wells: list[str] = []
    if round1 is not None:
        reference = occupancy_reference(round1.values(), options)
        offlayout = excluded = 0
        for wind, count in round1.items():
            state = layout.round1_well_state(wind)
            if state == "undeclared":
                offlayout += count
                if occupancy_level(count, reference, options) == LEVEL_OCCUPIED:
                    occupied_wells.append(_label(layout, 1, wind))
            elif state == "excluded":
                excluded += count
        denominator = sum(round1.values())
        if layout.restrict_to_declared_wells:
            for rnd in (2, 3):
                reads = _well_reads(stats, rnd) or {}
                declared = _declared_winds(layout, rnd)
                reference_r = occupancy_reference(reads.values(), options)
                for wind, count in reads.items():
                    if wind not in declared:
                        offlayout += count
                        if occupancy_level(count, reference_r, options) == LEVEL_OCCUPIED:
                            occupied_wells.append(f"round {rnd} {_label(layout, rnd, wind)}")
    else:
        key = "reads_round1_unassigned_well" if arm == "gex" else "reads_outside_bc1_namespace"
        offlayout = int(stats.get(key, 0))
        excluded = int(stats.get("reads_excluded_wells", 0))
        denominator = int(_stat(stats, "reads_valid_barcode")) + (offlayout if arm == "grna" else 0)
    fraction = offlayout / denominator if denominator else 0.0
    excluded_share = excluded / denominator if denominator else 0.0
    observed = {"offlayout_reads": offlayout, "fraction": fraction, "occupied_wells": occupied_wells}
    message = f"off-layout reads {offlayout} ({fraction:.4f} of decoded reads)"
    remedy = ("declare the wells in a sample or under libraries[].excluded_round1_wells, or "
              "correct barcode_layout.samples")
    if occupied_wells:
        status, message = STATUS_ERROR, message + f"; occupied wells outside the layout: {', '.join(occupied_wells[:24])}"
    elif fraction > options["max_offlayout_fraction"]:
        status, message = STATUS_ERROR, message + " above auto_detect.max_offlayout_fraction"
    elif fraction > options["warn_offlayout_fraction"]:
        status, message = STATUS_WARN, message + " above auto_detect.warn_offlayout_fraction"
    else:
        status = STATUS_OK
    results = [CheckResult("B2", status, observed, threshold, remedy if status != STATUS_OK else "",
                           message, "off-layout")]
    results.append(CheckResult("B2", STATUS_OK, {"excluded_reads": excluded, "share": excluded_share},
                               None, "", f"reads in declared excluded wells: {excluded} "
                               f"({excluded_share:.4f}); exempt", "excluded wells"))
    return results


def post_run_assertions(stats: Mapping, layout, arm: str, cfg: Mapping | None) -> list[CheckResult]:
    """B1 and B2 for one library and arm (called by preprocess and Step 2)."""
    return check_valid_fraction(stats, layout, arm, cfg) + check_offlayout_reads(stats, layout, arm, cfg)


# --------------------------------------------------------------------------
# B3, B4, B5, B6
# --------------------------------------------------------------------------


def _field(record: Any, name: str, default: Any = None) -> Any:
    if isinstance(record, Mapping):
        return record.get(name, default)
    return getattr(record, name, default)


def check_cell_calls(calls: Mapping[str, Any], layout=None, cfg: Mapping | None = None, *,
                     sample_wells: Mapping[str, int] | None = None,
                     loading_summary: Mapping | None = None) -> list[CheckResult]:
    """B3 per sample, from ``gex_cell_calling.CellCall`` objects or mappings with
    ``ok``, ``n_cells``, ``pinned_at_bound``, ``bound_change``,
    ``bound_change_status`` and optionally the flags ``bound_inactive`` and
    ``threshold_at_floor`` (DESIGN.md 14.17).

    Pinned at the bound or a bound-doubling change above the error level (B2C
    3.2): error, or warning under ``auto_detect.on_cell_bound: warn``; above the
    warning level: warning. With a ``loading_summary``
    (``gex_cell_calling.loading_summary``) the called-over-loaded checks of
    DESIGN.md 15.7 are added. The second clause of B3 (cells grossly out of
    proportion to wells, DESIGN.md section 8 as settled after wave 2) is
    evaluated whenever the samples' Round-1 well counts are known (from
    ``sample_wells`` or the ``layout``): see :func:`check_cells_per_well`.
    """
    options = _options(cfg)
    if sample_wells is None and layout is not None:
        sample_wells = {name: len(winds) for name, winds in layout.samples.items()}
    threshold = {"cell_bound_change_warn": options["cell_bound_change_warn"],
                 "cell_bound_change_error": options["cell_bound_change_error"]}
    results = []
    for sample, call in calls.items():
        scope = f"sample {sample}"
        change = _field(call, "bound_change")
        if not _field(call, "ok", False):
            results.append(CheckResult("B3", STATUS_ERROR, None, threshold,
                                       "set cell_calling.cell_umi_threshold or check the sample wells",
                                       f"cell call failed: {_field(call, 'problem', '')}", scope))
            continue
        n_cells = _field(call, "n_cells")
        status_change = _field(call, "bound_change_status")
        if _field(call, "pinned_at_bound", False) or status_change == STATUS_ERROR:
            status = STATUS_ERROR if options["on_cell_bound"] == "error" else STATUS_WARN
            results.append(CheckResult(
                "B3", status, change, threshold,
                "check libraries[].loaded_cells (or the cell_calling bound) or set "
                "cell_calling.cell_umi_threshold",
                f"cell call pinned at its rank bound: doubling the bound changes the call by "
                f"{change}", scope))
        elif status_change == STATUS_WARN:
            results.append(CheckResult("B3", STATUS_WARN, change, threshold,
                                       "inspect the knee plot", f"bound-doubling change {change}", scope))
        else:
            results.append(CheckResult("B3", STATUS_OK, change, threshold, "",
                                       f"{n_cells} cells; bound-doubling change {change}", scope))
        for flag in ("bound_inactive", "threshold_at_floor"):
            if _field(call, flag, False):
                results.append(CheckResult("B3", STATUS_WARN, True, None,
                                           "check the cell bound; cell_calling.cell_umi_threshold "
                                           "overrides the knee", f"{flag} is set", scope))
    if sample_wells is not None:
        results.extend(check_cells_per_well(calls, sample_wells, cfg, layout=layout))
    if loading_summary is not None:
        try:
            import scripts.gex_cell_calling as gex_cell_calling
        except ModuleNotFoundError as error:
            if error.name not in ("scripts", "scripts.gex_cell_calling"):
                raise
            import gex_cell_calling
        for item in gex_cell_calling.post_run_loading_checks(
                loading_summary, called_over_loaded_range=options["called_over_loaded_range"]):
            results.append(CheckResult("B3", item["status"], item["observed"], item["threshold"],
                                       item.get("remedy", ""), item.get("message", ""),
                                       item.get("id", "called_over_loaded")))
    return results


def _sample_well_labels(layout, sample: str) -> str:
    winds = getattr(layout, "samples", {}).get(sample) if layout is not None else None
    if not winds:
        return ""
    return _labels(layout, 1, winds)


def check_cells_per_well(calls: Mapping[str, Any], sample_wells: Mapping[str, int],
                         cfg: Mapping | None = None, *, layout=None) -> list[CheckResult]:
    """B3 second clause: per-sample cells grossly out of proportion to wells.

    DESIGN.md section 8, row B3 (settled 2026-12-25 after wave 2). ``calls``
    are one sublibrary's cell calls by sample (``CellCall`` objects or
    mappings with ``ok`` and ``n_cells``); ``sample_wells`` the number of
    Round-1 wells of each sample. A sample with a successful call has
    ``called cells / Round-1 wells`` cells per well; with at least two such
    samples, a sample whose cells per well are more than
    ``auto_detect.cells_per_well_gross_factor`` times, or less than one over
    that factor of, the median over the sublibrary's samples is a warning
    naming the sample and its wells; otherwise ok (scope ``cells_per_well``).
    With fewer than two such samples one ``skipped`` result gives the reason.
    The declared loaded cells play no part: apportioned by wells they reduce
    to called over loaded, which the loading record already checks.
    """
    factor = float(_options(cfg)["cells_per_well_gross_factor"])
    per_well: dict[str, float] = {}
    wells_of: dict[str, int] = {}
    for sample, call in calls.items():
        n_cells = _field(call, "n_cells")
        wells = sample_wells.get(sample)
        if not _field(call, "ok", False) or n_cells is None or not wells:
            continue
        per_well[sample] = float(n_cells) / float(wells)
        wells_of[sample] = int(wells)
    threshold = {"cells_per_well_gross_factor": factor}
    if len(per_well) < 2:
        reason = (f"{len(per_well)} sample(s) with a successful cell call in this sublibrary; "
                  "the comparison between samples needs at least two")
        return [CheckResult("B3", STATUS_SKIPPED, {"samples_compared": sorted(per_well)},
                            threshold, "", reason + "; not evaluated", "cells_per_well")]
    median = float(np.median(list(per_well.values())))
    low, high = median / factor, median * factor
    threshold = {"cells_per_well_gross_factor": factor, "median_cells_per_well": median,
                 "min_cells_per_well": low, "max_cells_per_well": high}
    results = []
    for sample, value in per_well.items():
        labels = _sample_well_labels(layout, sample)
        where = (f"sample {sample} (Round-1 wells {labels})" if labels
                 else f"sample {sample} ({wells_of[sample]} Round-1 wells)")
        ratio = value / median if median > 0 else (math.inf if value > 0 else 1.0)
        observed = {"sample": sample, "called_cells": _field(calls[sample], "n_cells"),
                    "sample_wells": wells_of[sample], "cells_per_well": value,
                    "median_cells_per_well": median, "ratio_to_median": ratio}
        message = (f"{where}: {value:.1f} called cells per Round-1 well; the median over the "
                   f"sublibrary's {len(per_well)} samples is {median:.1f}")
        if value > high or value < low:
            side = "more than" if value > high else "less than one over"
            results.append(CheckResult(
                "B3", STATUS_WARN, _jsonable_ratio(observed), threshold,
                "check the sample's Round-1 wells in barcode_layout.samples (or "
                "libraries[].samples) against the run sheet, and the sample's knee plot",
                message + f" ({side} auto_detect.cells_per_well_gross_factor {factor:g} x "
                "the median)", "cells_per_well"))
        else:
            results.append(CheckResult("B3", STATUS_OK, _jsonable_ratio(observed), threshold, "",
                                       message, "cells_per_well"))
    return results


def _jsonable_ratio(observed: dict) -> dict:
    """``ratio_to_median`` as None when it is infinite (median zero), for JSON."""
    if not math.isfinite(observed["ratio_to_median"]):
        observed = dict(observed, ratio_to_median=None)
    return observed


B4_OLD_FIELDS = ("n_gex", "n_grna", "overlap", "share", "chance", "chance_corrected_share",
                 "expected_overlap_by_chance", "e_gex", "chance_gex", "n_ranked", "overlap_ranked", "share_grna",
                 "chance_grna", "e_grna", "e_grna_used", "ranking", "e_judged", "judged_on", "min_barcodes")


def check_arm_overlap(gex_keys: Iterable[str], grna_keys: Iterable[str] | None, barcode_space: int,
                      cfg: Mapping | None = None, *, library: str = "",
                      grna_umis: Mapping[str, float] | None = None, cell_bound: float | None = None,
                      cell_bound_source: str = "",
                      others: Sequence[Mapping[str, Any]] | None = None) -> CheckResult:
    """B4: do the GEX-called cells and the guide arm of a library come from the
    same cells (B2C 6.3; DESIGN.md 18.6)?

    The GEX set A is the library's cells; two guide sets, always both: set D,
    the barcodes with at least one detected guide (``grna_keys``); set R, the
    top ``min(n_a, n_u)`` of all guide barcodes of the library by guide UMIs
    (``grna_umis``: barcode key -> guide UMIs, every barcode of the Step 4
    matrix; ``n_u`` barcodes with a guide UMI), ties by the zero-padded well
    triple (``pairing_ranked``). Keys are collapsed to well triples
    (``key_wells``). Each set is judged by ``pairing_set_statistic`` against
    the library's ``cell_bound`` (summed ``cell_calling_qc.json`` bounds), and
    set R is compared with every other library of the run in both directions
    (``others``: mappings with ``library``, ``gex_keys``, ``grna_umis``,
    ``cell_bound``, ``cell_bound_source``; ``gex_keys`` None when that library
    has no cells, ``grna_umis`` None when it has no guide arm; or ``library``
    and ``skipped``). ``others`` None means no other library was given; an
    empty list is a run of one library. The decision is ``pairing_decision``;
    error stops Step 5 and ``insufficient`` stops it unless
    ``auto_detect.allow_small_input``. ``grna_keys`` None means the
    sublibrary has no guide arm (exempt, recorded).

    The fields of the retired share rule stay recorded and decide nothing
    (``B4_OLD_FIELDS``, DESIGN.md 18.6 item 8). Of those: a *gRNA cell* is a
    barcode with at least one detected guide; two chance-corrected shares,
    recorded with the share the retired rule judged on:

    * ``e_gex`` - of the GEX cells, the share that are gRNA cells; chance
      ``n_grna / barcode_space``.
    * ``e_grna`` - of the top ``min(n_grna, n_gex)`` gRNA cells, ranked by
      guide UMIs descending and barcode key ascending (ties), the share that
      are GEX cells; chance ``n_gex / barcode_space``.

    Both are ``e = (share - chance) / (1 - chance)``; ``e_judged`` is the one
    the retired rule followed (``e_grna`` only with at least
    ``auto_detect.min_arm_overlap_barcodes`` ranked barcodes). For these old
    fields barcodes that ``grna_umis`` does not hold count as zero, so without
    it the ranking is by barcode key alone.
    """
    options = _options(cfg)
    scope = f"library {library}" if library else ""
    floor = int(options["min_arm_overlap_barcodes"])
    threshold = {"min_overlap_fraction": options["min_overlap_fraction"],
                 "min_arm_overlap": options["min_arm_overlap"],
                 "min_arm_overlap_barcodes": floor}
    if grna_keys is None:
        return CheckResult("B4", STATUS_SKIPPED, None, threshold, "",
                           "no guide arm configured for this sublibrary; exempt", scope)
    gex, grna = set(map(str, gex_keys)), set(map(str, grna_keys))
    if barcode_space <= 0:
        raise DetectionError("check_arm_overlap: barcode_space must be positive")
    n_gex, n_grna = len(gex), len(grna)
    overlap = len(gex & grna)
    share = overlap / n_gex if gex else 0.0
    chance = min(1.0, n_grna / barcode_space)
    e_gex = chance_corrected_share(share, chance)
    # The gRNA cells ranked by guide UMIs; ties (and a missing count) by barcode key.
    umis = {str(key): value for key, value in grna_umis.items()} if grna_umis is not None else {}
    n_ranked = min(n_grna, n_gex)
    ranked = sorted(grna, key=lambda key: (-float(umis.get(key, 0)), key))[:n_ranked]
    overlap_ranked = sum(1 for key in ranked if key in gex)
    share_grna = overlap_ranked / n_ranked if n_ranked else 0.0
    chance_grna = min(1.0, n_gex / barcode_space)
    e_grna = chance_corrected_share(share_grna, chance_grna) if n_ranked else 0.0
    usable = n_ranked >= floor
    judged_on = "e_grna" if usable and e_grna > e_gex else "e_gex"
    judged = e_grna if judged_on == "e_grna" else e_gex
    observed = {"n_gex": n_gex, "n_grna": n_grna, "overlap": overlap,
                # GEX-cell side, under the names of DESIGN.md 18.1
                "share": share, "chance": chance, "chance_corrected_share": e_gex,
                "expected_overlap_by_chance": n_gex * chance,
                "e_gex": e_gex, "chance_gex": chance,
                # guide-barcode side
                "n_ranked": n_ranked, "overlap_ranked": overlap_ranked, "share_grna": share_grna,
                "chance_grna": chance_grna, "e_grna": e_grna, "e_grna_used": usable,
                "ranking": "guide_umis" if grna_umis is not None else "barcode_key",
                # the value the retired rule followed (recorded, not judged)
                "e_judged": judged, "judged_on": judged_on, "min_barcodes": floor}
    # The pairing rule (DESIGN.md 18.6): sets D and R as well triples.
    gex_wells = [key_wells(key) for key in gex]
    detected_wells = [key_wells(key) for key in grna]
    ranked_scores = _guide_umi_scores(grna_umis, grna)
    comparisons, skipped = [], []
    for other in others or ():
        name = str(other["library"])
        if other.get("skipped"):
            skipped.append({"library": name, "reason": str(other["skipped"])})
            continue
        other_gex, other_umis = other.get("gex_keys"), other.get("grna_umis")
        if other_gex is None:
            skipped.append({"library": name, "direction": "guide_arm_against_other_gex",
                            "reason": "it has no GEX-called cells"})
        else:
            other_cells = [key_wells(key) for key in other_gex]
            comparisons.append({"library": name, "direction": "guide_arm_against_other_gex",
                                "gex": other_cells, "guide": pairing_ranked(ranked_scores, len(other_cells)),
                                "cell_bound": other.get("cell_bound"),
                                "cell_bound_source": str(other.get("cell_bound_source") or "")})
        if other_umis is None:
            skipped.append({"library": name, "direction": "gex_arm_against_other_guide",
                            "reason": "it has no guide arm in the Step 4 product"})
        else:
            comparisons.append({"library": name, "direction": "gex_arm_against_other_guide",
                                "gex": gex_wells,
                                "guide": pairing_ranked(_guide_umi_scores(other_umis, ()), len(gex_wells)),
                                "cell_bound": cell_bound, "cell_bound_source": cell_bound_source})
    run_state = ("not_given" if others is None else "one_library" if not others
                 else "compared" if comparisons else "all_skipped")
    threshold = dict(threshold, pairing_alpha=options["pairing_alpha"])
    # The retired share text stays out of the message (and so out of the stop line);
    # its numbers are in ``observed`` (B4_OLD_FIELDS, not judged).
    return _pairing_check(
        "B4", library, gex_wells,
        {"D": detected_wells, "R": pairing_ranked(ranked_scores, len(gex_wells))},
        comparisons, skipped, run_state, options, cell_bound, cell_bound_source, PAIRING_NAMES["B4"],
        observed, B4_OLD_FIELDS, threshold)


def _guide_umi_scores(grna_umis: Mapping[str, float] | None,
                      detected: Iterable[str]) -> dict[tuple[int, int, int], float]:
    """Well triple -> guide UMIs over every barcode with a guide UMI; without
    counts the barcodes with a detected guide, all tied (ranked by triple)."""
    if grna_umis is None:
        return {key_wells(key): 0.0 for key in detected}
    return {key_wells(key): float(value) for key, value in grna_umis.items() if float(value) > 0}


def check_distinct_inputs(identities: Mapping[str, str]) -> CheckResult:
    """B4: two libraries with the same input FASTQ identity are an error."""
    seen: dict[str, str] = {}
    duplicates = []
    for library, identity in identities.items():
        if identity in seen:
            duplicates.append(f"{seen[identity]} and {library}")
        seen.setdefault(identity, library)
    if duplicates:
        return CheckResult("B4", STATUS_ERROR, duplicates, "distinct",
                           "each libraries[] entry needs its own FASTQ files",
                           f"libraries with the same input FASTQ identity: {'; '.join(duplicates)}",
                           "input identity")
    return CheckResult("B4", STATUS_OK, len(identities), "distinct", "",
                       "input FASTQ identities are distinct", "input identity")


def calibration_cell_triples(calibration: Any) -> frozenset[tuple]:
    """Cell-level triples of a calibration: count strictly above its
    ``threshold`` (the triples a corrected read may be assigned to)."""
    threshold = int(calibration.threshold)
    return frozenset(tuple(triple) for triple, count in calibration.counts.items()
                     if count > threshold)


def check_calibration_overlap(calibrations: Mapping[str, Any], cfg: Mapping | None = None) -> CheckResult:
    """B4: two libraries whose cell-level calibration triples overlap above
    ``max_calibration_overlap`` (|A and B| / min(|A|, |B|)) are an error.

    Each value is a ``barcode_decoder.Calibration`` (reduced to
    ``calibration_cell_triples``: count above its threshold) or an iterable of
    triples that the caller has already restricted to cell-level triples.
    Passing every perfect triple is wrong: in a small barcode space ambient
    reads make presence cover most of the space, and two unrelated libraries
    then overlap by chance.
    """
    options = _options(cfg)
    limit = options["max_calibration_overlap"]
    keys = {library: (calibration_cell_triples(item)
                      if hasattr(item, "counts") and hasattr(item, "threshold")
                      else {tuple(triple) for triple in item})
            for library, item in calibrations.items()}
    names = list(keys)
    worst, pairs = 0.0, []
    for i, first in enumerate(names):
        for second in names[i + 1:]:
            smaller = min(len(keys[first]), len(keys[second]))
            if not smaller:
                continue
            overlap = len(keys[first] & keys[second]) / smaller
            worst = max(worst, overlap)
            if overlap > limit:
                pairs.append(f"{first}/{second} {overlap:.3f}")
    if pairs:
        return CheckResult("B4", STATUS_ERROR, worst, limit,
                           "two libraries[] entries read the same data: check the prefixes",
                           f"calibration tables overlap above auto_detect.max_calibration_overlap: "
                           f"{'; '.join(pairs)}", "calibration overlap")
    return CheckResult("B4", STATUS_OK, worst, limit, "",
                       f"largest calibration overlap {worst:.3f}", "calibration overlap")


def check_stale_output(expected: Mapping[str, Any], record: Mapping[str, Any] | None, *,
                       record_name: str = "completion record") -> CheckResult:
    """B5: every key of ``expected`` (for example ``settings_identity``,
    ``layout_identity``) equals the completion record's value."""
    if record is None:
        return CheckResult("B5", STATUS_ERROR, None, dict(expected),
                           "re-run the step that writes it", f"{record_name} is missing")
    differing = [key for key, value in expected.items() if record.get(key) != value]
    if differing:
        return CheckResult("B5", STATUS_ERROR, {key: record.get(key) for key in differing},
                           {key: expected[key] for key in differing},
                           "re-run the step: its outputs were made under other settings or inputs",
                           f"{record_name} differs in {', '.join(differing)}")
    return CheckResult("B5", STATUS_OK, None, None, "", f"{record_name} matches")


def check_alignment(stats: Mapping, cfg: Mapping | None = None) -> list[CheckResult]:
    """B6, before counting. Keys: ``reads_align_input``, ``reads_align_unique``,
    ``reads_valid_barcode`` (required); ``reads_align_multimap`` and
    ``reads_align_gene_contigs`` (mapped reads on contigs of the gene table;
    optional -- without it the contig check is skipped)."""
    options = _options(cfg)
    total = _stat(stats, "reads_align_input")
    unique = _stat(stats, "reads_align_unique")
    fraction = unique / total if total else 0.0
    results = []
    threshold = {"min_unique_map_fraction": options["min_unique_map_fraction"],
                 "warn_unique_map_fraction": options["warn_unique_map_fraction"]}
    message = f"unique-mapped fraction {fraction:.3f}"
    remedy = "check paths.genome_dir (species, reference) and the cDNA read"
    if fraction < options["min_unique_map_fraction"]:
        results.append(CheckResult("B6", STATUS_ERROR, fraction, threshold, remedy, message, "unique"))
    elif fraction < options["warn_unique_map_fraction"]:
        results.append(CheckResult("B6", STATUS_WARN, fraction, threshold, remedy, message, "unique"))
    else:
        results.append(CheckResult("B6", STATUS_OK, fraction, threshold, "", message, "unique"))
    contig_levels = {"min_contig_fraction": options["min_contig_fraction"],
                     "warn_contig_fraction": options["warn_contig_fraction"]}
    if "reads_align_gene_contigs" in stats:
        # DESIGN.md 18.2 item 1: error below min_contig_fraction, warning below
        # warn_contig_fraction; only the error blames the index and gene table.
        mapped = unique + stats.get("reads_align_multimap", 0)
        share = stats["reads_align_gene_contigs"] / mapped if mapped else 0.0
        message = f"{share:.4f} of mapped reads on gene-table contigs"
        if share < options["min_contig_fraction"]:
            results.append(CheckResult(
                "B6", STATUS_ERROR, share, contig_levels,
                "the STAR index and the gene table of paths.genome_dir do not match",
                message, "contigs"))
        elif share < options["warn_contig_fraction"]:
            results.append(CheckResult(
                "B6", STATUS_WARN, share, contig_levels,
                "reads on contigs without genes are commonly rRNA on unplaced scaffolds; "
                "see the rRNA QC (scripts/rrna_barcode_diagnostic.py)", message, "contigs"))
        else:
            results.append(CheckResult("B6", STATUS_OK, share, contig_levels, "", message, "contigs"))
    else:
        results.append(CheckResult("B6", STATUS_SKIPPED, None, contig_levels, "",
                                   "reads_align_gene_contigs not given; not evaluated", "contigs"))
    valid = _stat(stats, "reads_valid_barcode")
    if valid < options["min_valid_barcode_reads"]:
        results.append(CheckResult("B6", STATUS_INSUFFICIENT, valid, options["min_valid_barcode_reads"],
                                   "add reads or set auto_detect.allow_small_input: true",
                                   f"{valid} valid-barcode reads, below "
                                   "auto_detect.min_valid_barcode_reads", "input size"))
    return results


# --------------------------------------------------------------------------
# Layout suggestion
# --------------------------------------------------------------------------


def suggest_layout(cfg: Mapping, library: str, arm: str, fastq_pairs: Sequence[Any], *,
                   config_path: str | os.PathLike | None = None, set_library=None) -> str:
    """A ``barcode_layout`` YAML block inferred from the reads (not verified)."""
    options = _options(cfg)
    samples = read_detection_sample(fastq_pairs[:1], options)
    if not samples or not samples[0].n:
        problem = samples[0].problem if samples else "no FASTQ pair"
        raise DetectionError(f"--suggest: no reads could be sampled for library {library}: {problem}")
    sample = samples[0]
    if set_library is None:
        set_library = load_set_library(cfg, config_path)
    best = None
    for name, structure in sorted(barcode_layout.READ_STRUCTURE_PRESETS.items()):
        linker = _gate_linker(structure)
        neighbours = _hamming1_neighbours(linker.sequence[:LINKER_PREFIX_LENGTH])
        for role, reads in (("R2", sample.barcode), ("R1", sample.cdna)):
            score = _linker_score({}, reads, linker.span[0], neighbours)
            if best is None or score > best[0]:
                best = (score, name, role, structure)
    score, preset, role, structure = best
    lines = [
        "# barcode_layout inferred from reads, not verified against the run sheet",
        f"# library {library}, arm {arm}, {sample.n} records of pair 0; linker score "
        f"{score:.3f} with preset {preset} on {role}",
    ]
    if role == "R1":
        lines.append("# WARNING: the barcode linker is on R1: the read files look swapped")
    reads = sample.barcode if role == "R2" else sample.cdna
    lines += ["barcode_layout:", "  schema: 1", f"  read_structure: {preset}"]
    occupied_round1 = []
    for rnd in ROUNDS:
        counter = _window_counts(reads, structure.rounds[rnd])
        stypes = _round_stypes(rnd)
        length = structure.rounds[rnd][1] - structure.rounds[rnd][0]
        candidates = {set_id: s for set_id, s in set_library.sets.items()
                      if s.stypes <= stypes and s.sequence_length == length}
        sequences = {seq for s in candidates.values() for seq in s.sequences}
        counts = {seq: counter.get(seq.encode("ascii"), 0) for seq in sequences}
        reference = occupancy_reference([c for c in counts.values() if c > 0], options)
        occupied = {seq for seq, count in counts.items()
                    if occupancy_level(count, reference, options) == LEVEL_OCCUPIED}
        chosen = _cover(occupied, candidates)
        covered = {seq for set_id in chosen for seq in candidates[set_id].sequences}
        lines.append(f"  round{rnd}:")
        lines.append(f"    sets: [{', '.join(chosen)}]")
        wells: dict[str, list[str]] = {}
        for set_id in chosen:
            barcode_set = candidates[set_id]
            hit = sorted({(row.plate, row.well) for row in barcode_set.rows if row.sequence in occupied},
                         key=lambda key: (key[0], barcode_sets.well_position(key[1])))
            labels = [_set_well_label(barcode_set, *key) for key in hit]
            if rnd == 1:
                occupied_round1.extend(f"{set_id}:{label}" if len(chosen) > 1 else label for label in labels)
            elif len(hit) < len(barcode_set.wells):
                wells[set_id] = labels
        if wells:
            if len(chosen) == 1:
                lines.append(f"    wells: \"{','.join(next(iter(wells.values())))}\"")
            else:
                lines.append("    wells:")
                lines.extend(f"      {set_id}: \"{','.join(labels)}\"" for set_id, labels in wells.items())
        missing = sorted(occupied - covered)
        if missing:
            lines.append(f"    # occupied sequences in no library set: {', '.join(missing[:20])}")
        if not chosen:
            lines.append("    # no library set matches the occupied barcodes of this round")
    lines.append("  samples:   # fill in from the run sheet: sample -> Round-1 wells")
    lines.append(f"    # occupied Round-1 wells: {','.join(occupied_round1) or 'none'}")
    lines.append("    # <sample name>: \"<wells>\"")
    return "\n".join(lines) + "\n"


def _cover(occupied: set[str], candidates: Mapping[str, Any]) -> list[str]:
    """The smallest single set holding every occupied sequence, else a greedy cover."""
    if not occupied:
        return []
    whole = [set_id for set_id, s in candidates.items() if occupied <= set(s.sequences)]
    if whole:
        return [min(whole, key=lambda set_id: (len(candidates[set_id].rows), set_id))]
    chosen, remaining = [], set(occupied)
    while remaining:
        best = max(sorted(candidates), key=lambda set_id: (
            len(remaining & set(candidates[set_id].sequences)), -len(candidates[set_id].rows)))
        gained = remaining & set(candidates[best].sequences)
        if not gained:
            break
        chosen.append(best)
        remaining -= gained
    return chosen


# --------------------------------------------------------------------------
# Command line
# --------------------------------------------------------------------------


def _read_stats_file(path: str) -> dict[str, Any]:
    """Statistics for ``--write-baseline``: a CSV with the header
    ``statistic,value`` (pre_align_stats.csv) or a YAML/JSON mapping. Every
    defect is a ``ConfigError`` naming ``--stats`` and the file."""
    text = Path(path).read_text(encoding="utf-8")
    if path.endswith(".csv"):
        reader = csv.DictReader(text.splitlines())
        if not reader.fieldnames or not {"statistic", "value"} <= set(reader.fieldnames):
            raise pipeline_config.ConfigError(
                f"--stats {path}: a CSV needs the header statistic,value; got "
                f"{','.join(reader.fieldnames or []) or 'no header'}")
        rows = {}
        for line, row in enumerate(reader, start=2):
            value = row["value"]
            try:
                rows[row["statistic"]] = int(value)
            except (TypeError, ValueError):
                try:
                    rows[row["statistic"]] = float(value)
                except (TypeError, ValueError):
                    raise pipeline_config.ConfigError(
                        f"--stats {path}: line {line}: value {value!r} of statistic "
                        f"{row['statistic']!r} is not a number") from None
        return rows
    try:
        loaded = yaml.safe_load(text)
    except yaml.YAMLError as error:
        raise pipeline_config.ConfigError(f"--stats {path}: not valid YAML/JSON: {error}") from None
    if not isinstance(loaded, dict):
        raise pipeline_config.ConfigError(f"--stats {path}: not a mapping of statistics")
    return loaded


def default_report_paths(cfg: Mapping, library: str, arm: str,
                         out_dir: str | os.PathLike | None = None) -> tuple[str, str]:
    """CLI report paths: ``<out_dir>/<library>_<arm>_layout_detection.{json,txt}``;
    ``out_dir`` defaults to ``<paths.output_dir>/layout_detection``."""
    if out_dir is None:
        paths = cfg.get("paths") if isinstance(cfg.get("paths"), Mapping) else {}
        if not paths.get("output_dir"):
            raise pipeline_config.ConfigError(
                "config key paths.output_dir is required for the report (or pass --out-dir)")
        out_dir = Path(paths["output_dir"]) / "layout_detection"
    base = Path(out_dir) / f"{library}_{arm}_layout_detection"
    return str(base) + ".json", str(base) + ".txt"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--config", required=True)
    parser.add_argument("--library", required=True)
    parser.add_argument("--arm", required=True, choices=pipeline_config.ARMS)
    parser.add_argument("--suggest", action="store_true",
                        help="print a barcode_layout block inferred from the reads")
    parser.add_argument("--out-dir", help="report directory (default <paths.output_dir>/layout_detection)")
    parser.add_argument("--write-baseline", action="store_true",
                        help="write the B1 baseline of this whitelist and arm from --stats")
    parser.add_argument("--stats", help="pre_align_stats.csv or a YAML/JSON statistics file")
    args = parser.parse_args(argv)
    try:
        cfg = pipeline_config.load_config(args.config)
        if args.write_baseline:
            if not args.stats:
                raise pipeline_config.ConfigError("--write-baseline needs --stats FILE")
            layout = barcode_layout.load_layout(cfg, args.config, args.library, quiet=True)
            stats = _read_stats_file(args.stats)
            try:
                written = write_baseline(stats, layout, args.arm)
            except (DetectionError, TypeError, ValueError, ZeroDivisionError) as error:
                raise pipeline_config.ConfigError(f"--stats {args.stats}: {error}") from None
            print(written)
            return 0
        fastq_inputs.check_fastq_inputs(cfg, config_path=args.config)
        pairs = fastq_inputs.resolve_fastq_pairs(cfg, args.library, args.arm, config_path=args.config)
        if args.suggest:
            sys.stdout.write(suggest_layout(cfg, args.library, args.arm, pairs, config_path=args.config))
            return 0
        if args.arm == "grna":
            held = step1a_unfinished(cfg, args.library)
            if held:
                raise pipeline_config.ConfigError(
                    f"{held}; run the gRNA arm after Step 1a (qsub -hold_jid <Step 1a job>, as Step 2), "
                    "or set barcode_extraction.require_step1a_contract: false")
        layout = barcode_layout.load_layout(cfg, args.config, args.library)
        report = run_detection(cfg, args.config, args.library, args.arm, pairs, layout)
        json_path, text_path = default_report_paths(cfg, args.library, args.arm, args.out_dir)
        report.write(json_path, text_path)
        sys.stdout.write(report.text())
        print(f"[barcode_detect] report: {json_path}")
        report.raise_if_blocking()
        return 0
    except DetectionError as error:
        print(f"[barcode_detect] ERROR: {error}", file=sys.stderr)
        return 1
    except yaml.YAMLError as error:
        print(f"[barcode_detect] ERROR: --config {args.config}: not valid YAML: {error}",
              file=sys.stderr)
        return 2
    except (pipeline_config.ConfigError, fastq_inputs.FastqInputError,
            barcode_sets.BarcodeSetError, barcode_decoder.BarcodeDecoderError, OSError) as error:
        print(f"[barcode_detect] ERROR: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
