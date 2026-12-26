#!/usr/bin/env python3
"""Evaluation harness of the parity and quality-aware decoders (DESIGN.md 5.2).

Both decoders run on the same read pairs and the report holds, for each:

1. ``mismatch_by_quality`` - empirical mismatch rate by reported quality and
   round, on reads whose other two rounds are exact and whose triple is above
   the calibration threshold; observed against modelled rates, with estimates
   of ``e_chem`` per round and of the junk rate.
2. ``duplicate_concordance`` (primary) - reads decoded with a non-exact
   barcode that share the UMI and the first `slice_length` nt of the cDNA read
   with exact-triple reads must decode to that triple; discordance with a
   Wilson 95 % interval and n. ``n_below_minimum`` flags n < 1,000; the
   command line then enlarges the read sample and reruns (up to
   ``--max-reads-limit``).
3. ``permutation_false_acceptance`` - reads with exactly one non-exact round,
   their two exact rounds replaced by those of another exact read, decoded.
4. ``unloaded_round1`` - share of accepted reads in undeclared Round-1 wells,
   times total / undeclared wells: a lower bound for Round-1 errors.
5. ``parity_comparison`` - read-level: recovered, lost, accepted by both with
   a different triple.

``recommendation.recommend_quality`` is true only if the duplicate discordance
of the quality decoder is no worse than that of the parity decoder, and is
None (recommendation withheld) while either decoder has n below 1,000 or no
read at all; both rates stay in the report.

Records with a known true triple (synthetic tests) also get ``truth``.

Command line (cluster job; it reads FASTQ files)::

    python scripts/barcode_decoder_eval.py --config config.yaml --library C1 \\
        --arm gex --out output/<task>/decoder_eval_C1_gex.json \\
        [--calibration output/gex_C1/process/barcode_calibration.tsv.gz] \\
        [--max-reads 2000000] [--max-reads-limit 64000000] \\
        [--slice-length 30] [--seed 1]

While the duplicate-concordance n of either decoder is below 1,000 and the
FASTQ files hold more reads, the read sample is enlarged (at least doubled,
scaled to the shortfall) and the evaluation rerun, up to ``--max-reads-limit``
reads; ``inputs.enlargements`` records every pass. The recommendation stays
withheld when the files or the limit run out first. The report also fails
(exit status 2) when the layout carries no Round-1 well states, since
section 4 would otherwise be missing.

Without ``--calibration`` the calibration is computed from the FASTQ files the
way the pipeline does (`barcode_decoder.read_calibration_sample`).
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import math
import os
import random
import sys
from types import SimpleNamespace
from typing import Iterable, Mapping, NamedTuple, Sequence

try:
    import scripts.barcode_decoder as _bd
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_decoder"):
        raise
    import barcode_decoder as _bd

try:
    import scripts.barcode_decoder_quality as _bq
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_decoder_quality"):
        raise
    import barcode_decoder_quality as _bq

ROUNDS = (1, 2, 3)
DECODERS = ("parity", "quality")
ACCEPTED = ("exact", "corrected")
DEFAULT_SLICE_LENGTH = 30
MIN_CONCORDANCE_N = 1000
DEFAULT_HIGH_QUALITY = 30
DEFAULT_MAX_PERMUTATIONS = 100_000
REPORT_FORMAT = "csm-barcode-decoder-eval v1"


class EvalRecord(NamedTuple):
    """One read pair: cDNA read, barcode read, its Phred+33 qualities, optional truth."""

    cdna: str
    barcode: str
    quality: str
    truth: tuple[str, str, str] | None = None


class _Read(NamedTuple):
    umi: str
    key: tuple[str, str] | None
    raws: tuple[str, str, str]
    quals: tuple[str, str, str]
    parity: object
    quality: object
    truth: tuple[str, str, str] | None


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def wilson_interval(successes: int, n: int, z: float = 1.959963984540054) -> tuple[float, float] | None:
    """Wilson score interval of a binomial proportion (None when n is 0)."""
    if n <= 0:
        return None
    p = successes / n
    denominator = 1.0 + z * z / n
    centre = (p + z * z / (2 * n)) / denominator
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / denominator
    return max(0.0, centre - half), min(1.0, centre + half)


def _rate(successes: int, n: int) -> dict:
    interval = wilson_interval(successes, n)
    return {
        "n": n,
        "count": successes,
        "rate": successes / n if n else None,
        "ci95": list(interval) if interval else None,
    }


def with_mode(profile, mode: str):
    """A copy of `profile` with another `mode` (dataclass or plain object)."""
    if dataclasses.is_dataclass(profile) and not isinstance(profile, type):
        return dataclasses.replace(profile, mode=mode)
    values = dict(vars(profile))
    values["mode"] = mode
    return SimpleNamespace(**values)


def _hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b))


# ---------------------------------------------------------------------------
# Decoding pass
# ---------------------------------------------------------------------------

def _decode_all(records, layout, parity, quality, profile, slice_length):
    """Gate and decode every record with both decoders; keep the gated reads."""
    readers = {
        "parity": _bd.BarcodeReadDecoder(layout, parity, with_mode(profile, "parity")),
        "quality": _bd.BarcodeReadDecoder(layout, quality, with_mode(profile, "quality")),
    }
    spans = _bd._windows(layout.read_structure)[1:]
    reads: list[_Read] = []
    for record in records:
        if not isinstance(record, EvalRecord):
            record = EvalRecord(*record)
        cdna_length = len(record.cdna)
        result_p = readers["parity"].decode_read(cdna_length, record.barcode, record.quality)
        result_q = readers["quality"].decode_read(cdna_length, record.barcode, record.quality)
        if result_p.decision is None:
            continue
        raws = tuple(record.barcode[a:b] for a, b in spans)
        quals = tuple(record.quality[a:b] for a, b in spans)
        key = None
        if len(record.cdna) >= slice_length:
            key = (result_p.umi, record.cdna[:slice_length])
        reads.append(
            _Read(result_p.umi, key, raws, quals, result_p.decision, result_q.decision, record.truth)
        )
    return reads, {name: reader.stats for name, reader in readers.items()}


# ---------------------------------------------------------------------------
# 1. Mismatch rate by quality
# ---------------------------------------------------------------------------

def _hamming_cover(index) -> float:
    """Share of non-whitelist strings of the round length with a Hamming candidate."""
    length = index.length
    whitelist = len(index.sequences)
    covered = 0
    for query in index.queries():
        if len(query) == length and any(hamming for _s, _d, hamming in index.neighbours(query)):
            covered += 1
    space = 4 ** length - whitelist
    return (covered - whitelist) / space if space > 0 else 1.0


def mismatch_by_quality(reads: Sequence[_Read], parity, e_chem, *, high_quality: int = DEFAULT_HIGH_QUALITY) -> dict:
    """Section 1: observed versus modelled mismatch rates per round and quality."""
    threshold = parity.threshold
    counts = parity.counts
    result = {}
    for position, rnd in enumerate(ROUNDS):
        index = parity.indexes[rnd]
        tally: dict[int, list[int]] = {}
        n_reads = 0
        n_other_exact = n_nonexact = n_no_candidate = 0
        for read in reads:
            distances = read.parity.distances
            if any(distances[other] != 0 for other in range(3) if other != position):
                continue
            n_other_exact += 1
            raw = read.raws[position]
            if distances[position] != 0:
                n_nonexact += 1
                if not any(hamming for _s, _d, hamming in index.neighbours(raw)):
                    n_no_candidate += 1
            if distances[position] is None:
                continue
            if distances[position] == 0:
                barcode = raw
            else:
                nearest = [
                    seq for seq, distance, hamming in index.neighbours(raw)
                    if hamming and distance == distances[position]
                ]
                if len(nearest) != 1:
                    continue
                barcode = nearest[0]
            triple = tuple(barcode if p == position else read.raws[p] for p in range(3))
            if counts.get(triple, 0) <= threshold:
                continue
            n_reads += 1
            for base, expected, char in zip(raw, barcode, read.quals[position]):
                cell = tally.setdefault(ord(char) - _bq.PHRED_OFFSET, [0, 0])
                cell[0] += 1
                cell[1] += base != expected
        rows = []
        bases = mismatches = 0
        modelled_total = 0.0
        high_bases = high_mismatches = 0
        high_seq_error = 0.0
        for phred in sorted(tally):
            n, m = tally[phred]
            modelled = _bq.per_base_error(phred, e_chem[position])
            rows.append({
                "phred": phred,
                "bases": n,
                "mismatches": m,
                "observed_rate": m / n,
                "modelled_rate": modelled,
            })
            bases += n
            mismatches += m
            modelled_total += modelled * n
            if phred >= high_quality:
                high_bases += n
                high_mismatches += m
                high_seq_error += _bq.sequencing_error(phred) * n
        e_chem_estimate = None
        if high_bases:
            observed = high_mismatches / high_bases
            mean_seq = high_seq_error / high_bases
            e_chem_estimate = max(0.0, 1.0 - (1.0 - observed) / (1.0 - mean_seq))
        cover = _hamming_cover(index)
        junk_estimate = None
        if n_nonexact and cover < 1.0:
            junk_estimate = min(1.0, (n_no_candidate / n_nonexact) / (1.0 - cover))
        result[str(rnd)] = {
            "reads": n_reads,
            "bases": bases,
            "mismatches": mismatches,
            "observed_rate": mismatches / bases if bases else None,
            "modelled_rate": modelled_total / bases if bases else None,
            "by_phred": rows,
            "e_chem_configured": e_chem[position],
            "e_chem_estimate": e_chem_estimate,
            "e_chem_estimate_min_phred": high_quality,
            "junk": {
                "reads_other_rounds_exact": n_other_exact,
                "reads_round_not_exact": n_nonexact,
                "reads_no_substitution_candidate": n_no_candidate,
                "random_window_cover": cover,
                "junk_rate_estimate": junk_estimate,
            },
        }
    return result


# ---------------------------------------------------------------------------
# 2. Duplicate concordance
# ---------------------------------------------------------------------------

def duplicate_concordance(reads: Sequence[_Read], *, slice_length: int) -> dict:
    """Section 2: non-exact reads must decode to the triple of their exact duplicates."""
    reference: dict[tuple, set] = {}
    for read in reads:
        if read.key is not None and read.parity.status == "exact":
            reference.setdefault(read.key, set()).add(read.parity.sequences)
    conflicting = sum(1 for triples in reference.values() if len(triples) > 1)
    result = {
        "slice_length": slice_length,
        "reference_keys": len(reference),
        "reference_keys_with_several_triples": conflicting,
        "minimum_n": MIN_CONCORDANCE_N,
    }
    for name in DECODERS:
        n = discordant = skipped = 0
        for read in reads:
            decision = getattr(read, name)
            if decision.status != "corrected" or read.key is None:
                continue
            triples = reference.get(read.key)
            if not triples:
                continue
            if len(triples) > 1:
                skipped += 1
                continue
            n += 1
            discordant += decision.sequences != next(iter(triples))
        entry = _rate(discordant, n)
        entry["skipped_conflicting_reference"] = skipped
        entry["n_below_minimum"] = n < MIN_CONCORDANCE_N
        result[name] = entry
    return result


# ---------------------------------------------------------------------------
# 3. Permutation false acceptance
# ---------------------------------------------------------------------------

def permutation_false_acceptance(
    reads: Sequence[_Read],
    decoders: Mapping[str, object],
    *,
    seed: int = 1,
    max_permutations: int = DEFAULT_MAX_PERMUTATIONS,
) -> dict:
    """Section 3: non-exact reads decoded with the exact rounds of another read."""
    donors = [read for read in reads if read.parity.status == "exact"]
    targets = [
        read for read in reads
        if read.parity.status != "exact"
        and None not in read.parity.distances
        and sum(1 for distance in read.parity.distances if distance == 0) == 2
    ]
    rng = random.Random(seed)
    if len(targets) > max_permutations:
        targets = rng.sample(targets, max_permutations)
    tallies = {name: [0, 0] for name in decoders}  # n, accepted
    supported = 0
    attempted = 0
    calibration_counts = decoders["parity"].counts
    threshold = decoders["parity"].threshold
    for read in targets:
        position = next(p for p, d in enumerate(read.parity.distances) if d != 0)
        donor = None
        for _attempt in range(20):
            candidate = donors[rng.randrange(len(donors))] if donors else None
            if candidate is None:
                break
            if any(
                candidate.raws[p] != read.raws[p] for p in range(3) if p != position
            ):
                donor = candidate
                break
        if donor is None:
            continue
        attempted += 1
        raws = tuple(read.raws[p] if p == position else donor.raws[p] for p in range(3))
        quals = tuple(read.quals[p] if p == position else donor.quals[p] for p in range(3))
        for name, decoder in decoders.items():
            decision = decoder.decode(*raws, quals) if name == "quality" else decoder.decode(*raws)
            tallies[name][0] += 1
            tallies[name][1] += decision.status in ACCEPTED
        # Chance-real permutations: a neighbour of the non-exact window makes
        # a triple that is a supported cell in the calibration.
        index = decoders["parity"].indexes[ROUNDS[position]]
        for seq, _distance, _hamming in index.neighbours(raws[position]):
            triple = tuple(seq if p == position else raws[p] for p in range(3))
            if calibration_counts.get(triple, 0) > threshold:
                supported += 1
                break
    result = {
        "candidates": len(targets),
        "permuted": attempted,
        "permuted_with_a_supported_neighbour_triple": supported,
        "seed": seed,
    }
    for name, (n, accepted) in tallies.items():
        result[name] = _rate(accepted, n)
    return result


# ---------------------------------------------------------------------------
# 4. Unloaded Round-1 wells
# ---------------------------------------------------------------------------

def unloaded_round1(reads: Sequence[_Read], layout) -> dict:
    """Section 4: accepted reads in undeclared Round-1 wells (lower bound for R1 errors)."""
    state_of = getattr(layout, "round1_well_state", None)
    rows = layout.rounds[1].by_sequence
    winds = {}
    for sequence, row in rows.items():
        wind = getattr(row, "wind", None)
        if wind is None or state_of is None:
            return {"available": False, "reason": "the layout carries no Round-1 well states"}
        winds[sequence] = wind
    states = {wind: state_of(wind) for wind in set(winds.values())}
    total = len(states)
    unloaded = sum(1 for state in states.values() if state == "undeclared")
    result = {
        "available": True,
        "round1_wells": total,
        "undeclared_round1_wells": unloaded,
        "label": "lower bound for Round-1 errors",
    }
    for name in DECODERS:
        entry = {}
        for scope, statuses in (("accepted", ACCEPTED), ("corrected", ("corrected",))):
            n = hits = 0
            for read in reads:
                decision = getattr(read, name)
                if decision.status not in statuses:
                    continue
                n += 1
                hits += states[winds[decision.sequences[0]]] == "undeclared"
            rate = hits / n if n else None
            entry[scope] = {
                "reads": n,
                "reads_in_undeclared_wells": hits,
                "rate": rate,
                "round1_error_lower_bound": (
                    rate * total / unloaded if rate is not None and unloaded else None
                ),
            }
        result[name] = entry
    if not unloaded:
        result["note"] = "no undeclared Round-1 well: the lower bound cannot be computed"
    return result


# ---------------------------------------------------------------------------
# 5. Read-level comparison, truth
# ---------------------------------------------------------------------------

def parity_comparison(reads: Sequence[_Read]) -> dict:
    """Section 5: read-level comparison of the quality decoder with parity."""
    counts = dict.fromkeys(
        ("both_same", "both_different_triple", "recovered", "lost", "neither"), 0
    )
    pairs: dict[str, int] = {}
    for read in reads:
        p, q = read.parity, read.quality
        accepted_p = p.status in ACCEPTED
        accepted_q = q.status in ACCEPTED
        if accepted_p and accepted_q:
            counts["both_same" if p.sequences == q.sequences else "both_different_triple"] += 1
        elif accepted_q:
            counts["recovered"] += 1
        elif accepted_p:
            counts["lost"] += 1
        else:
            counts["neither"] += 1
        label = f"{p.status}->{q.status}"
        pairs[label] = pairs.get(label, 0) + 1
    counts["status_pairs"] = dict(sorted(pairs.items()))
    counts["reads"] = len(reads)
    return counts


def truth_summary(reads: Sequence[_Read]) -> dict | None:
    """Accuracy against the known true triple (synthetic records only)."""
    known = [read for read in reads if read.truth is not None]
    if not known:
        return None
    result = {"reads": len(known)}
    for name in DECODERS:
        correct = wrong = rejected = 0
        for read in known:
            decision = getattr(read, name)
            if decision.status not in ACCEPTED:
                rejected += 1
            elif tuple(decision.sequences) == tuple(read.truth):
                correct += 1
            else:
                wrong += 1
        accepted = correct + wrong
        result[name] = {
            "correct": correct,
            "wrong": wrong,
            "rejected": rejected,
            "false_acceptance": _rate(wrong, accepted),
        }
    return result


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def evaluate(
    records: Iterable,
    layout,
    calibration,
    profile,
    *,
    slice_length: int = DEFAULT_SLICE_LENGTH,
    seed: int = 1,
    max_permutations: int = DEFAULT_MAX_PERMUTATIONS,
    high_quality: int = DEFAULT_HIGH_QUALITY,
) -> dict:
    """Run both decoders over `records` and return the report of DESIGN.md 5.2.

    `records` yields `EvalRecord` (or tuples of its fields). `profile` carries
    the `DecoderProfile` attributes; its `mode` is ignored (both are run).
    """
    if not isinstance(slice_length, int) or slice_length < 1:
        raise _bd.BarcodeDecoderError(f"slice_length must be a positive integer; got {slice_length!r}")
    parity = _bd.make_decoder(layout, calibration, with_mode(profile, "parity"))
    quality = _bd.make_decoder(layout, calibration, with_mode(profile, "quality"))
    reads, stats = _decode_all(records, layout, parity, quality, profile, slice_length)
    duplicates = duplicate_concordance(reads, slice_length=slice_length)
    report = {
        "format": REPORT_FORMAT,
        "library": getattr(layout, "library", None),
        "arm": getattr(profile, "arm", None),
        "profile": profile.to_dict() if hasattr(profile, "to_dict") else dict(vars(profile)),
        "calibration": {
            "threshold": calibration.threshold,
            "n_sampled": calibration.n_sampled,
            "n_perfect": calibration.n_perfect,
        },
        "reads_gated": len(reads),
        "decode_stats": {name: value.to_dict() for name, value in stats.items()},
        "quality_routes": quality.counter_dict(),
        "mismatch_by_quality": mismatch_by_quality(
            reads, parity, quality.e_chem, high_quality=high_quality
        ),
        "duplicate_concordance": duplicates,
        "permutation_false_acceptance": permutation_false_acceptance(
            reads, {"parity": parity, "quality": quality}, seed=seed,
            max_permutations=max_permutations,
        ),
        "unloaded_round1": unloaded_round1(reads, layout),
        "parity_comparison": parity_comparison(reads),
        "truth": truth_summary(reads),
    }
    report["recommendation"] = recommend(duplicates)
    return report


N_BELOW_MINIMUM_REASON = (
    f"n below {MIN_CONCORDANCE_N:,}: enlarge the read sample (--max-reads)"
)


def recommend(duplicates: Mapping) -> dict:
    """Recommend ``quality`` only if its duplicate discordance is no worse than parity's.

    ``recommend_quality`` is None (withheld) when either decoder has fewer
    than `MIN_CONCORDANCE_N` duplicate-concordance reads; the rates and the
    n of both decoders are reported regardless.
    """
    parity, quality = duplicates["parity"], duplicates["quality"]
    small = bool(parity["n_below_minimum"] or quality["n_below_minimum"])
    result = {
        "recommend_quality": None,
        "parity_discordance": parity["rate"],
        "quality_discordance": quality["rate"],
        "parity_n": parity["n"],
        "quality_n": quality["n"],
        "minimum_n": MIN_CONCORDANCE_N,
        "n_below_minimum": small,
    }
    if small:
        result["reason"] = N_BELOW_MINIMUM_REASON
    elif parity["rate"] is None or quality["rate"] is None:
        result["reason"] = "duplicate concordance has no read for one of the decoders"
    elif quality["rate"] <= parity["rate"]:
        result["recommend_quality"] = True
        result["reason"] = "quality discordance is no worse than parity"
    else:
        result["recommend_quality"] = False
        result["reason"] = "quality discordance is worse than parity"
    return result


def enlarged_sample_size(current: int, recommendation: Mapping, limit: int) -> int:
    """Next read-sample size when the duplicate-concordance n is too small.

    Scaled to the shortfall of the smaller n (n grows about linearly with the
    sample), with 20 % head room, at least doubled, at most `limit`.
    """
    smallest = min(recommendation["parity_n"], recommendation["quality_n"])
    if smallest <= 0:
        factor = 4.0
    else:
        factor = max(2.0, 1.2 * MIN_CONCORDANCE_N / smallest)
    return min(limit, int(math.ceil(current * factor)))


def _fastq_records(pairs, max_reads: int, tally: dict | None = None):
    """Yield up to `max_reads` records; `tally["records"]` counts those produced."""
    try:
        from scripts.fastq_inputs import open_fastq_pair_records
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.fastq_inputs"):
            raise
        from fastq_inputs import open_fastq_pair_records
    produced = 0
    for pair in pairs:
        records = open_fastq_pair_records(pair.r1, pair.r2)
        try:
            for _h1, cdna, _q1, _h2, barcode, quality in records:
                yield EvalRecord(cdna, barcode, quality)
                produced += 1
                if tally is not None:
                    tally["records"] = produced
                if produced >= max_reads:
                    return
        finally:
            records.close()


def _write_json(payload: Mapping, path: str) -> None:
    directory = os.path.dirname(os.path.abspath(path))
    os.makedirs(directory, exist_ok=True)
    temporary = f"{path}.tmp.{os.getpid()}"
    try:
        with open(temporary, "w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2, sort_keys=False)
            handle.write("\n")
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def _import_sibling(name: str):
    try:
        return __import__(f"scripts.{name}", fromlist=[name])
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", f"scripts.{name}"):
            raise
        return __import__(name)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Evaluate the parity and quality-aware barcode decoders on one library and arm."
    )
    parser.add_argument("--config", required=True, help="pipeline config YAML")
    parser.add_argument("--library", required=True, help="libraries[].sublibrary_name")
    parser.add_argument("--arm", required=True, choices=("gex", "grna"))
    parser.add_argument("--out", required=True, help="JSON report to write")
    parser.add_argument("--calibration", help="process/barcode_calibration.tsv.gz to use")
    parser.add_argument("--max-reads", type=int, default=2_000_000,
                        help="read pairs of the first pass")
    parser.add_argument("--max-reads-limit", type=int, default=64_000_000,
                        help="largest read sample used when n is below 1,000")
    parser.add_argument("--slice-length", type=int, default=DEFAULT_SLICE_LENGTH)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--max-permutations", type=int, default=DEFAULT_MAX_PERMUTATIONS)
    parser.add_argument("--high-quality", type=int, default=DEFAULT_HIGH_QUALITY,
                        help="lowest Phred used for the e_chem estimate")
    arguments = parser.parse_args(argv)
    if arguments.max_reads < 1:
        parser.error("--max-reads must be at least 1")
    if arguments.max_reads_limit < arguments.max_reads:
        parser.error("--max-reads-limit must be at least --max-reads")

    pipeline_config = _import_sibling("pipeline_config")
    barcode_layout = _import_sibling("barcode_layout")
    fastq_inputs = _import_sibling("fastq_inputs")
    try:
        cfg = pipeline_config.load_config(arguments.config)
        fastq_inputs.check_fastq_inputs(cfg, config_path=arguments.config)
        layout = barcode_layout.load_layout(cfg, arguments.config, arguments.library, quiet=True)
        profile = pipeline_config.decoder_profile(cfg, arguments.arm)
        pairs = fastq_inputs.resolve_fastq_pairs(
            cfg, arguments.library, arguments.arm, config_path=arguments.config
        )
        if not pairs:
            raise fastq_inputs.FastqInputError(
                f"library {arguments.library!r} arm {arguments.arm}: no FASTQ pair found; "
                "check libraries[] prefixes and paths.fastq_dir"
            )
        section4 = unloaded_round1([], layout)
        if not section4["available"]:
            raise _bd.BarcodeDecoderError(
                f"library {arguments.library!r}: {section4['reason']} (barcode_layout API "
                "BarcodeRow.wind / BarcodeLayout.round1_well_state); section 4 of the "
                "report cannot be computed"
            )
        if arguments.calibration:
            calibration = _bd.read_calibration(arguments.calibration)
        else:
            sample = _bd.read_calibration_sample([pair.r2 for pair in pairs], layout, profile)
            calibration = _bd.calibrate(sample, layout, profile)
        max_reads = arguments.max_reads
        passes = []
        while True:
            tally = {"records": 0}
            report = evaluate(
                _fastq_records(pairs, max_reads, tally),
                layout,
                calibration,
                profile,
                slice_length=arguments.slice_length,
                seed=arguments.seed,
                max_permutations=arguments.max_permutations,
                high_quality=arguments.high_quality,
            )
            recommendation = report["recommendation"]
            exhausted = tally["records"] < max_reads
            passes.append({
                "max_reads": max_reads,
                "records_read": tally["records"],
                "fastq_exhausted": exhausted,
                "parity_n": recommendation["parity_n"],
                "quality_n": recommendation["quality_n"],
            })
            if (
                not recommendation["n_below_minimum"]
                or exhausted
                or max_reads >= arguments.max_reads_limit
            ):
                break
            max_reads = enlarged_sample_size(
                max_reads, recommendation, arguments.max_reads_limit
            )
            print(
                f"duplicate-concordance n below {MIN_CONCORDANCE_N:,} "
                f"(parity {recommendation['parity_n']}, quality {recommendation['quality_n']}); "
                f"rerunning with --max-reads {max_reads}",
                file=sys.stderr,
            )
    except (ValueError, OSError) as error:
        print(f"barcode_decoder_eval: error: {error}", file=sys.stderr)
        return 2
    report["inputs"] = {
        "config": arguments.config,
        "calibration": arguments.calibration,
        "max_reads": arguments.max_reads,
        "max_reads_limit": arguments.max_reads_limit,
        "max_reads_used": max_reads,
        "enlargements": passes,
        "pairs": [pair.r1 for pair in pairs],
    }
    _write_json(report, arguments.out)
    recommendation = report["recommendation"]
    print(f"wrote {arguments.out}")
    if recommendation["recommend_quality"] is None:
        print(f"recommend_quality: withheld ({recommendation['reason']})")
    else:
        print(f"recommend_quality: {recommendation['recommend_quality']} ({recommendation['reason']})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
