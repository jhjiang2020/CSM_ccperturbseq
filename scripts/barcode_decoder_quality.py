#!/usr/bin/env python3
"""Opt-in quality-aware cell-barcode decoder (DESIGN.md section 5.2).

Selected only by config: ``barcode_decoding.<arm>.mode: quality``.
`barcode_decoder.make_decoder` imports this module on demand and builds
``QualityDecoder(layout, calibration, profile, parity_decoder)``. The parity
decoder stays the default and is never changed by this module; the quality
decoder only reads its indexes, calibration counts and threshold.

Model (version 1, substitution only):

* Per base ``i`` of round ``r``:
  ``e_i = 1 - (1 - e_seq,i) * (1 - e_chem,r)`` with
  ``e_seq,i = 10 ** (-Q_i / 10)`` clipped to at most 0.75 (Phred+33 input)
  and ``e_chem,r`` the per-round synthesis/PCR error (``profile.e_chem``).
* Round likelihood of whitelist barcode ``c``:
  ``L_r(c) = prod_i (1 - e_i)`` over matching bases times ``e_i / 3`` over
  mismatching bases.
* Hypotheses: every candidate triple plus one junk hypothesis. A round whose
  window is an exact whitelist member is fixed to that barcode (as in the
  parity decoder); in every other round the candidates are all whitelist
  barcodes within Hamming distance ``profile.max_distance``
  (`RoundIndex.neighbours` with ``hamming_equal``).
  ``P(read | junk) = prod over non-exact rounds of 4 ** -length``; the triple
  likelihood is the product of ``L_r`` over the same non-exact rounds.
* Priors: junk gets ``junk_rate``; the candidate triples share
  ``1 - junk_rate`` in proportion to ``count + alpha``, where only triples
  whose calibration count is above ``prior_min_count`` (default: the parity
  threshold) have a positive prior. The prior is normalised over the
  candidate triples of the read.
* Accept the best triple iff its posterior (junk included) is at least
  ``min_posterior`` and it is the unique maximum.

Statuses: ``exact`` and ``no_match`` are the parity decisions unchanged.
``below_threshold``: no candidate triple has a positive prior;
``ambiguous``: otherwise not accepted; ``corrected``: accepted.
Reads outside the substitution model are decided by the parity rule:
a read that parity accepts through an indel-type candidate
(``parity_indel_passthrough``), and a read with a round that has Levenshtein
but no Hamming candidates (``parity_indel_only_round``). ``Decision.distances``
always holds the parity (minimum Levenshtein) distances, so the read
statistics of `barcode_decoder.DecodeStats` keep their meaning.
"""

from __future__ import annotations

import itertools
import math
import sys
from typing import Mapping, Sequence

try:
    import scripts.barcode_decoder as _bd
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_decoder"):
        raise
    import barcode_decoder as _bd

ROUNDS = (1, 2, 3)
PHRED_OFFSET = 33
MAX_PHRED_CODE = 126
MAX_SEQUENCING_ERROR = 0.75
TIE_RELATIVE_TOLERANCE = 1e-12

# Counters kept by every QualityDecoder (see `QualityDecoder.counters`).
COUNTER_NAMES = (
    "decoded_calls",
    "parity_exact",
    "parity_no_match",
    "parity_indel_passthrough",
    "parity_indel_only_round",
    "quality_corrected",
    "quality_ambiguous",
    "quality_below_threshold",
)


def sequencing_error(phred: int) -> float:
    """``10 ** (-Q / 10)`` clipped to at most 0.75."""
    return min(MAX_SEQUENCING_ERROR, 10.0 ** (-phred / 10.0))


def per_base_error(phred: int, e_chem: float) -> float:
    """``e_i = 1 - (1 - e_seq,i)(1 - e_chem,r)``."""
    return 1.0 - (1.0 - sequencing_error(phred)) * (1.0 - e_chem)


def _phred_codes(qual) -> list[int]:
    if isinstance(qual, (bytes, bytearray)):
        return list(qual)
    return [ord(char) for char in qual]


def round_likelihood(raw: str, candidate: str, qual, e_chem: float) -> float:
    """``L_r(c)``: product of ``1 - e_i`` on matches and ``e_i / 3`` on mismatches.

    `qual` is the Phred+33 quality string (or bytes) of the window `raw`.
    """
    codes = _phred_codes(qual)
    if len(codes) != len(raw) or len(candidate) != len(raw):
        raise _bd.BarcodeDecoderError(
            "round_likelihood needs a window, a candidate and a quality string of one length"
        )
    likelihood = 1.0
    for base, expected, code in zip(raw, candidate, codes):
        error = per_base_error(code - PHRED_OFFSET, e_chem)
        likelihood *= (1.0 - error) if base == expected else error / 3.0
    return likelihood


def triple_posteriors(
    likelihoods: Mapping[tuple, float],
    prior_weights: Mapping[tuple, float],
    junk_likelihood: float,
    junk_rate: float,
) -> tuple[dict[tuple, float], float]:
    """Posterior of each triple and of junk.

    `prior_weights` holds ``count + alpha`` for the triples with a positive
    prior (others are absent or zero). Triple priors are
    ``(1 - junk_rate) * w / sum(w)``; junk prior is ``junk_rate``. Returns
    ``({triple: posterior}, junk_posterior)``; an empty mapping and None when
    no triple has a positive prior.
    """
    total_prior = sum(weight for weight in prior_weights.values() if weight > 0)
    if total_prior <= 0:
        return {}, None
    weights = {}
    for triple, weight in prior_weights.items():
        if weight > 0:
            weights[triple] = (1.0 - junk_rate) * weight / total_prior * likelihoods[triple]
    junk_weight = junk_rate * junk_likelihood
    evidence = sum(weights.values()) + junk_weight
    if evidence <= 0:
        return {triple: 0.0 for triple in weights}, 0.0
    return (
        {triple: weight / evidence for triple, weight in weights.items()},
        junk_weight / evidence,
    )


def _number(value, key: str, *, low: float, high: float, low_open: bool, high_open: bool) -> float:
    ok = isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)
    if ok:
        ok = (value > low if low_open else value >= low) and (
            value < high if high_open else value <= high
        )
    if not ok:
        interval = f"{'(' if low_open else '['}{low}, {high}{')' if high_open else ']'}"
        raise _bd.BarcodeDecoderError(f"config key {key} must be a number in {interval}; got {value!r}")
    return float(value)


class QualityDecoder:
    """Quality-aware decoder; built by `barcode_decoder.make_decoder`.

    `parity` is the `ParityDecoder` of the same layout and calibration; its
    decisions are returned unchanged for exact, no-match and indel reads.
    `counters` counts the route each decoded read took (`COUNTER_NAMES`);
    combine the counters of several workers with `merge_counters`.
    """

    mode = "quality"
    needs_qualities = True

    def __init__(self, layout, calibration, profile, parity):
        arm = getattr(profile, "arm", "?")
        key = f"barcode_decoding.{arm}"
        self.config_key = key
        self.parity = parity
        self.indexes = parity.indexes
        self.counts = calibration.counts
        self.threshold = int(calibration.threshold)
        self.max_distance = int(profile.max_distance)
        self.min_posterior = _number(
            profile.min_posterior, f"{key}.min_posterior",
            low=0.0, high=1.0, low_open=True, high_open=False,
        )
        self.junk_rate = _number(
            profile.junk_rate, f"{key}.junk_rate", low=0.0, high=1.0, low_open=False, high_open=True
        )
        self.alpha = _number(
            profile.alpha, f"{key}.alpha", low=0.0, high=math.inf, low_open=False, high_open=True
        )
        e_chem = tuple(profile.e_chem)
        if len(e_chem) != 3:
            raise _bd.BarcodeDecoderError(
                f"config key {key}.e_chem must hold three values (Rounds 1, 2, 3); got {e_chem!r}"
            )
        self.e_chem = tuple(
            _number(value, f"{key}.e_chem", low=0.0, high=1.0, low_open=False, high_open=True)
            for value in e_chem
        )
        prior_min_count = profile.prior_min_count
        if prior_min_count is None:
            prior_min_count = self.threshold
        elif isinstance(prior_min_count, bool) or not isinstance(prior_min_count, int) or prior_min_count < 0:
            raise _bd.BarcodeDecoderError(
                f"config key {key}.prior_min_count must be empty or an integer of at least 0; "
                f"got {prior_min_count!r}"
            )
        self.prior_min_count = int(prior_min_count)
        # Per round, per Phred+33 code: (probability of a match, of one given mismatch).
        self._base_tables = tuple(
            tuple(
                (1.0 - per_base_error(code - PHRED_OFFSET, chem),
                 per_base_error(code - PHRED_OFFSET, chem) / 3.0)
                for code in range(MAX_PHRED_CODE + 1)
            )
            for chem in self.e_chem
        )
        self.lengths = tuple(self.indexes[rnd].length for rnd in ROUNDS)
        self._junk_factor = tuple(4.0 ** -length for length in self.lengths)
        module = sys.modules.get(type(parity).__module__)
        self._Decision = getattr(module, "Decision", _bd.Decision)
        self.counters = dict.fromkeys(COUNTER_NAMES, 0)

    # -- public ----------------------------------------------------------

    def prior_weight(self, triple) -> float:
        """``count + alpha`` when the calibration count is above `prior_min_count`, else 0."""
        count = self.counts.get(triple, 0)
        return count + self.alpha if count > self.prior_min_count else 0.0

    def counter_dict(self) -> dict[str, int]:
        """A copy of the route counters."""
        return dict(self.counters)

    def decode(self, raw1: str, raw2: str, raw3: str, quals=None):
        """Decode three windows (`str`) with their Phred+33 quality strings."""
        counters = self.counters
        counters["decoded_calls"] += 1
        parity_decision = self.parity.decode(raw1, raw2, raw3)
        status = parity_decision.status
        if status == "exact":
            counters["parity_exact"] += 1
            return parity_decision
        if status == "no_match":
            counters["parity_no_match"] += 1
            return parity_decision
        if quals is None:
            raise _bd.BarcodeDecoderError(
                f"config key {self.config_key}.mode is 'quality', which needs the quality "
                "strings of the barcode windows, but the caller passed none; pass the "
                f"barcode-read qualities or set {self.config_key}.mode to 'parity'"
            )
        raws = (raw1, raw2, raw3)
        distances = parity_decision.distances
        candidates: list[tuple[str, ...]] = []
        indel_only = False
        for position, rnd in enumerate(ROUNDS):
            if distances[position] == 0:
                candidates.append((raws[position],))
                continue
            neighbours = self.indexes[rnd].neighbours(raws[position])
            substitution = tuple(seq for seq, _distance, hamming in neighbours if hamming)
            if not substitution:
                indel_only = True
            candidates.append(substitution)
        if status == "corrected":
            accepted = parity_decision.sequences
            for position in range(3):
                if distances[position] and accepted[position] not in candidates[position]:
                    counters["parity_indel_passthrough"] += 1
                    return parity_decision
        if indel_only:
            counters["parity_indel_only_round"] += 1
            return parity_decision
        return self._posterior_decision(raws, quals, candidates, distances)

    def decode_bytes(self, raw1: bytes, raw2: bytes, raw3: bytes, quals=None):
        """As `decode`, for windows and qualities given as `bytes`."""
        if quals is not None:
            quals = tuple(window.decode("latin-1") for window in quals)
        return self.decode(raw1.decode("latin-1"), raw2.decode("latin-1"), raw3.decode("latin-1"), quals)

    # -- internals ---------------------------------------------------------

    def _round_likelihood(self, position: int, raw: str, candidate: str, codes: Sequence[int]) -> float:
        table = self._base_tables[position]
        likelihood = 1.0
        for base, expected, code in zip(raw, candidate, codes):
            match, mismatch = table[code]
            likelihood *= match if base == expected else mismatch
        return likelihood

    def _posterior_decision(self, raws, quals, candidates, distances):
        counters = self.counters
        Decision = self._Decision
        inexact = [position for position in range(3) if distances[position] != 0]
        per_round: list[dict[str, float]] = []
        for position in range(3):
            if position not in inexact:
                per_round.append({candidates[position][0]: 1.0})
                continue
            raw, qual = raws[position], quals[position]
            codes = _phred_codes(qual)
            if len(codes) != len(raw):
                raise _bd.BarcodeDecoderError(
                    f"round {ROUNDS[position]}: the quality window has {len(codes)} "
                    f"characters but the barcode window has {len(raw)}"
                )
            for code in codes:
                if code < PHRED_OFFSET or code > MAX_PHRED_CODE:
                    raise _bd.BarcodeDecoderError(
                        f"round {ROUNDS[position]}: quality character {chr(code)!r} is not "
                        "Phred+33 (codes 33-126)"
                    )
            per_round.append(
                {
                    candidate: self._round_likelihood(position, raw, candidate, codes)
                    for candidate in candidates[position]
                }
            )
        likelihoods = {}
        priors = {}
        for triple in itertools.product(*(tuple(table) for table in per_round)):
            weight = self.prior_weight(triple)
            if weight > 0:
                priors[triple] = weight
                likelihoods[triple] = per_round[0][triple[0]] * per_round[1][triple[1]] * per_round[2][triple[2]]
        junk = 1.0
        for position in inexact:
            junk *= self._junk_factor[position]
        posteriors, _junk_posterior = triple_posteriors(likelihoods, priors, junk, self.junk_rate)
        if not posteriors:
            counters["quality_below_threshold"] += 1
            return Decision("below_threshold", None, distances, 0.0)
        best_triple, best = None, -1.0
        for triple, value in posteriors.items():  # insertion order: deterministic
            if value > best:
                best_triple, best = triple, value
        tied = any(
            triple != best_triple and value >= best * (1.0 - TIE_RELATIVE_TOLERANCE)
            for triple, value in posteriors.items()
        )
        if best >= self.min_posterior and not tied:
            counters["quality_corrected"] += 1
            return Decision("corrected", best_triple, distances, best)
        counters["quality_ambiguous"] += 1
        return Decision("ambiguous", None, distances, best)


def merge_counters(*counters: Mapping[str, int]) -> dict[str, int]:
    """Sum the `QualityDecoder.counters` of several workers."""
    total = dict.fromkeys(COUNTER_NAMES, 0)
    for mapping in counters:
        for name, value in mapping.items():
            total[name] = total.get(name, 0) + int(value)
    return total
