"""Barcode evidence labels for barcodes that are not cells (Step 5).

Implements `.agents/dev/native_gex_v3/cell_calling/BARCODE_TO_CELL_DESIGN.md`
(B2C) section 5. For each sublibrary with a guide arm, Step 5 builds one table
of every barcode with at least one transcript or one guide UMI and labels it
with one of six classes. The labels never change the cell set (decision D8):
`called` is an input (the GEX call), never an output.

Classes, first match wins (``CLASSES``):

``cell``
    called by the GEX knee of its sample.
``copy_other_sublibrary``
    not called; a guide is detected; a *matchable cell* of **another**
    sublibrary of the comparison set has the same three Round-1/2/3 wells and
    the same top construct.
``neighbour_one_round``
    not called; a guide is detected; a matchable cell of the **same**
    sublibrary differs in exactly one round's well and has the same top
    construct.
``guide_detected_not_called``
    not called; a guide is detected; neither of the above.
``near_threshold``
    Round-1 well in a sample; not called; no guide detected;
    ``2 * count >= threshold`` (``count < threshold`` follows from "not called"
    when the call succeeded). No label when the sample's call failed.
``background``
    everything else.

Definitions (B2C 5):

* *Top construct* of a barcode: the construct (``pair_id`` of the Step 4
  ledger) with the most UMIs (``umi_count``, all UMIs) summed over both
  positions and all its groups; ties go to the first construct name in string
  order. Groups with no construct (empty ``pair_id``) never count.
* *Matchable cells*: called cells with at least one UMI on a construct. They
  need no detected guide.
* *Comparison set*: the sublibraries of the run that have a guide arm.
* A guide is *detected* in a barcode when the barcode has a row in Step 4's
  guide table (``grna_cell_guides``), i.e. the B2C 4.3 rule applied by Step 4
  to every barcode.

Barcodes of declared excluded Round-1 wells (B2C 3.5) have no sample, hence no
threshold and no rank; they are never called (a called key there is an
error) and may still be labelled a copy (or a neighbour). Undeclared wells are
treated the same way.

Chance expectations (B2C 5), printed beside every count:

* copies: the sum, over candidate barcodes (not called, a guide detected) and
  over the other sublibraries ``s`` of the comparison set, of
  ``(called cells of s / barcode space of s) * f_s(top)``, where ``f_s(top)``
  is the frequency of the candidate's top construct among the matchable cells
  of ``s``;
* neighbours, computed after copies are removed: the sum over the remaining
  candidates of ``1 - (1 - p)^n``, with ``n`` the number of matchable cells of
  the sublibrary one round away from the candidate and ``p`` the frequency of
  the candidate's top construct among the sublibrary's matchable cells; also
  reported per round that differs (``n`` restricted to that round).

Keys. The module works on the three-well key ``w1_w2_w3`` of one sublibrary,
parsed with ``BarcodeLayout.parse_cell_key``; the caller removes the
positional sublibrary prefix of Step 4 keys with
``barcode_layout.split_prefixed_key`` and nowhere else. Barcodes of different
sublibraries are compared on their well indices ``(w1, w2, w3)``.

Warnings (never errors), per sublibrary, denominator = the sublibrary's called
cells, barcodes of excluded wells left out of the numerator:
``auto_detect.max_guide_not_called_fraction`` (class
``guide_detected_not_called``) and ``auto_detect.max_copy_fraction`` (class
``copy_other_sublibrary``); per (sublibrary, sample):
``auto_detect.cell_rule_disagreement`` on the comparison rules of the
cell-calling QC record.

Pure functions plus one writer (``write_table``) that goes through
``grna_io.deterministic_gzip_text``. Imports numpy, pandas and ``grna_io``.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd

try:
    import scripts.grna_io as grna_io
except ModuleNotFoundError as _error:
    if _error.name not in ("scripts", "scripts.grna_io"):
        raise
    import grna_io

TABLE_FORMAT = "csm-barcode-evidence v1"
DIRECTORY = "barcode_evidence"

CELL = "cell"
COPY = "copy_other_sublibrary"
NEIGHBOUR = "neighbour_one_round"
GUIDE_NOT_CALLED = "guide_detected_not_called"
NEAR_THRESHOLD = "near_threshold"
BACKGROUND = "background"
CLASSES = (CELL, COPY, NEIGHBOUR, GUIDE_NOT_CALLED, NEAR_THRESHOLD, BACKGROUND)

WELL_STATE_SAMPLE = "sample"
WELL_STATE_EXCLUDED = "excluded"
WELL_STATES = ("sample", "excluded", "undeclared")
ROUNDS = (1, 2, 3)

TABLE_COLUMNS = [
    "bc_wells", "sublibrary", "sample", "bc1_well", "round1_well_state", "tscp_count",
    "rank", "threshold", "called", "guide_umis", "guide_umis_r2", "n_guides_detected",
    "top_construct", "top_construct_umis", "top_construct_share", "barcode_class",
    "copy_sublibraries", "neighbour_rounds",
]

WARNING_KEYS = {
    GUIDE_NOT_CALLED: "auto_detect.max_guide_not_called_fraction",
    COPY: "auto_detect.max_copy_fraction",
}


class EvidenceError(ValueError):
    """Inconsistent inputs to the evidence table (names the input at fault)."""


Winds = Tuple[int, int, int]


@dataclass
class SublibraryCells:
    """What the copy class needs from one sublibrary of the comparison set.

    ``matchable`` maps the well indices of each matchable cell to its top
    construct; ``n_called`` and ``barcode_space`` enter the copy chance.
    """

    sublibrary: str
    n_called: int
    barcode_space: int
    matchable: Dict[Winds, str] = field(default_factory=dict)

    def frequencies(self) -> Dict[str, float]:
        return construct_frequencies(self.matchable.values())


@dataclass
class EvidenceResult:
    table: pd.DataFrame
    summary: Dict[str, Any]


# ---------------------------------------------------------------------------
# Building blocks
# ---------------------------------------------------------------------------


def top_constructs(ledger: pd.DataFrame) -> pd.DataFrame:
    """Per barcode: guide UMIs (both counts) and the top construct.

    ``ledger`` holds one row per Step 4 group with columns ``key``,
    ``umi_count``, ``umi_count_r2`` (optional) and ``pair_id`` (optional;
    empty for a group with no construct). Returns a frame indexed by key with
    ``guide_umis``, ``guide_umis_r2``, ``top_construct`` ('' when no UMI is on
    a construct), ``top_construct_umis`` and ``top_construct_share`` (top
    construct UMIs / guide UMIs).
    """
    if "key" not in ledger.columns or "umi_count" not in ledger.columns:
        raise EvidenceError("the Step 4 ledger needs the columns bc_wells and umi_count")
    frame = pd.DataFrame({
        "key": np.asarray(ledger["key"], dtype=object),
        "umi": pd.to_numeric(ledger["umi_count"]).to_numpy(dtype=np.int64),
        "umi_r2": (pd.to_numeric(ledger["umi_count_r2"]).to_numpy(dtype=np.int64)
                   if "umi_count_r2" in ledger.columns else np.zeros(len(ledger), dtype=np.int64)),
        "construct": (np.asarray(ledger["pair_id"].astype(object).where(ledger["pair_id"].notna(), ""),
                                 dtype=object)
                      if "pair_id" in ledger.columns else np.full(len(ledger), "", dtype=object)),
    })
    totals = frame.groupby("key", sort=True)[["umi", "umi_r2"]].sum()
    result = pd.DataFrame(index=pd.Index(np.asarray(totals.index, dtype=object), dtype=object, name="key"))
    result["guide_umis"] = totals["umi"].to_numpy(dtype=np.int64)
    result["guide_umis_r2"] = totals["umi_r2"].to_numpy(dtype=np.int64)
    on_construct = frame.loc[(frame["construct"] != "") & (frame["umi"] > 0)]
    per_construct = on_construct.groupby(["key", "construct"], sort=True)["umi"].sum().reset_index()
    # Most UMIs first, then the first construct name in string order.
    per_construct = per_construct.sort_values(["key", "umi", "construct"], ascending=[True, False, True],
                                              kind="mergesort")
    best = per_construct.drop_duplicates("key", keep="first").set_index("key")
    result["top_construct"] = pd.Series(best["construct"], dtype=object).reindex(result.index).fillna("") \
        .astype(object)
    result["top_construct_umis"] = best["umi"].reindex(result.index).fillna(0).to_numpy(dtype=np.int64)
    with np.errstate(divide="ignore", invalid="ignore"):
        share = np.where(result["guide_umis"].to_numpy() > 0,
                         result["top_construct_umis"].to_numpy() / np.maximum(result["guide_umis"].to_numpy(), 1),
                         np.nan)
    result["top_construct_share"] = share
    return result


def construct_frequencies(constructs: Iterable[str]) -> Dict[str, float]:
    """Frequency of each construct among the given top constructs ('' ignored)."""
    values = [value for value in constructs if value]
    if not values:
        return {}
    counts: Dict[str, int] = {}
    for value in values:
        counts[value] = counts.get(value, 0) + 1
    return {name: count / len(values) for name, count in counts.items()}


def matchable_cells(called_winds: Mapping[str, Winds], tops: pd.DataFrame) -> Dict[Winds, str]:
    """Matchable cells: called barcodes with at least one UMI on a construct.

    ``called_winds`` maps each called key to its well indices; ``tops`` is the
    result of :func:`top_constructs`.
    """
    result: Dict[Winds, str] = {}
    top = tops["top_construct"] if len(tops) else pd.Series(dtype=object)
    for key, winds in called_winds.items():
        construct = top.get(key, "")
        if isinstance(construct, str) and construct:
            result[winds] = construct
    return result


def _pair_index(matchable: Mapping[Winds, str]) -> Dict[int, Dict[Tuple[int, int], List[Tuple[int, str]]]]:
    """For each round, the matchable cells grouped by the wells of the two other rounds."""
    index: Dict[int, Dict[Tuple[int, int], List[Tuple[int, str]]]] = {rnd: {} for rnd in ROUNDS}
    for winds, construct in matchable.items():
        for rnd in ROUNDS:
            others = tuple(w for r, w in zip(ROUNDS, winds) if r != rnd)
            index[rnd].setdefault(others, []).append((winds[rnd - 1], construct))
    return index


def neighbours_by_round(winds: Winds, construct: str,
                        index: Mapping[int, Mapping[Tuple[int, int], Sequence[Tuple[int, str]]]]
                        ) -> Tuple[Dict[int, int], List[int]]:
    """Matchable cells one round away from ``winds``: count per round, and the
    rounds in which one of them has the same top construct."""
    counts: Dict[int, int] = {}
    matches: List[int] = []
    for rnd in ROUNDS:
        others = tuple(w for r, w in zip(ROUNDS, winds) if r != rnd)
        entries = [(w, c) for w, c in index[rnd].get(others, ()) if w != winds[rnd - 1]]
        counts[rnd] = len(entries)
        if construct and any(c == construct for _, c in entries):
            matches.append(rnd)
    return counts, matches


def chance_neighbour(p: float, n: int) -> float:
    """Probability that at least one of ``n`` cells carries a construct of frequency ``p``."""
    if p <= 0 or n <= 0:
        return 0.0
    return 1.0 - (1.0 - p) ** n


# ---------------------------------------------------------------------------
# One sublibrary
# ---------------------------------------------------------------------------


def classify_sublibrary(*, sublibrary: str, layout: Any, counts: Mapping[str, int] | pd.Series,
                        ledger: pd.DataFrame, detected: Mapping[str, int], called: Set[str],
                        thresholds: Mapping[str, Optional[int]], input_min_tscp: int,
                        others: Mapping[str, SublibraryCells],
                        comparison_set: Sequence[str]) -> EvidenceResult:
    """The evidence table and summary of one sublibrary (B2C 5).

    sublibrary      name of the sublibrary.
    layout          its ``BarcodeLayout`` (keys, Round-1 well states, samples).
    counts          transcript count per three-well key (Step 1a's all-barcode
                    table ``process/aw_uf_bc_counts.csv``).
    ledger          Step 4 ledger rows of this sublibrary, prefix removed:
                    columns ``key``, ``umi_count``, optional ``umi_count_r2``
                    and ``pair_id``.
    detected        number of distinct guides detected per key (Step 4 guide
                    table); keys absent have none.
    called          three-well keys of the GEX-called cells of this sublibrary.
    thresholds      per sample, the cell-calling threshold (None when the call
                    failed).
    input_min_tscp  ``cell_calling.input_min_tscp`` (the population the knee
                    used; ranks are recomputed on it per sample).
    others          the other sublibraries of the comparison set.
    comparison_set  names of all sublibraries of the comparison set.
    """
    counts = pd.Series(counts, dtype="int64") if not isinstance(counts, pd.Series) else counts
    counts = counts[counts.to_numpy() > 0]
    tops = top_constructs(ledger) if len(ledger) else top_constructs(
        pd.DataFrame({"key": pd.Series(dtype=object), "umi_count": pd.Series(dtype="int64")}))
    with_guides = tops.index[tops["guide_umis"].to_numpy() > 0]
    keys = sorted(set(map(str, counts.index)) | set(map(str, with_guides)))
    called = set(called)
    missing = sorted(called - set(map(str, counts.index)))
    if missing:
        raise EvidenceError(
            f"sublibrary {sublibrary}: {len(missing)} called cell(s) have no transcript count in "
            f"process/aw_uf_bc_counts.csv (first: {missing[0]}); the GEX products and Step 1a "
            "tables disagree")

    winds_by_key: Dict[str, Winds] = {}
    for key in keys:
        try:
            winds_by_key[key] = tuple(layout.parse_cell_key(key))  # type: ignore[assignment]
        except ValueError as error:
            raise EvidenceError(f"sublibrary {sublibrary}: {error}") from None
    state_by_w1: Dict[int, str] = {}
    sample_by_w1: Dict[int, str] = {}
    for w1 in sorted({winds[0] for winds in winds_by_key.values()}):
        state_by_w1[w1] = layout.round1_well_state(w1)
        sample_by_w1[w1] = layout.sample_for_round1_wind(w1) or ""
    for key in called:
        if state_by_w1[winds_by_key[key][0]] != WELL_STATE_SAMPLE:
            raise EvidenceError(
                f"sublibrary {sublibrary}: called cell {key} lies in Round-1 well "
                f"{layout.well_label(1, winds_by_key[key][0])}, which is in no sample "
                f"({state_by_w1[winds_by_key[key][0]]}); excluded wells are never called")
    unknown = sorted({sample for sample in sample_by_w1.values() if sample} - set(thresholds))
    if unknown:
        raise EvidenceError(
            f"sublibrary {sublibrary}: no cell-calling record for sample(s) {unknown} in "
            "process/cell_calling_qc.json")

    table = pd.DataFrame({"bc_wells": np.asarray(keys, dtype=object)})
    table["sublibrary"] = sublibrary
    w1s = np.fromiter((winds_by_key[key][0] for key in keys), dtype=np.int64, count=len(keys))
    table["sample"] = np.asarray([sample_by_w1[w] for w in w1s], dtype=object)
    labels = {w: layout.well_label(1, int(w)) for w in set(w1s.tolist())}
    table["bc1_well"] = np.asarray([labels[w] for w in w1s], dtype=object)
    table["round1_well_state"] = np.asarray([state_by_w1[w] for w in w1s], dtype=object)
    table["tscp_count"] = counts.reindex(keys).fillna(0).to_numpy(dtype=np.int64)

    # Rank per sample on the population the call used; threshold per sample.
    rank = pd.Series(pd.NA, index=table.index, dtype="Int64")
    threshold = pd.Series(pd.NA, index=table.index, dtype="Int64")
    for sample, value in thresholds.items():
        in_sample = table["sample"].to_numpy() == sample
        if value is not None:
            threshold[in_sample] = int(value)
        population = in_sample & (table["tscp_count"].to_numpy() >= int(input_min_tscp))
        if population.any():
            rank[population] = table.loc[population, "tscp_count"].rank(
                ascending=False, method="min").astype("int64").to_numpy()
    table["rank"] = rank
    table["threshold"] = threshold
    is_called = np.asarray([key in called for key in keys], dtype=bool)
    table["called"] = is_called

    tops_here = tops.reindex(keys)
    table["guide_umis"] = tops_here["guide_umis"].fillna(0).to_numpy(dtype=np.int64)
    table["guide_umis_r2"] = tops_here["guide_umis_r2"].fillna(0).to_numpy(dtype=np.int64)
    n_detected = np.asarray([int(detected.get(key, 0)) for key in keys], dtype=np.int64)
    table["n_guides_detected"] = n_detected
    table["top_construct"] = np.asarray(tops_here["top_construct"].fillna("").astype(object), dtype=object)
    table["top_construct_umis"] = tops_here["top_construct_umis"].fillna(0).to_numpy(dtype=np.int64)
    table["top_construct_share"] = tops_here["top_construct_share"].to_numpy(dtype=float)

    called_winds = {key: winds_by_key[key] for key in keys if key in called}
    own = matchable_cells(called_winds, tops)
    own_freq = construct_frequencies(own.values())
    index = _pair_index(own)
    other_freq = {name: cells.frequencies() for name, cells in others.items()}

    candidates = (~is_called) & (n_detected > 0)
    classes = np.full(len(keys), BACKGROUND, dtype=object)
    copy_of = np.full(len(keys), "", dtype=object)
    neighbour_rounds = np.full(len(keys), "", dtype=object)
    chance_copy = 0.0
    chance_neighbour_total = 0.0
    chance_by_round = {rnd: 0.0 for rnd in ROUNDS}
    observed_by_round = {rnd: 0 for rnd in ROUNDS}
    top_values = table["top_construct"].to_numpy()
    for i in np.flatnonzero(candidates):
        key, winds, construct = keys[i], winds_by_key[keys[i]], top_values[i]
        for name, cells in others.items():
            if cells.barcode_space > 0 and construct:
                chance_copy += cells.n_called / cells.barcode_space * other_freq[name].get(construct, 0.0)
        copies = [name for name, cells in sorted(others.items())
                  if construct and cells.matchable.get(winds) == construct]
        if copies:
            classes[i] = COPY
            copy_of[i] = ",".join(copies)
            continue
        per_round, matches = neighbours_by_round(winds, construct, index)
        p = own_freq.get(construct, 0.0)
        chance_neighbour_total += chance_neighbour(p, sum(per_round.values()))
        for rnd in ROUNDS:
            chance_by_round[rnd] += chance_neighbour(p, per_round[rnd])
        if matches:
            classes[i] = NEIGHBOUR
            neighbour_rounds[i] = ",".join(str(rnd) for rnd in matches)
            for rnd in matches:
                observed_by_round[rnd] += 1
        else:
            classes[i] = GUIDE_NOT_CALLED
    classes[is_called] = CELL
    thresholds_array = table["threshold"].to_numpy(dtype=float, na_value=np.nan)
    near = ((~is_called) & (n_detected == 0)
            & (table["round1_well_state"].to_numpy() == WELL_STATE_SAMPLE)
            & ~np.isnan(thresholds_array)
            & (2 * table["tscp_count"].to_numpy(dtype=float) >= np.nan_to_num(thresholds_array, nan=np.inf)))
    classes[near] = NEAR_THRESHOLD
    table["barcode_class"] = classes
    table["copy_sublibraries"] = copy_of
    table["neighbour_rounds"] = neighbour_rounds
    table = table[TABLE_COLUMNS]

    excluded_mask = table["round1_well_state"].to_numpy() != WELL_STATE_SAMPLE
    class_counts = {name: int((classes == name).sum()) for name in CLASSES}
    outside_counts = {name: int(((classes == name) & excluded_mask).sum()) for name in CLASSES}
    n_called = int(is_called.sum())

    def fraction(name: str) -> Optional[float]:
        if not n_called:
            return None
        return (class_counts[name] - outside_counts[name]) / n_called

    summary = {
        "sublibrary": sublibrary,
        "n_rows": int(len(table)),
        "n_called": n_called,
        "n_matchable_cells": len(own),
        "class_counts": class_counts,
        "class_counts_outside_sample_wells": outside_counts,
        "chance": {
            COPY: chance_copy,
            NEIGHBOUR: chance_neighbour_total,
            "neighbour_by_round": {str(rnd): chance_by_round[rnd] for rnd in ROUNDS},
        },
        "neighbours_by_round": {str(rnd): observed_by_round[rnd] for rnd in ROUNDS},
        "guide_not_called_fraction": fraction(GUIDE_NOT_CALLED),
        "copy_fraction": fraction(COPY),
        "barcodes_with_guide_umi_not_called": int(((table["guide_umis"].to_numpy() > 0) & ~is_called).sum()),
        "barcodes_with_detected_guide_not_called": int(candidates.sum()),
        "comparison_set": list(comparison_set),
    }
    return EvidenceResult(table=table.reset_index(drop=True), summary=summary)


# ---------------------------------------------------------------------------
# Warnings
# ---------------------------------------------------------------------------


def evidence_warnings(summary: Mapping[str, Any], options: Mapping[str, Any]) -> List[Dict[str, Any]]:
    """The two label warnings of one sublibrary (B2C 5).

    ``options`` is ``pipeline_config.auto_detect_options(cfg)``. A fraction
    above its level is a warning; with no called cell no fraction exists and
    nothing is reported.
    """
    found = []
    for name, field_name, option in ((GUIDE_NOT_CALLED, "guide_not_called_fraction", "max_guide_not_called_fraction"),
                                     (COPY, "copy_fraction", "max_copy_fraction")):
        observed = summary.get(field_name)
        level = float(options[option])
        if observed is not None and observed > level:
            # DESIGN 18.5 item 7: the value is a ratio per called cell (the labelled
            # barcodes need not be called cells, so it can exceed 1), not a fraction.
            labelled = ((summary.get("class_counts") or {}).get(name, 0)
                        - (summary.get("class_counts_outside_sample_wells") or {}).get(name, 0))
            found.append({
                "check": WARNING_KEYS[name], "sublibrary": summary["sublibrary"], "sample": "",
                "observed": float(observed), "level": level,
                "message": (f"sublibrary {summary['sublibrary']}: {labelled:,} barcodes labelled {name} "
                            f"(excluded wells left out) against {summary.get('n_called', 0):,} called "
                            f"cells, {observed:.3f} per called cell, above "
                            f"{WARNING_KEYS[name]} {level:g} per called cell"),
            })
    return found


def rule_disagreement_warnings(records: Iterable[Mapping[str, Any]], level: float) -> List[Dict[str, Any]]:
    """``auto_detect.cell_rule_disagreement`` per (sublibrary, sample).

    ``records`` are the per-sample records of ``process/cell_calling_qc.json``
    (their ``comparison_rules`` hold ``relative_difference_from_knee``). A
    comparison rule that differs from the knee by more than ``level`` is a
    warning, never an error.
    """
    found = []
    for record in records:
        for rule, result in sorted((record.get("comparison_rules") or {}).items()):
            difference = (result or {}).get("relative_difference_from_knee")
            if difference is None or (isinstance(difference, float) and math.isnan(difference)):
                continue
            if abs(float(difference)) > level:
                found.append({
                    "check": "auto_detect.cell_rule_disagreement",
                    "sublibrary": str(record.get("sublibrary", "")), "sample": str(record.get("sample", "")),
                    "observed": float(difference), "level": float(level),
                    "message": (f"{record.get('sublibrary')}/{record.get('sample')}: the {rule} rule differs "
                                f"from the knee by {float(difference):+.1%}, above "
                                f"auto_detect.cell_rule_disagreement {level:g} (comparison only)"),
                })
    return found


# ---------------------------------------------------------------------------
# Table file
# ---------------------------------------------------------------------------


def header_lines(sublibrary: str, comparison_set: Sequence[str]) -> List[str]:
    return [f"# {TABLE_FORMAT}", f"# sublibrary={sublibrary}",
            f"# comparison_set={','.join(comparison_set)}"]


def write_table(path, result: EvidenceResult) -> None:
    """Write the table as gzip TSV with fixed header bytes, atomically.

    The first lines start with ``#`` and name the format, the sublibrary and
    the comparison set; read the file with :func:`read_table`.
    """
    summary = result.summary
    with grna_io.deterministic_gzip_text(path) as handle:
        for line in header_lines(summary["sublibrary"], summary["comparison_set"]):
            handle.write(line + "\n")
        result.table.to_csv(handle, sep="\t", index=False, lineterminator="\n", na_rep="",
                            columns=TABLE_COLUMNS, float_format="%.6g")


def read_table(path) -> Tuple[pd.DataFrame, Dict[str, str]]:
    """Read a table written by :func:`write_table`: ``(table, header)``."""
    import gzip
    header: Dict[str, str] = {}
    skip = 0
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            skip += 1
            text = line[1:].strip()
            if "=" in text:
                name, value = text.split("=", 1)
                header[name] = value
            else:
                header["format"] = text
    table = pd.read_csv(path, sep="\t", skiprows=skip, keep_default_na=False, na_values={
        "rank": [""], "threshold": [""], "top_construct_share": [""]},
        dtype={"bc_wells": str, "sublibrary": str, "sample": str, "bc1_well": str,
               "round1_well_state": str, "top_construct": str, "barcode_class": str,
               "copy_sublibraries": str, "neighbour_rounds": str})
    return table, header
