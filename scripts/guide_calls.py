"""Guide detection and construct annotation (Step 4; pure).

Implements `.agents/dev/native_gex_v3/cell_calling/BARCODE_TO_CELL_DESIGN.md`
(B2C) sections 4.3 and 4.4 for the three assignment modes. The input is the
Step 4 ledger after the reference annotation: one row per group with the
four counts of `scripts/guide_umi.py` (`umi_count`, `umi_count_r2`,
`umi_count_raw`, `read_count`). The output is two tables:

* the guide table (`grna_cell_guides`): one row per barcode and detected
  guide unit, the primary record of decision D14;
* the construct table (`grna_cell_constructs`): one row per barcode and
  construct (or unresolved record), annotation only.

Detection count. `guide_assignment.min_reads_per_umi` (1 or 2) selects
`umi_count` (all UMIs) or `umi_count_r2` (UMIs with at least two reads) as the
count used for detection (`detection_count_column`). Groups whose selected
count is zero are left out before detection, so "observed" always means
non-zero on the selected count (B2C 4.1). The other counts in the tables
always describe all reads.

Detection, per mode (B2C 4.3; threshold `T = guide_assignment.min_umi_threshold`):

* `legacy_dual` - a unit is one group with a designed construct (`pair_id`
  from the reference join, position 1 or 2). It is detected when its own
  count reaches `T` (basis `alone`), or when it and a designed partner group
  (same barcode and construct, other position) are both observed and sum to
  at least `T` (basis `pair_sum`). Groups with no construct are never
  detected. This equals the arms of the accepted rows of
  `assign_dual_guide_pairs`.
* `design_aware` - no new arithmetic: a group is detected when
  `guide_design.allocate_cell` (the allocation behind `assign_cells`) puts it
  in a record of any status. Basis `alone` when the group's own count reaches
  `T`, else `pair_sum` (the sum over the groups allocated to its construct).
* `single` - the unit is the guide name; its count is the total over all its
  groups of the barcode; detected when the total reaches `T` (basis `alone`).
  `multiplet_strategy` and `min_dominance_fraction` do not act here.

Construct statuses (B2C 4.4): `complete` (both designed arms detected),
`one_arm` (the old `inferred`), and on the design-aware path `ambiguous`,
`discordant`, `guide_only` (a detected group with several, conflicting or no
candidate constructs; candidates listed). Single-guide mode has no
constructs.

`grna_construct_class` per barcode, first matching row wins: `none`,
`guides_only` (single-guide mode), `cross_pair`, `multiple`, `unresolved`,
`single`.

No file access and no configuration: callers pass values. Imports pandas and
`guide_design` (itself pure).
"""
from __future__ import annotations

import json
from typing import Dict, Iterable, List, Optional, Tuple

import pandas as pd

try:
    import scripts.guide_design as guide_design
except ModuleNotFoundError as _error:
    if _error.name not in ("scripts", "scripts.guide_design"):
        raise
    import guide_design

LEGACY_DUAL = "legacy_dual"
DESIGN_AWARE = "design_aware"
SINGLE = "single"
MODES = (LEGACY_DUAL, DESIGN_AWARE, SINGLE)

MIN_READS_KEY = "guide_assignment.min_reads_per_umi"
COUNT_COLUMNS = ("umi_count", "umi_count_r2", "umi_count_raw", "read_count")

RESOLVED_STATUSES = ("complete", "one_arm")
UNRESOLVED_STATUSES = ("ambiguous", "discordant", "guide_only")
# Design-aware assign_cells statuses -> construct statuses.
STATUS_FROM_ASSIGNMENT = {"complete": "complete", "inferred": "one_arm",
                          "ambiguous": "ambiguous", "discordant": "discordant",
                          "guide_only": "guide_only"}

CLASSES = ("none", "guides_only", "cross_pair", "multiple", "unresolved", "single")

DETECTION_RULES = {
    LEGACY_DUAL: "own count >= T, or own + designed partner (both observed) >= T",
    DESIGN_AWARE: "group allocated to a record of any status by guide_design.allocate_cell",
    SINGLE: "per guide name, total over its groups >= T",
}

GUIDE_COLUMNS = [
    "bc_wells", "sublibrary", "sample_name", "guide_unit", "grna_name", "position",
    "ibar_seq", "target_gene", "umi_count", "umi_count_r2", "umi_count_raw",
    "read_count", "detection_count", "basis", "construct", "construct_candidates",
    "status", "grna_construct_class",
]
ARM_FIELDS = ("grna", "ibar", "umi_count", "umi_count_r2", "umi_count_raw", "detection_count")
CONSTRUCT_COLUMNS = (
    ["bc_wells", "sublibrary", "sample_name", "construct", "status", "construct_candidates",
     "target_combo"]
    + [f"pos{position}_{field}" for position in (1, 2) for field in ARM_FIELDS]
    + ["unpositioned_grna", "unpositioned_detection_count", "detection_count",
       "cross_pair_partner", "grna_construct_class"]
)


def detection_count_column(min_reads_per_umi) -> str:
    """`umi_count` for 1, `umi_count_r2` for 2 (`guide_assignment.min_reads_per_umi`)."""
    if isinstance(min_reads_per_umi, bool) or min_reads_per_umi not in (1, 2):
        raise ValueError(f"config key {MIN_READS_KEY} must be 1 or 2, got {min_reads_per_umi!r}")
    return "umi_count" if min_reads_per_umi == 1 else "umi_count_r2"


def select_for_detection(ledger: pd.DataFrame, min_reads_per_umi) -> pd.DataFrame:
    """The frame each mode's assignment function receives (B2C 4.1).

    Rows whose selected count is zero are left out; `umi_count` holds the
    selected count (`umi_count_all` keeps the all-UMI count). Row order is
    the ledger's.
    """
    column = detection_count_column(min_reads_per_umi)
    if column not in ledger.columns:
        raise ValueError(f"{MIN_READS_KEY} is {min_reads_per_umi}, but the ledger has no "
                         f"{column} column; rebuild it with this version of Step 4")
    selected = ledger.loc[pd.to_numeric(ledger[column]) > 0].copy()
    selected["umi_count_all"] = selected["umi_count"]
    selected["umi_count"] = pd.to_numeric(selected[column]).astype("int64")
    return selected


def _text(value) -> str:
    if value is None:
        return ""
    if isinstance(value, float):
        if value != value:  # NaN
            return ""
        if value.is_integer():
            return str(int(value))
    return str(value)


def _position(value) -> int:
    """Integer position (0 when missing or not a number)."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return 0
    return 0 if number != number else int(number)


def _base_columns(frame: pd.DataFrame) -> pd.DataFrame:
    frame = frame.copy()
    for column in ("sublibrary", "sample_name"):
        if column not in frame.columns:
            frame[column] = ""
    for column in COUNT_COLUMNS:
        if column not in frame.columns:
            raise ValueError(f"the ledger has no {column} column")
    return frame


def _guide_frame(records: List[dict]) -> pd.DataFrame:
    frame = pd.DataFrame(records, columns=GUIDE_COLUMNS)
    for column in ("umi_count", "umi_count_r2", "umi_count_raw", "read_count", "detection_count"):
        frame[column] = frame[column].astype("int64")
    return frame


# ---------------------------------------------------------------------------
# Detection
# ---------------------------------------------------------------------------

def detect_legacy_dual(ledger: pd.DataFrame, threshold: int, min_reads_per_umi=1,
                       ibar_column: str = "ibar_seq_corrected") -> pd.DataFrame:
    """Guide table of the legacy dual path (alone, or pair sum with the partner)."""
    ledger = _base_columns(ledger)
    column = detection_count_column(min_reads_per_umi)
    for required in ("pair_id", "position", "grna_name"):
        if required not in ledger.columns:
            raise ValueError(f"legacy dual detection needs the reference-joined column {required}")
    frame = ledger.copy()
    frame["_det"] = pd.to_numeric(frame[column]).astype("int64")
    frame["_pair"] = frame["pair_id"].map(_text)
    frame["_pos"] = frame["position"].map(_position)
    frame = frame[(frame["_det"] > 0) & (frame["_pair"] != "") & frame["_pos"].isin([1, 2])]
    if frame.empty:
        return _guide_frame([])
    best = frame.groupby(["bc_wells", "_pair", "_pos"])["_det"].max()
    partner_index = pd.MultiIndex.from_arrays(
        [frame["bc_wells"], frame["_pair"], 3 - frame["_pos"]])
    partner = best.reindex(partner_index).fillna(0).astype("int64").to_numpy()
    own = frame["_det"].to_numpy()
    alone = own >= threshold
    paired = (partner > 0) & (own + partner >= threshold)
    detected = frame[alone | paired].copy()
    detected["_basis"] = ["alone" if flag else "pair_sum" for flag in alone[alone | paired]]
    records = []
    for row in detected.to_dict("records"):
        ibar = _text(row.get(ibar_column, ""))
        records.append({
            "bc_wells": row["bc_wells"], "sublibrary": _text(row["sublibrary"]),
            "sample_name": _text(row["sample_name"]),
            "guide_unit": f"{_text(row['grna_name'])}:{ibar}",
            "grna_name": _text(row["grna_name"]), "position": row["_pos"],
            "ibar_seq": ibar, "target_gene": _text(row.get("target_gene", "")),
            "umi_count": int(row["umi_count"]), "umi_count_r2": int(row["umi_count_r2"]),
            "umi_count_raw": int(row["umi_count_raw"]), "read_count": int(row["read_count"]),
            "detection_count": int(row["_det"]), "basis": row["_basis"],
            "construct": row["_pair"],
            "construct_candidates": json.dumps([row["_pair"]], separators=(",", ":")),
            "status": "", "grna_construct_class": "",
        })
    guides = _guide_frame(records)
    # Status: complete when both arms of the construct are detected.
    arms = guides.groupby(["bc_wells", "construct"])["position"].transform("nunique")
    guides["status"] = ["complete" if n == 2 else "one_arm" for n in arms]
    return guides


def detect_design_aware(ledger: pd.DataFrame, threshold: int, min_reads_per_umi=1,
                        infer_missing_partner: bool = True) -> pd.DataFrame:
    """Guide table of the design-aware path: the groups `allocate_cell` puts in a record."""
    guides, _ = _design_aware(ledger, threshold, min_reads_per_umi, infer_missing_partner)
    return guides


def _design_aware(ledger, threshold, min_reads_per_umi, infer_missing_partner):
    ledger = _base_columns(ledger)
    selected = select_for_detection(ledger, min_reads_per_umi)
    # Every record needs a sum of at least T over some of the barcode's
    # groups, so a barcode whose total is below T holds none; skipping it
    # changes nothing and saves the per-barcode allocation.
    totals = selected.groupby("bc_wells")["umi_count"].transform("sum")
    selected = selected[totals >= threshold]
    guide_records, allocations = [], []
    by_cell: Dict[str, List[dict]] = {}
    for row in selected.to_dict("records"):  # once; ledger order kept within a barcode
        by_cell.setdefault(row["bc_wells"], []).append(row)
    for cell in sorted(by_cell):
        rows = by_cell[cell]
        for pair_id, detection, indices in guide_design.allocate_cell(
                rows, threshold, infer_missing_partner):
            status = STATUS_FROM_ASSIGNMENT[detection]
            members = [rows[index] for index in indices]
            allocations.append((cell, pair_id, status, members))
            for row in members:
                own = int(row["umi_count"])
                guide_records.append({
                    "bc_wells": cell, "sublibrary": _text(row["sublibrary"]),
                    "sample_name": _text(row["sample_name"]),
                    "guide_unit": _text(row.get("guide_unit_id", "")),
                    "grna_name": _text(row["grna_name"]), "position": _position(row["position"]),
                    "ibar_seq": _text(row.get("ibar_seq_corrected", "")),
                    "target_gene": _text(row.get("target_gene", "")),
                    "umi_count": int(row["umi_count_all"]), "umi_count_r2": int(row["umi_count_r2"]),
                    "umi_count_raw": int(row["umi_count_raw"]), "read_count": int(row["read_count"]),
                    "detection_count": own,
                    "basis": "alone" if own >= threshold else "pair_sum",
                    "construct": pair_id,
                    "construct_candidates": _candidates(row, pair_id),
                    "status": status, "grna_construct_class": "",
                })
    return _guide_frame(guide_records), allocations


def _candidates(row, pair_id) -> str:
    if pair_id:
        return json.dumps([pair_id], separators=(",", ":"))
    raw = row.get("pair_candidates", "[]")
    values = json.loads(raw) if isinstance(raw, str) and raw else []
    return json.dumps(sorted(values), separators=(",", ":"))


def detect_single(ledger: pd.DataFrame, threshold: int, min_reads_per_umi=1) -> pd.DataFrame:
    """Guide table of single-guide mode: per guide name, the total over its groups."""
    ledger = _base_columns(ledger)
    column = detection_count_column(min_reads_per_umi)
    if ledger.empty:
        return _guide_frame([])
    frame = ledger.copy()
    frame["_det"] = pd.to_numeric(frame[column]).astype("int64")
    for name in COUNT_COLUMNS:
        frame[name] = pd.to_numeric(frame[name]).astype("int64")
    keys = ["bc_wells", "grna_name"]
    totals = frame.groupby(keys, sort=True).agg(
        umi_count=("umi_count", "sum"), umi_count_r2=("umi_count_r2", "sum"),
        umi_count_raw=("umi_count_raw", "sum"), read_count=("read_count", "sum"),
        detection_count=("_det", "sum"),
        sublibrary=("sublibrary", lambda values: ",".join(sorted({_text(v) for v in values}))),
        sample_name=("sample_name", lambda values: ",".join(sorted({_text(v) for v in values}))),
        target_gene=("target_gene", lambda values: ",".join(sorted({_text(v) for v in values}))),
    ).reset_index()
    if "position" in frame.columns:
        positions = frame.groupby(keys, sort=True)["position"].agg(
            lambda values: ",".join(sorted({_text(v) for v in values} - {""})))
        totals["position"] = positions.to_numpy()
    else:
        totals["position"] = ""
    detected = totals[totals["detection_count"] >= threshold]
    records = []
    for row in detected.to_dict("records"):
        records.append({
            "bc_wells": row["bc_wells"], "sublibrary": row["sublibrary"],
            "sample_name": row["sample_name"], "guide_unit": _text(row["grna_name"]),
            "grna_name": _text(row["grna_name"]), "position": row["position"],
            "ibar_seq": "", "target_gene": row["target_gene"],
            "umi_count": row["umi_count"], "umi_count_r2": row["umi_count_r2"],
            "umi_count_raw": row["umi_count_raw"], "read_count": row["read_count"],
            "detection_count": row["detection_count"], "basis": "alone",
            "construct": "", "construct_candidates": "[]", "status": "",
            "grna_construct_class": "",
        })
    return _guide_frame(records)


# ---------------------------------------------------------------------------
# Constructs and classes
# ---------------------------------------------------------------------------

def _join(values: Iterable) -> str:
    return ",".join(sorted({_text(value) for value in values} - {""}))


def _construct_record(cell, construct, status, members, target_combo="") -> dict:
    """One construct row from its member groups (dicts with the guide-table fields)."""
    record = {"bc_wells": cell,
              "sublibrary": _join(member["sublibrary"] for member in members),
              "sample_name": _join(member["sample_name"] for member in members),
              "construct": construct, "status": status,
              "construct_candidates": json.dumps(
                  sorted({candidate for member in members
                          for candidate in json.loads(member["construct_candidates"])}),
                  separators=(",", ":")),
              "target_combo": target_combo}
    for position in (1, 2):
        arm = [member for member in members if member["position"] == position]
        record[f"pos{position}_grna"] = _join(member["grna_name"] for member in arm)
        record[f"pos{position}_ibar"] = _join(member["ibar_seq"] for member in arm)
        for field in ("umi_count", "umi_count_r2", "umi_count_raw", "detection_count"):
            record[f"pos{position}_{field}"] = int(sum(member[field] for member in arm))
    unpositioned = [member for member in members if member["position"] not in (1, 2)]
    record["unpositioned_grna"] = _join(member["grna_name"] for member in unpositioned)
    record["unpositioned_detection_count"] = int(sum(m["detection_count"] for m in unpositioned))
    record["detection_count"] = int(sum(member["detection_count"] for member in members))
    record["cross_pair_partner"] = ""
    record["grna_construct_class"] = ""
    return record


def _target_combos(ledger: pd.DataFrame) -> Dict[str, str]:
    if "pair_id" not in ledger.columns or "target_combo" not in ledger.columns:
        return {}
    combos: Dict[str, str] = {}
    for pair_id, combo in zip(ledger["pair_id"].map(_text), ledger["target_combo"].map(_text)):
        if pair_id and combo and pair_id not in combos:
            combos[pair_id] = combo
    return combos


def barcode_classes(guides: pd.DataFrame, constructs: pd.DataFrame, mode: str) -> Dict[str, str]:
    """`grna_construct_class` of every barcode with a detected guide (B2C 4.4).

    First matching row wins: `guides_only` (single-guide mode), `cross_pair`,
    `multiple`, `unresolved`, `single`; `none` otherwise.
    """
    cells = sorted(set(guides["bc_wells"]))
    if mode == SINGLE:
        return {cell: "guides_only" for cell in cells}
    resolved = constructs[constructs["status"].isin(RESOLVED_STATUSES)]
    n_resolved = resolved.groupby("bc_wells")["construct"].nunique().to_dict()
    unresolved = set(constructs.loc[constructs["status"].isin(UNRESOLVED_STATUSES), "bc_wells"])
    pairs = {cell for cell, count in n_resolved.items() if count == 2 and cell not in unresolved}
    candidates: Dict[str, List[dict]] = {}
    for row in resolved[resolved["bc_wells"].isin(pairs)].to_dict("records"):
        candidates.setdefault(row["bc_wells"], []).append(row)
    cross = {cell for cell, rows in candidates.items() if _is_cross_pair(rows)}
    classes: Dict[str, str] = {}
    for cell in cells:
        count = n_resolved.get(cell, 0)
        if cell in cross:
            classes[cell] = "cross_pair"
        elif count >= 2:
            classes[cell] = "multiple"
        elif cell in unresolved:
            classes[cell] = "unresolved"
        elif count == 1:
            classes[cell] = "single"
        else:
            # A detected guide with no construct row (not produced by either
            # dual path): evidence that maps to no single construct.
            classes[cell] = "unresolved"
    return classes


def _arm_positions(row) -> set:
    return {position for position in (1, 2) if row[f"pos{position}_detection_count"] > 0
            or row[f"pos{position}_grna"]}


def _is_cross_pair(rows: List[dict]) -> bool:
    """Two `one_arm` constructs, one detected only at position 1, the other only at 2."""
    if len(rows) != 2 or any(row["status"] != "one_arm" for row in rows):
        return False
    first, second = (_arm_positions(row) for row in rows)
    return {frozenset(first), frozenset(second)} == {frozenset({1}), frozenset({2})}


def annotate(guides: pd.DataFrame, mode: str, ledger: Optional[pd.DataFrame] = None,
             allocations=None) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Construct table and `grna_construct_class` for a guide table.

    Never changes which guides are detected. Returns `(guides, constructs)`,
    the guide table with `grna_construct_class` filled in.
    """
    if mode not in MODES:
        raise ValueError(f"unknown guide assignment mode {mode!r}; expected one of {MODES}")
    guides = guides.copy()
    combos = _target_combos(ledger) if ledger is not None else {}
    records: List[dict] = []
    if mode == LEGACY_DUAL:
        grouped: Dict[Tuple[str, str], List[dict]] = {}
        for row in guides.to_dict("records"):
            grouped.setdefault((row["bc_wells"], row["construct"]), []).append(row)
        for (cell, construct), members in sorted(grouped.items(), key=lambda item: item[0]):
            records.append(_construct_record(cell, construct, members[0]["status"], members,
                                             combos.get(construct, "")))
    elif mode == DESIGN_AWARE:
        if allocations is None:
            raise ValueError("design-aware annotation needs the allocations of detection")
        for cell, pair_id, status, members in allocations:
            member_rows = []
            for member in members:
                member_rows.append({
                    "sublibrary": _text(member["sublibrary"]),
                    "sample_name": _text(member["sample_name"]),
                    "grna_name": _text(member["grna_name"]),
                    "ibar_seq": _text(member.get("ibar_seq_corrected", "")),
                    "position": _position(member["position"]),
                    "umi_count": int(member["umi_count_all"]),
                    "umi_count_r2": int(member["umi_count_r2"]),
                    "umi_count_raw": int(member["umi_count_raw"]),
                    "detection_count": int(member["umi_count"]),
                    "construct_candidates": _candidates(member, pair_id),
                })
            records.append(_construct_record(cell, pair_id, status, member_rows,
                                             combos.get(pair_id, "")))
    constructs = pd.DataFrame(records, columns=CONSTRUCT_COLUMNS)
    for column in CONSTRUCT_COLUMNS:
        if column.endswith(("umi_count", "umi_count_r2", "umi_count_raw", "detection_count")):
            constructs[column] = constructs[column].astype("int64")
    classes = barcode_classes(guides, constructs, mode)
    guides["grna_construct_class"] = guides["bc_wells"].map(classes).fillna("none")
    if not constructs.empty:
        constructs["grna_construct_class"] = constructs["bc_wells"].map(classes).fillna("none")
        partners = {}
        for cell, group in constructs[constructs["grna_construct_class"] == "cross_pair"].groupby("bc_wells"):
            ids = list(group["construct"])
            partners[(cell, ids[0])], partners[(cell, ids[1])] = ids[1], ids[0]
        constructs["cross_pair_partner"] = [partners.get((cell, construct), "")
                                            for cell, construct in zip(constructs["bc_wells"],
                                                                       constructs["construct"])]
    return guides, constructs


def guide_tables(ledger: pd.DataFrame, mode: str, threshold: int, min_reads_per_umi=1,
                 infer_missing_partner: bool = True,
                 ibar_column: str = "ibar_seq_corrected") -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Detection then annotation for one mode: `(guides, constructs)`.

    `ledger` is the reference-annotated Step 4 ledger with every group.
    Rows of both tables are sorted by barcode (then construct and unit).
    """
    if mode == LEGACY_DUAL:
        guides = detect_legacy_dual(ledger, threshold, min_reads_per_umi, ibar_column)
        guides, constructs = annotate(guides, mode, ledger)
    elif mode == DESIGN_AWARE:
        guides, allocations = _design_aware(ledger, threshold, min_reads_per_umi,
                                            infer_missing_partner)
        guides, constructs = annotate(guides, mode, ledger, allocations)
    elif mode == SINGLE:
        guides = detect_single(ledger, threshold, min_reads_per_umi)
        guides, constructs = annotate(guides, mode, ledger)
    else:
        raise ValueError(f"unknown guide assignment mode {mode!r}; expected one of {MODES}")
    guides = guides.sort_values(["bc_wells", "construct", "guide_unit", "status"],
                                kind="mergesort").reset_index(drop=True)
    constructs = constructs.sort_values(["bc_wells", "construct", "status"],
                                        kind="mergesort").reset_index(drop=True)
    return guides, constructs


# ---------------------------------------------------------------------------
# iBAR UMI counts of single-guide iBAR runs (information only)
# ---------------------------------------------------------------------------
# Single-guide mode with grna_structure.ibar_length > 0, outside
# grna_matching.compat: v2_1. The guide is the spacer's; for each detected
# guide in a cell the guide table also counts its UMIs by the iBAR their reads
# carry after Step 3's correction (`ibar_seq_corrected`):
#   own       - an iBAR the reference gives this guide (also when the reference
#               gives the same iBAR to other guides as well);
#   other     - an iBAR the reference gives only to other guides;
#   unmatched - no reference iBAR, or none extracted.
# A UMI (a cluster of the collapse) whose reads fall in several classes takes
# the class of most reads, ties in the order own, other, unmatched. The three
# counts are over the same UMIs as the guide's `umi_count` and sum to it. No
# call, threshold, class or label reads them.

IBAR_CLASSES = ("own", "other", "unmatched")
IBAR_COUNT_COLUMNS = tuple(f"umi_count_ibar_{name}" for name in IBAR_CLASSES)
OWN, OTHER, UNMATCHED = range(3)


class IbarReference:
    """The designed (guide, iBAR) pairs and the pool of designed iBARs."""

    def __init__(self, pairs: Iterable[Tuple[str, str]]):
        own = set()
        for name, ibar in pairs:
            name, ibar = _text(name), _text(ibar)
            if ibar:
                own.add((name, ibar))
        self.own = frozenset(own)
        self.pool = frozenset(ibar for _, ibar in own)

    def read_class(self, grna_name, ibar) -> int:
        """OWN, OTHER or UNMATCHED for one read (`ibar` after Step 3's correction)."""
        ibar = _text(ibar)
        if not ibar or ibar not in self.pool:
            return UNMATCHED
        return OWN if (_text(grna_name), ibar) in self.own else OTHER

    def read_classes(self, grna_names, ibars) -> List[int]:
        return [self.read_class(name, ibar) for name, ibar in zip(grna_names, ibars)]


def ibar_umi_classes(cluster_map: Dict[str, str], class_reads: Dict[str, List[int]]) -> List[int]:
    """`[own, other, unmatched]` UMI counts of one group.

    `cluster_map` is the collapse's `{umi: parent}` (`guide_umi.collapse_group`);
    `class_reads` maps each exact UMI to its reads per class. A cluster takes
    the class of most reads over its members, ties own, other, unmatched.
    """
    per_cluster: Dict[str, List[int]] = {}
    for umi, parent in cluster_map.items():
        reads = class_reads.get(umi, (0, 0, 0))
        totals = per_cluster.setdefault(parent, [0, 0, 0])
        for index in range(3):
            totals[index] += reads[index]
    counts = [0, 0, 0]
    for totals in per_cluster.values():
        counts[max(range(3), key=lambda index: (totals[index], -index))] += 1
    return counts


def add_ibar_counts(guides: pd.DataFrame, counts: pd.DataFrame) -> pd.DataFrame:
    """The guide table with the three iBAR count columns appended.

    `counts` holds `bc_wells`, `grna_name` and `IBAR_COUNT_COLUMNS` per ledger
    group; they are summed per (barcode, guide name), the single-guide unit.
    The sum of the three must equal the guide's `umi_count` (internal check).
    """
    guides = guides.copy()
    columns = list(IBAR_COUNT_COLUMNS)
    if len(counts):
        sums = counts.groupby(["bc_wells", "grna_name"])[columns].sum()
        keys = pd.MultiIndex.from_arrays([guides["bc_wells"], guides["grna_name"]])
        aligned = sums.reindex(keys).fillna(0)
    else:
        aligned = pd.DataFrame(0, index=range(len(guides)), columns=columns)
    for column in columns:
        guides[column] = aligned[column].to_numpy().astype("int64")
    if len(guides):
        total = guides[columns].sum(axis=1).to_numpy()
        bad = total != guides["umi_count"].to_numpy().astype("int64")
        if bad.any():
            row = guides.loc[bad].iloc[0]
            raise RuntimeError(
                "Step 4 internal check: the iBAR UMI counts of guide "
                f"{row['grna_name']} in barcode {row['bc_wells']} sum to {int(total[bad][0])}, "
                f"not to its umi_count {int(row['umi_count'])}")
    return guides


def ibar_count_totals(table: pd.DataFrame, library_column: str = "sublibrary") -> Dict[str, dict]:
    """Totals and shares of the three iBAR counts, per library and over all.

    Returns `{"libraries": {name: entry}, "all": entry}` with entry keys
    `umis` (the sum of the three), `own`, `other`, `unmatched` and
    `own_share`, `other_share`, `unmatched_share` (None when `umis` is 0).
    """
    columns = list(IBAR_COUNT_COLUMNS)

    def entry(frame):
        values = {name: int(frame[column].sum()) if len(frame) else 0
                  for name, column in zip(IBAR_CLASSES, columns)}
        total = sum(values.values())
        result = {"umis": total, **values}
        for name in IBAR_CLASSES:
            result[f"{name}_share"] = round(values[name] / total, 6) if total else None
        return result

    libraries = {}
    if len(table):
        for name, frame in table.groupby(table[library_column].map(_text), sort=True):
            libraries[str(name)] = entry(frame)
    return {"libraries": libraries, "all": entry(table)}


# Classes that have a meaning only for dual-guide constructs (DESIGN 18.5 item 7):
# in single-guide mode their counts are null, not 0.
DUAL_ONLY_CLASSES = ("cross_pair", "multiple", "unresolved", "single")


def class_counts(guides: pd.DataFrame, mode: str | None = None) -> Dict[str, int | None]:
    """Barcodes per `grna_construct_class` (barcodes with a detected guide only).

    With ``mode`` SINGLE the dual-guide-only classes (`DUAL_ONLY_CLASSES`) are
    None: no barcode can be in them, and 0 would read as a measured count.
    """
    per_barcode = guides.drop_duplicates("bc_wells")["grna_construct_class"]
    counts = per_barcode.value_counts()
    return {name: (None if mode == SINGLE and name in DUAL_ONLY_CLASSES
                   else int(counts.get(name, 0)))
            for name in CLASSES if name != "none"}


# ---------------------------------------------------------------------------
# Agreement with the legacy assignment table (B2C 4.5)
# ---------------------------------------------------------------------------

_COMBO_TO_CLASSES = {"singlet": {"single"}, "multiplet": {"multiple", "cross_pair"},
                     "unresolved": {"unresolved"}}


def assignment_disagreements(mode: str, assignment: pd.DataFrame, guides: pd.DataFrame,
                             constructs: pd.DataFrame, multiplet_strategy: str = "all",
                             min_dominance_fraction: float = 0.0) -> List[str]:
    """Problems found comparing a mode's assignment table with the new tables.

    Dual modes: the (barcode, construct, status) rows agree, `inferred` read
    as `one_arm`; `combo_type` agrees with the class (legacy dual: a
    `multiplet` whose rows share one construct is class `single`). Legacy dual also: the
    guide names of the accepted arms are the detected guides. Single-guide:
    with `multiplet_strategy: all` and no dominance filter the (barcode,
    guide) pairs agree; otherwise the table is a subset of the guide table.
    """
    problems: List[str] = []
    if mode == SINGLE:
        table = set(zip(assignment.get("bc_wells", []), assignment.get("grna_name", [])))
        detected = set(zip(guides["bc_wells"], guides["grna_name"]))
        if multiplet_strategy == "all" and not min_dominance_fraction:
            if table != detected:
                problems.append(f"single-guide calls differ from the guide table: "
                                f"{len(table - detected)} only in the assignment table, "
                                f"{len(detected - table)} only in the guide table")
        elif not table <= detected:
            problems.append(f"{len(table - detected)} single-guide calls are not in the guide table")
        return problems
    rows = sorted(zip(assignment.get("bc_wells", []),
                      assignment.get("pair_id", pd.Series(dtype=str)).map(_text),
                      assignment.get("detection_status", pd.Series(dtype=str))
                      .map(lambda value: STATUS_FROM_ASSIGNMENT.get(value, value))))
    expected = sorted(zip(constructs["bc_wells"], constructs["construct"], constructs["status"]))
    if mode == LEGACY_DUAL:
        rows = sorted(set(rows))
        expected = sorted(set(expected))
    if rows != expected:
        problems.append(f"construct rows differ: {len(set(rows) - set(expected))} only in the "
                        f"assignment table, {len(set(expected) - set(rows))} only in the "
                        "construct table")
    classes = dict(zip(constructs["bc_wells"], constructs["grna_construct_class"]))
    if "combo_type" in assignment.columns:
        # The legacy combo_type counts assignment rows (n_combos); the class
        # counts constructs. Two groups of one (construct, position), e.g. two
        # raw iBARs of a guide whose reference iBAR is empty, give a
        # `multiplet` of one construct, which is class `single`.
        constructs_per_cell = {}
        if mode == LEGACY_DUAL and "pair_id" in assignment.columns:
            for cell, construct in zip(assignment["bc_wells"], assignment["pair_id"].map(_text)):
                constructs_per_cell.setdefault(cell, set()).add(construct)
        for cell, combo in zip(assignment["bc_wells"], assignment["combo_type"]):
            allowed = _COMBO_TO_CLASSES.get(combo, {combo})
            if combo == "multiplet" and len(constructs_per_cell.get(cell, ())) == 1:
                allowed = {"single"}
            if classes.get(cell) not in allowed:
                problems.append(f"barcode {cell}: combo_type {combo} but class {classes.get(cell)}")
                break
    if mode == LEGACY_DUAL:
        arms = set()
        for position in (1, 2):
            if f"pos{position}_grna" in assignment.columns:
                arms |= {(cell, name) for cell, name in
                         zip(assignment["bc_wells"], assignment[f"pos{position}_grna"].map(_text))
                         if name}
        detected = set(zip(guides["bc_wells"], guides["grna_name"]))
        if arms != detected:
            problems.append(f"accepted arms differ from detected guides: {len(arms - detected)} "
                            f"only in the assignment table, {len(detected - arms)} only in the "
                            "guide table")
    return problems
