#!/usr/bin/env python3
"""Guide-layout checks A10-A15: does the configured guide layout lose reads?

Run at Step 2 on the guide reads that barcode detection already samples
(``barcode_detect.read_detection_sample``, pair 0: head and window pooled),
before any read is decoded. The decision is taken by Step 3's own extraction
and reference matching (``scripts/03_match_grna_ibar.py``: ``build_matching_config``,
``_init_worker`` and ``_process_rows_baseline``, imported as they are): the
sample is matched with the configured layout and with the alternatives that a
diagnosis of the reads proposes. Two measures are counted for every layout:

* ``U`` (usable): reads that Step 3 assigns to a reference spacer and, where an
  iBAR is configured, whose iBAR is a reference iBAR (any guide's);
* ``E`` (exact): usable reads whose spacer and (where configured) iBAR match the
  reference at distance 0.

``loss = max(0, min(1 - U_cfg/U_win, 1 - E_cfg/E_win))`` for the best measured
layout ``win``. A run stops (``error``) when the loss is at least
``auto_detect.guide_layout_stop_loss`` (default 0.5: the measured layout at least
doubles both measures) and at least 100 reads are recovered on each measure; a
loss of at least 1 % is a warning. A layout that gains only fuzzy matches, or
gains usable reads while losing exact ones, is never a finding. Five facts that
no config change fixes stop on their own: the config contradicts the reference
(A10), the reads are too short (A12), a second scaffold that no measured layout
uses (A13), a foreign reference (A14), nothing usable (A11). Which iBAR belongs
to which guide is a warning only (A15).

Check rows (ids kept from the earlier A10-A15 forms):

  A10  config against reference, no reads (also at config validation)
  A11  measured loss; nothing usable; low usable share with no explanation
  A12  reads long enough for the configured layout
  A13  a second scaffold that no measured layout uses
  A14  reference foreign (stop) or incomplete (warning)
  A15  reads with a reference spacer but no reference iBAR; spacer-iBAR pairing

``auto_detect.on_mismatch: warn`` turns every stop into a warning and records
it; ``auto_detect.allow_small_input`` lifts ``insufficient``. Guide reads taken
from the GEX library (Step 1c) and the design-aware route are not checked (a
``not_checked`` or ``skipped`` row). See docs/AUTO_DETECTION.md.

Convention (Step 0's reference builder and Step 3's variant rule): reference
position 1 is variant 1, read with ``fixed_seq_2`` / ``fixed_seq_4``; position 2
is variant 2, read with ``fixed_seq_3`` / ``fixed_seq_5``.

Public functions:

  check(reads, cfg, reference=None, *, library, source, ...) -> record (dict)
  a10(cfg, reference_df) -> A10 result (no reads)
  validate(cfg, reference_df) -> config-validation warnings (no reads)
  validate_config(cfg) -> A10 + warnings for a config (reads the reference)
  stats_record(record) -> the compact record written to the Step 2 statistics
  uns_rows(...) -> rows of uns['guide_layout_detection'] (Step 5)
"""

from __future__ import annotations

import collections
import contextlib
import copy
import functools
import hashlib
import importlib.util
import io
import json
import os
import random
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

try:
    import scripts.pipeline_config as pipeline_config
except ModuleNotFoundError as _error:
    if _error.name not in ("scripts", "scripts.pipeline_config"):
        raise
    import pipeline_config

Counter = collections.Counter

RECORD_VERSION = 6
STOP_LOSS_KEY = "guide_layout_stop_loss"
SOURCE_DEDICATED = "dedicated"
SOURCE_STEP1C = "gex_step1c"
SEED = 20261226

# Constants of the check (one config key only: auto_detect.guide_layout_stop_loss).
CONSTANTS: dict[str, Any] = {
    # decision
    "warn_loss": 0.01,             # warning level (the empty level)
    "min_recovered": 100,          # a stop needs this many reads recovered on each measure
    "min_tso_reads": 100,          # fewer pooled reads with the TSO -> insufficient
    "foreign_share": 0.01,         # extracted spacers within distance 1 of a reference spacer below this -> A14 error
    "completeness_top": 200,       # the 200 commonest extracted spacers ...
    "completeness_warn": 0.5,      # ... of which below one half (read-weighted) are reference spacers -> warning
    "second_scaffold_share": 0.10,  # of the reads that carry the TSO -> A13 error
    "read_length_share": 0.01,     # reads long enough for the configured layout below this -> A12 error
    "a10_error_share": 0.10,       # share of reference guides with an unconfigured length -> A10 error
    "low_usable_share": 0.10,      # U / reads with the TSO below this -> warning (no explanation)
    "nothing_usable_share": 0.01,  # U of every measured layout / reads with the TSO below this -> A11 error
    "pairing_ratio": 2.0,          # own-guide iBAR share below twice chance -> warning
    "ibar_match_warn": 0.5,        # usable / reads with a reference spacer below this -> warning
    # candidate search (proposes; never decides)
    "search_reads": 20000,
    "search_gain": 0.005,
    "max_evaluations": 40,
    "constant_share": 0.75,
    "kmer": 12,
    "max_shift": 4,
    "element_share": 0.10,
    "length_share": 0.01,
    "min_column_reads": 100,
    "tracr_min_run": 6,
    "max_elements": 4,
    # work bound
    "chunk_reads": 2000,
    "work_full": 30_000_000,
    "work_search": 3_000_000,
}
STOP_LOSS_DEFAULT = 0.5
STOP_LOSS_RANGE = (0.01, 1.0)

# Step 3's defaults for the tolerance keys: its code default for
# tso_max_edit_dist; for the keys Step 3 reads without a default, the value of
# the shipped config templates. Config validation warns when a key is 0 or
# below (tolerance keys are never candidates of the search).
TOLERANCE_DEFAULTS = {("grna_structure", "tso_max_edit_dist"): 3,
                      ("grna_structure", "fixed_seq_max_mismatches"): 2,
                      ("grna_matching", "max_lev_dist"): 3,
                      ("grna_matching", "max_lev_dist_ibar"): 2}
# Keys Step 3 reads without a default (missing -> A10 config_key error).
REQUIRED_KEYS = (("grna_structure", "fixed_seq_1"), ("grna_structure", "fixed_seq_2"),
                 ("grna_structure", "fixed_seq_max_mismatches"),
                 ("grna_matching", "max_lev_dist"), ("grna_matching", "max_lev_dist_ibar"))
REFERENCE_COLUMNS = ("grna_name", "grna_seq", "ibar_seq", "target_gene", "position")

# Remedy changes that set the length a read needs (A12 "repaired by the winner").
LENGTH_KEYS = frozenset({"grna_lengths", "fixed_seq_2", "ibar_length", "single_guide_mode"})

_RC = str.maketrans("ACGTN", "TGCAN")


def revcomp(sequence: str) -> str:
    return str(sequence).translate(_RC)[::-1]


def _pct(value: float) -> str:
    return f"{100.0 * value:.1f} %"


# --------------------------------------------------------------------------
# Step 3, as it is
# --------------------------------------------------------------------------

_STEP3: dict[str, Any] = {}
STEP3_PATH = Path(__file__).resolve().parent / "03_match_grna_ibar.py"


def step3() -> tuple[Any, str]:
    """``scripts/03_match_grna_ibar.py`` (module object, SHA-256 of the file), imported once."""
    if "module" not in _STEP3:
        spec = importlib.util.spec_from_file_location("csm_step3_for_guide_layout", STEP3_PATH)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        _STEP3["module"] = module
        _STEP3["sha256"] = hashlib.sha256(STEP3_PATH.read_bytes()).hexdigest()
    return _STEP3["module"], _STEP3["sha256"]


def load_reference(path: str | os.PathLike) -> Any:
    """``paths.grna_reference`` read by Step 3's ``load_reference`` (its progress line suppressed)."""
    S3, _ = step3()
    with contextlib.redirect_stdout(io.StringIO()):
        return S3.load_reference(str(path))


def _compat(cfg: Mapping) -> Any:
    return pipeline_config.guide_options(cfg)["grna_matching_compat"]


def _gs(cfg: Mapping) -> Mapping:
    return cfg.get("grna_structure") or {}


def _lengths(gs: Mapping) -> list[int]:
    return [int(x) for x in gs.get("grna_lengths", [20, 21])]


def _ibar_length(gs: Mapping) -> int:
    return int(gs.get("ibar_length", 7) or 0)


def _short_read(gs: Mapping) -> bool:
    return bool(gs.get("single_guide_mode", False)) and _ibar_length(gs) == 0


@functools.lru_cache(maxsize=8)
def _order(n: int) -> tuple[int, ...]:
    order = list(range(n))
    random.Random(SEED).shuffle(order)
    return tuple(order)


_TRUNCATED: dict = {}


def _truncated_lengths(S3: Any, reads: Sequence[str], cfg: Mapping) -> list[int]:
    """Short-read mode: Step 3's ``sample_truncated_lengths`` on the first 100,000 reads
    (cached per read list and settings during one check)."""
    gs = _gs(cfg)
    key = (id(reads), len(reads), str(gs["fixed_seq_1"]), str(gs["fixed_seq_2"]),
           tuple(gs.get("grna_lengths", [20, 21])), gs["fixed_seq_max_mismatches"], gs.get("tso_max_edit_dist", 3))
    if key not in _TRUNCATED:
        _TRUNCATED[key] = _sample_truncated_lengths(S3, reads, gs)
    return list(_TRUNCATED[key])


def _sample_truncated_lengths(S3: Any, reads: Sequence[str], gs: Mapping) -> list[int]:
    with tempfile.TemporaryDirectory(prefix="guide_layout_") as directory:
        path = os.path.join(directory, "sample.tsv")
        with open(path, "w") as handle:
            handle.write("r1_seq\n")
            for read in reads[:100_000]:
                handle.write(read + "\n")
        lengths, _, _ = S3.sample_truncated_lengths(
            path, gs["fixed_seq_1"], gs["fixed_seq_2"], gs.get("grna_lengths", [20, 21]),
            gs["fixed_seq_max_mismatches"], gs.get("tso_max_edit_dist", 3), n_sample=100_000)
    return lengths


def measure(reads: Sequence[str], cfg: Mapping, ref_df: Any, *, budget: int | None = None,
            chunk: int = CONSTANTS["chunk_reads"], per_read: bool = False, keep: bool = True) -> dict:
    """Step 3's own extraction and matching (legacy matcher, baseline stage) on in-memory reads.

    The reads are processed in the order of a fixed shuffle (seed 20261226) in
    chunks of ``chunk``; the measure stops after the chunk in which Step 3's
    distance-2+ comparisons exceed ``budget`` (``work_capped``).

    U = result rows with, where an iBAR is configured (``ibar_length > 0``, not
    short-read mode), a non-empty ``ibar_seq_corrected`` (column 15).
    E = U rows with ``grna_dist`` (column 8) 0 and, where an iBAR is configured,
    ``ibar_dist`` (column 9) 0.
    ``per_read``: also return, per read index, (guide, usable, exact, discard
    reason, extracted spacer) for the nested-partner rule.
    """
    S3, _ = step3()
    started = time.time()
    worker = S3.build_matching_config(cfg, ref_df, None, compat=_compat(cfg))
    # The check needs the extracted spacer and iBAR of the reads that do not
    # match. It changes what is returned, not what matches.
    worker["save_failed_reads"] = True
    if worker["short_read_mode"]:
        worker["truncated_lengths"] = _truncated_lengths(S3, reads, cfg)
    S3._worker_state.clear()
    S3._init_worker(worker)
    order = _order(len(reads))
    results, discarded, stats = [], [], Counter()
    S3.MATCH_WORK["comparisons"] = 0
    done = 0
    capped = False
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            for start in range(0, len(order), chunk):
                rows = [(str(i), "", "", "", reads[i]) for i in order[start:start + chunk]]
                r1, d1, s1 = S3._process_rows_baseline(rows)
                results.extend(r1)
                discarded.extend(d1)
                stats.update(s1)
                done += len(rows)
                if budget is not None and S3.MATCH_WORK["comparisons"] > budget and done < len(order):
                    capped = True
                    break
    finally:
        work = S3.MATCH_WORK["comparisons"]
        S3._worker_state.clear()
    need_ibar = int(worker["ibar_length"] or 0) > 0 and not worker["short_read_mode"]
    ref_ibars = set(str(x) for x in ref_df["ibar_seq"].tolist())
    usable = exact = spacer_exact = ibar_ref = own = with_ibar = matched_d1 = 0
    spacers: Counter = Counter()
    assigned: Counter = Counter()
    reads_out: dict | None = {} if per_read else None
    for r in results:
        ok = (not need_ibar) or (r[15] not in ("", None))
        ex = ok and r[8] == 0 and ((not need_ibar) or r[9] == 0)
        usable += ok
        exact += ex
        spacer_exact += (r[8] == 0)
        matched_d1 += (r[8] in (0, 1))
        ibar_ref += need_ibar and (r[6] in ref_ibars)
        spacers[r[5]] += 1
        if ok:
            assigned[r[4]] += 1
            if need_ibar:
                with_ibar += 1
                own += not r[16]
        if per_read:
            reads_out[int(r[0])] = (r[4], bool(ok), bool(ex), None, r[5])
    for d in discarded:
        if d[5]:
            spacers[d[5]] += 1
            ibar_ref += need_ibar and (d[6] in ref_ibars)
        if per_read:
            reads_out[int(d[0])] = (None, False, False, d[7], d[5])
    n = done
    out = {"n": n, "extracted": int(stats.get("extracted", 0)), "matched": len(results), "matched_d1": matched_d1,
           "usable": usable, "exact": exact, "spacer_exact": spacer_exact,
           "ibar_in_reference": ibar_ref, "own_ibar": own, "with_ibar": with_ibar, "work_capped": capped,
           "fuzzy_work": work, "sample_reads": len(reads), "seconds": round(time.time() - started, 3)}
    for key in ("extracted", "matched", "usable", "exact", "spacer_exact", "ibar_in_reference"):
        out[key + "_share"] = out[key] / n if n else 0.0
    # Counted values (the nested-partner rule may lower them for a non-configured layout).
    out["usable_counted"], out["exact_counted"] = usable, exact
    out["U"], out["E"] = out["usable_share"], out["exact_share"]
    out["partner_usable"] = out["partner_exact"] = 0
    if keep:
        out["_spacers"] = spacers
        out["_assigned"] = assigned
    if per_read:
        out["_reads"] = reads_out
    return out


# --------------------------------------------------------------------------
# Reference helpers
# --------------------------------------------------------------------------


def _position(value: Any) -> str:
    """A reference position as text; an integer read as a float ("1.0", from a column that also holds a
    blank cell) is the integer ("1")."""
    text = str(value).replace("pos", "").strip()
    try:
        number = float(text)
    except ValueError:
        return text
    if number == number and number.is_integer():
        return str(int(number))
    return text


def _blank(value: Any) -> bool:
    return value is None or (isinstance(value, float) and value != value) or str(value).strip() == ""


def _rows_text(ref_df: Any, mask: Sequence[bool]) -> str:
    """'N rows (row (grna_name), ...)' for the table rows (1-based data rows) flagged in mask."""
    idx = [i for i, bad in enumerate(mask) if bad]
    names = list(ref_df["grna_name"])
    shown = ", ".join(f"{i + 1} ({'grna_name ' + repr(str(names[i])) if not _blank(names[i]) else 'empty grna_name'})"
                      for i in idx[:5])
    return f"{len(idx)} row{'s' if len(idx) != 1 else ''} ({shown}{', ...' if len(idx) > 5 else ''})"


def reference_cell_problems(ref_df: Any, cfg: Mapping | None = None) -> list[str]:
    """Cells on which Step 3 itself fails, with the table rows that hold them: an empty grna_seq (Step 3's
    spacer matcher fails on it) and an empty ibar_seq where an iBAR is configured (its iBAR matcher fails)."""
    problems = []
    blank_spacer = [_blank(v) for v in ref_df["grna_seq"]]
    if any(blank_spacer):
        problems.append(f"{_rows_text(ref_df, blank_spacer)} with an empty grna_seq")
    gs = _gs(cfg or {})
    if cfg is not None and _ibar_length(gs) > 0 and not _short_read(gs):
        blank_ibar = [_blank(v) for v in ref_df["ibar_seq"]]
        if any(blank_ibar):
            problems.append(f"{_rows_text(ref_df, blank_ibar)} with an empty ibar_seq (grna_structure.ibar_length "
                            f"is {_ibar_length(gs)})")
    return problems


def reference_position_problem(ref_df: Any) -> str | None:
    """Rows whose position is not an integer (left out of A10's single/dual decision)."""
    bad = [not _position(v).isdigit() for v in ref_df["position"]]
    if any(bad):
        return (f"{_rows_text(ref_df, bad)} of paths.grna_reference have a position that is not an integer; "
                f"they are left out of the single/dual comparison")
    return None


def reference_summary(ref_df: Any) -> dict:
    guides = ref_df.drop_duplicates("grna_name")
    spacers = set(str(s) for s in ref_df["grna_seq"])
    ibars = set(str(s) for s in ref_df["ibar_seq"] if isinstance(s, str) and s)
    return {
        "rows": len(ref_df), "guides": len(guides), "spacers": spacers, "ibars": ibars,
        "guide_spacer_lengths": Counter(len(str(s)) for s in guides["grna_seq"]),
        "guide_ibar_lengths": Counter(len(str(s)) for s in guides["ibar_seq"] if isinstance(s, str) and s),
        "spacer_lengths": Counter(len(s) for s in spacers),
        "ibar_lengths": Counter(len(s) for s in ibars),
        "positions": Counter(_position(p) for p in ref_df["position"]),
        "ibars_per_guide": Counter(ref_df["grna_name"]),
    }


def nested_partners(ref_df: Any) -> tuple[dict, dict, int]:
    """Nested pairs: two distinct reference spacers of which the shorter equals the
    longer without its first or last one or two bases.

    Returns (guide name -> set of partner guide names, guide name -> spacer,
    number of distinct spacer pairs).
    """
    names_of: dict[str, set] = collections.defaultdict(set)
    spacer_of: dict[str, str] = {}
    for name, seq in zip(ref_df["grna_name"], ref_df["grna_seq"]):
        names_of[str(seq)].add(str(name))
        spacer_of[str(name)] = str(seq)
    seqs = set(names_of)
    pairs = set()
    for long_seq in seqs:
        for k in (1, 2):
            if len(long_seq) - k < 1:
                continue
            for short in (long_seq[k:], long_seq[:-k]):
                if short in seqs and short != long_seq:
                    pairs.add((short, long_seq))
    partners: dict[str, set] = collections.defaultdict(set)
    for a, b in pairs:
        for na in names_of[a]:
            for nb in names_of[b]:
                partners[na].add(nb)
                partners[nb].add(na)
    return dict(partners), spacer_of, len(pairs)


def transform_reference(ref_df: Any, what: str) -> Any:
    new = ref_df.copy()
    if what == "reverse_complement_ibar":
        new["ibar_seq"] = [revcomp(s) if isinstance(s, str) else s for s in new["ibar_seq"]]
    elif what == "reverse_complement_grna":
        new["grna_seq"] = [revcomp(s) for s in new["grna_seq"]]
    return new


# --------------------------------------------------------------------------
# A10 and config validation (no reads)
# --------------------------------------------------------------------------


def a10(cfg: Mapping, ref_df: Any, params: Mapping | None = None) -> dict:
    """A10: the configured lengths and single/dual setting against the reference."""
    p = dict(CONSTANTS, **(params or {}))
    gs = _gs(cfg)
    single = bool(gs.get("single_guide_mode", False))
    lengths = _lengths(gs)
    ibar_length = _ibar_length(gs)
    ref = reference_summary(ref_df)
    guides = max(ref["guides"], 1)
    problems, warnings, ops = [], [], []
    uncovered = sum(c for length, c in ref["guide_spacer_lengths"].items() if length not in lengths)
    bad_ibar = 0
    if ibar_length > 0 and ref["guide_ibar_lengths"]:
        bad_ibar = sum(c for length, c in ref["guide_ibar_lengths"].items() if length != ibar_length)
    share = max(uncovered, bad_ibar) / guides
    if uncovered:
        text = (f"{uncovered} of {ref['guides']} reference guides ({uncovered / guides:.1%}) have a spacer length "
                f"that grna_structure.grna_lengths {lengths} does not list (reference spacer lengths "
                f"{dict(sorted(ref['guide_spacer_lengths'].items()))})")
        (problems if uncovered / guides >= p["a10_error_share"] else warnings).append(text)
        ops.append(("set", "grna_lengths", sorted(ref["spacer_lengths"])))
    if bad_ibar:
        text = (f"{bad_ibar} of {ref['guides']} reference guides ({bad_ibar / guides:.1%}) have an iBAR length other "
                f"than grna_structure.ibar_length {ibar_length} (reference iBAR lengths "
                f"{dict(sorted(ref['guide_ibar_lengths'].items()))})")
        (problems if bad_ibar / guides >= p["a10_error_share"] else warnings).append(text)
        if len(ref["guide_ibar_lengths"]) == 1:
            ops.append(("set", "ibar_length", next(iter(ref["guide_ibar_lengths"]))))
    positions = {position for position in ref["positions"] if position.isdigit()}
    position_problem = reference_position_problem(ref_df)
    if position_problem:
        warnings.append(position_problem)
    if single and positions - {"1"}:
        problems.append(f"grna_structure.single_guide_mode is true but paths.grna_reference has rows at position "
                        f"{', '.join(sorted(positions - {'1'}))} (a dual-guide reference)")
        ops.append(("mode", "dual", None))
    if not single and positions == {"1"}:
        problems.append("grna_structure.single_guide_mode is false but every row of paths.grna_reference is at "
                        "position 1 (a single-guide reference)")
        ops.append(("mode", "single", None))
    unused = sorted(length for length in lengths if length not in ref["spacer_lengths"])
    if unused and ref["spacer_lengths"]:
        warnings.append(f"grna_structure.grna_lengths lists {unused} nt, which no reference spacer has")
    status = "error" if problems else ("warn" if warnings else "ok")
    return {"id": "A10", "status": status, "share": round(share, 4), "problems": problems,
            "warnings": warnings, "ops": ops}


def validate(cfg: Mapping, ref_df: Any = None) -> list[dict]:
    """Config-validation warnings (no reads; never part of the check status):
    tolerance keys at 0 or below Step 3's default, and nested reference pairs."""
    out = []
    for (section, key), default in TOLERANCE_DEFAULTS.items():
        value = (cfg.get(section) or {}).get(key)
        if key == "tso_max_edit_dist" and value is None:
            continue   # Step 3 uses its default
        try:
            v = int(value)
        except (TypeError, ValueError):
            continue
        if v <= 0 or v < default:
            out.append({"kind": "tolerance_key", "key": f"{section}.{key}", "value": v, "default": default,
                        "message": f"{section}.{key} is {v}, below Step 3's default {default}: Step 3 accepts fewer "
                                   f"reads with sequencing errors; the guide-layout check never proposes a "
                                   f"tolerance key, so a loss from it is not measured"})
    if ref_df is not None:
        try:
            _, _, pairs = nested_partners(ref_df)
        except Exception:   # noqa: BLE001 - an unreadable reference is reported by A10
            pairs = 0
        if pairs:
            out.append({"kind": "nested_reference", "pairs": pairs,
                        "message": f"paths.grna_reference holds {pairs} nested spacer pairs (one spacer equals "
                                   f"another without its first or last one or two bases); reads that a measured "
                                   f"layout assigns to the nested partner of their configured guide are not "
                                   f"counted for that layout"})
    return out


def stop_level(cfg: Mapping) -> float:
    """``auto_detect.guide_layout_stop_loss`` (default 0.5, range 0.01-1; validated by pipeline_config)."""
    return float(pipeline_config.auto_detect_options(cfg)[STOP_LOSS_KEY])


def design_aware(cfg: Mapping) -> bool:
    return bool((cfg.get("guide_design") or {}).get("enabled", False)) or bool(
        _gs(cfg).get("ibar_lengths_by_position"))


def _config_problem(cfg: Mapping) -> str | None:
    """A key Step 3 reads without a default that is missing, or an invalid guide option."""
    try:
        pipeline_config.guide_options(cfg)
    except Exception as error:   # noqa: BLE001
        return str(error)
    for section, key in REQUIRED_KEYS:
        block = cfg.get(section)
        if not isinstance(block, Mapping) or block.get(key) is None:
            return f"config key {section}.{key} is missing; Step 3 reads it without a default"
    return None


def _check_reference_frame(ref_df: Any, cfg: Mapping | None = None) -> None:
    missing = [c for c in REFERENCE_COLUMNS if c not in ref_df.columns]
    if missing:
        raise ValueError(f"Missing columns in reference: {missing}")
    if len(ref_df) == 0:
        raise ValueError("the reference has no rows")
    problems = reference_cell_problems(ref_df, cfg)
    if problems:
        raise ValueError("; ".join(problems))


def validate_config(cfg: Mapping) -> dict:
    """The no-read part of the checks for a config: A10, the nested-reference and
    tolerance-key warnings. Returns ``{status, errors, warnings, a10, validation,
    reason}``; status ``skipped`` when the config has no guide layout, uses the
    design-aware route or its reference is not readable (Step 2's check reports
    the last as A10 ``reference_unreadable``)."""
    gs = cfg.get("grna_structure")
    paths = cfg.get("paths") or {}
    result = {"status": "skipped", "errors": [], "warnings": [], "a10": None, "validation": [], "reason": ""}
    if not isinstance(gs, Mapping) or not paths.get("grna_reference"):
        result["reason"] = "no grna_structure or paths.grna_reference"
        return result
    if design_aware(cfg):
        result["reason"] = "design-aware route (guide_design.enabled) is not checked"
        return result
    problem = _config_problem(cfg)
    if problem:
        result.update(status="error", errors=[problem], reason="config_key")
        return result
    reference = Path(str(paths["grna_reference"])).expanduser()
    if not reference.is_file():
        result["reason"] = f"paths.grna_reference {reference} is not a file"
        return result
    try:
        ref_df = load_reference(reference)
        _check_reference_frame(ref_df, cfg)
    except Exception as error:   # noqa: BLE001
        result.update(status="error", errors=[f"paths.grna_reference cannot be used by Step 3: {error}"],
                      reason="reference_unreadable")
        return result
    a = a10(cfg, ref_df)
    result["a10"] = a
    result["validation"] = validate(cfg, ref_df)
    result["errors"] = list(a["problems"])
    result["warnings"] = list(a["warnings"]) + [v["message"] for v in result["validation"]]
    result["status"] = "error" if result["errors"] else ("warn" if result["warnings"] else "ok")
    result["reason"] = "config_reference" if a["status"] != "ok" else ""
    return result


def print_config_validation(result: Mapping, *, prefix: str, on_mismatch: str = "error") -> bool:
    """Print the config-validation result (WARNING / ERROR lines naming the keys).
    Returns True when it blocks (an error and ``on_mismatch`` is not ``warn``)."""
    for text in result.get("warnings") or []:
        print(f"{prefix} WARNING: [guide layout, config validation] {text}", flush=True)
    errors = result.get("errors") or []
    if not errors:
        return False
    if on_mismatch == "warn":
        for text in errors:
            print(f"{prefix} WARNING: [guide layout A10, config validation] {text} (error overridden by "
                  "auto_detect.on_mismatch: warn)", flush=True)
        return False
    return True


def config_validation_error(result: Mapping) -> str:
    """One ERROR line for a blocking config-validation result."""
    return ("[guide layout A10, config validation] " + "; ".join(result.get("errors") or [])
            + ". Fix grna_structure or paths.grna_reference, or set auto_detect.on_mismatch: warn to continue")


# --------------------------------------------------------------------------
# Nested-partner rule and loss
# --------------------------------------------------------------------------


def apply_partner_rule(S3: Any, m: dict, base_reads: Mapping, partners: Mapping, spacer_of: Mapping,
                       max_lev: int) -> dict:
    """Reads that measure ``m`` assigns to a nested partner of the guide the configured
    layout (per-read result ``base_reads``, same reads) assigns them to, or of a guide in a
    partner tie the configured layout lost (discard reason ``grna_ambiguous``, the extracted
    spacer at the same distance from the winner's guide and from one of its partners, at
    most ``max_lev``), do not count in m's U and E."""
    if not partners or "_reads" not in m:
        return m
    lost_u = lost_e = 0
    for idx, (guide, ok, ex, _reason, _spacer) in m["_reads"].items():
        if not ok or guide not in partners:
            continue
        b = base_reads.get(idx)
        if b is None:
            continue
        b_guide, _bok, _bex, b_reason, b_spacer = b
        drop = False
        if b_guide is not None and b_guide in partners[guide]:
            drop = True
        elif b_guide is None and b_reason == "grna_ambiguous" and b_spacer:
            d_w = S3.levenshtein_distance(b_spacer, spacer_of[guide], max_lev + 1)
            if d_w <= max_lev:
                for p_name in sorted(partners[guide]):
                    if S3.levenshtein_distance(b_spacer, spacer_of[p_name], max_lev + 1) == d_w:
                        drop = True
                        break
        if drop:
            lost_u += 1
            lost_e += ex
    m["partner_usable"], m["partner_exact"] = lost_u, lost_e
    m["usable_counted"] = m["usable"] - lost_u
    m["exact_counted"] = m["exact"] - lost_e
    n = m["n"]
    m["U"] = m["usable_counted"] / n if n else 0.0
    m["E"] = m["exact_counted"] / n if n else 0.0
    return m


def loss_of(cfg_m: Mapping, win_m: Mapping) -> tuple[float, float, float]:
    """(loss, loss_U, loss_E): loss = max(0, min(1 - U_cfg/U_win, 1 - E_cfg/E_win));
    0 when U_win or E_win is 0."""
    lu = 1.0 - cfg_m["U"] / win_m["U"] if win_m["U"] > 0 else 0.0
    le = 1.0 - cfg_m["E"] / win_m["E"] if win_m["E"] > 0 else 0.0
    if win_m["U"] <= 0 or win_m["E"] <= 0:
        return 0.0, lu, le
    return max(0.0, min(lu, le)), lu, le


def stop_level_phrase(stop_loss: float) -> str:
    """What a loss at or above the stop level says about the measured layout: at the default 0.5 it at least
    doubles both measures; at a stop level L it raises both by at least 1/(1-L) - 1."""
    if abs(stop_loss - 0.5) < 1e-9:
        return "The measured layout at least doubles both measures"
    return f"The measured layout raises both measures by at least {1.0 / (1.0 - stop_loss) - 1.0:.0%}"


def decide_loss(loss: float, recovered_u: int, recovered_e: int, stop_loss: float, *,
                too_short: bool = False, params: Mapping | None = None) -> tuple[str, str]:
    """The A11 measured-loss row (section 'Decision'): (status, reason)."""
    p = dict(CONSTANTS, **(params or {}))
    if too_short and loss >= p["warn_loss"]:
        return "warn", "measured_loss_short_reads"
    if stop_loss < 1.0 and loss >= stop_loss and recovered_u >= p["min_recovered"] \
            and recovered_e >= p["min_recovered"]:
        return "error", "measured_loss"
    if loss >= p["warn_loss"]:
        return "warn", "measured_loss"
    return "ok", ""


# --------------------------------------------------------------------------
# Candidate proposer (proposes only; every candidate is measured)
# --------------------------------------------------------------------------


def consensus_column(column: Iterable[str], p: Mapping, min_reads: int | None = None):
    counts = Counter(b for b in column if b in "ACGT")
    total = sum(counts.values())
    if total < (p["min_column_reads"] if min_reads is None else min_reads):
        return None, 0.0, total
    base, count = min(counts.items(), key=lambda kv: (-kv[1], kv[0]))   # ties: A < C < G < T
    return base, count / total, total


def tso_ends(S3: Any, reads: Sequence[str], tso: str, max_dist: int) -> list[int]:
    return [S3.find_tso(r, tso, max_dist)[0] for r in reads]


def _hw_start(pattern: str, text: str, k: int) -> int | None:
    """Start of the best infix alignment of ``pattern`` in ``text`` (edit distance <= k):
    edlib HW mode, first location; a pure-Python equivalent where edlib is missing."""
    try:
        import edlib
    except ImportError:
        edlib = None
    if edlib is not None:
        hit = edlib.align(pattern, text, mode="HW", k=k, task="locations")
        if hit["editDistance"] >= 0 and hit["locations"]:
            return hit["locations"][0][0]
        return None
    m, n = len(pattern), len(text)
    previous = [(0, j) for j in range(n + 1)]   # (cost, start) with a free start in the text
    for i in range(1, m + 1):
        current = [(i, 0)] + [(0, 0)] * n
        for j in range(1, n + 1):
            diag = (previous[j - 1][0] + (pattern[i - 1] != text[j - 1]), previous[j - 1][1])
            up = (previous[j][0] + 1, previous[j][1])
            left = (current[j - 1][0] + 1, current[j - 1][1])
            current[j] = min(diag, up, left, key=lambda c: c[0])
        previous = current
    best = min(cost for cost, _ in previous[1:]) if n else m
    if best > k:
        return None
    for cost, start in previous[1:]:
        if cost == best:
            return start
    return None


def derive_tso(S3: Any, reads: Sequence[str], cfg: Mapping, p: Mapping) -> tuple[list, dict]:
    """TSO candidates: (a) read consensus over the configured TSO's place; (b) the TSO
    without its last 1 or 2 bases; (c) always: the TSO plus the commonest base after
    Step 3's TSO end, and plus the two commonest; (d) the TSO plus the constant bases
    after its end, up to max_shift; (e) (a) plus the first base of (c)."""
    gs = _gs(cfg)
    tso = str(gs["fixed_seq_1"]).upper()
    out = []
    starts = []
    k = max(1, len(tso) // 3)
    for read in reads:
        start = _hw_start(tso, read[:50 + k], k)
        if start is not None:
            starts.append((read, start))
    cons = []
    for i in range(len(tso)):
        base, _share, _total = consensus_column([r[s + i] for r, s in starts if s + i < len(r)], p)
        cons.append(base if base is not None else tso[i])
    consensus = "".join(cons)
    if consensus != tso:
        out.append(("tso_consensus", consensus))
    for j in (1, 2):
        if len(tso) > j + 10:
            out.append((f"tso_minus_{j}", tso[:-j]))
    ends = tso_ends(S3, reads, tso, int(gs.get("tso_max_edit_dist", 3)))
    commonest = ""
    for i in range(2):
        base, _share, _total = consensus_column(
            [r[e + i] for r, e in zip(reads, ends) if e >= 0 and e + i < len(r)], p, min_reads=1)
        if base is None:
            break
        commonest += base
        out.append((f"tso_plus_commonest_{i + 1}", tso + commonest))
    extension = ""
    for i in range(p["max_shift"]):
        base, share, _total = consensus_column(
            [r[e + i] for r, e in zip(reads, ends) if e >= 0 and e + i < len(r)], p)
        if base is None or share < p["constant_share"]:
            break
        extension += base
        out.append((f"tso_plus_{i + 1}", tso + extension))
    first = commonest[:1] or extension[:1]
    if consensus != tso and first:
        out.append(("tso_consensus_plus", consensus + first))
    seen, unique = set(), []
    for name, value in out:
        if value not in seen and value != tso:
            seen.add(value)
            unique.append((name, value))
    return unique, {"reads_with_relaxed_tso": len(starts), "consensus": consensus, "extension": extension,
                    "commonest_next": commonest}


def derive_elements(S3: Any, reads: Sequence[str], cfg: Mapping, ref: Mapping, p: Mapping) -> tuple[list, dict]:
    """Scaffold elements after Step 3's TSO end: each a stem (a constant run found by a
    k-mer census at spacer-like offsets, extended over constant columns), its spacer
    lengths, the variable stretch after it (iBAR length) and the following constant run
    (tracr). A group splits at a two-base column when both halves continue constant."""
    gs = _gs(cfg)
    tso = str(gs["fixed_seq_1"]).upper()
    ends = tso_ends(S3, reads, tso, int(gs.get("tso_max_edit_dist", 3)))
    suffixes = [r[e:] for r, e in zip(reads, ends) if e >= 0]
    n_tso = len(suffixes)
    k = p["kmer"]
    lengths = set(ref["spacer_lengths"]) or set(_lengths(gs))
    lo = max(0, min(lengths) - p["max_shift"])
    hi = max(lengths) + p["max_shift"]
    floor = p["element_share"] * max(n_tso, 1)

    def column(group, rel):
        return [suffixes[i][q + rel] for i, q in group if 0 <= q + rel < len(suffixes[i])]

    def constant_run(group, rel, step, limit):
        n = 0
        while n < limit:
            base, share, _total = consensus_column(column(group, rel + step * n), p)
            if base is None or share < p["constant_share"]:
                break
            n += 1
        return n

    def split(group, rel, step):
        counts = Counter(b for b in column(group, rel) if b in "ACGT")
        top = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[:2]
        if len(top) < 2 or top[1][1] < floor:
            return None
        subs = []
        for b, _ in top:
            sg = [(i, q) for i, q in group if 0 <= q + rel < len(suffixes[i]) and suffixes[i][q + rel] == b]
            if len(sg) < floor or constant_run(sg, rel + step, step, 2) < 2:
                return None
            subs.append(sg)
        return subs

    def grow(group, depth):
        left = constant_run(group, -1, -1, 40)
        if depth < 3:
            subs = split(group, -left - 1, -1)
            if subs:
                return [e for sg in subs for e in grow(sg, depth + 1)]
        right = constant_run(group, k, +1, 60)
        if depth < 3:
            subs = split(group, k + right, +1)
            if subs:
                return [e for sg in subs for e in grow(sg, depth + 1)]
        run = "".join(consensus_column(column(group, j), p)[0] or "N" for j in range(-left, k + right))
        offsets = Counter(q - left for i, q in group)
        variable, tracr, tracr_found = 0, "", False
        j = k + right
        while variable <= 30:
            base, share, _total = consensus_column(column(group, j), p)
            if base is None:
                break
            if share >= p["constant_share"]:
                ok = True
                for t in range(1, p["tracr_min_run"]):
                    b2, s2, _ = consensus_column(column(group, j + t), p)
                    if b2 is None:
                        break
                    if s2 < p["constant_share"]:
                        ok = False
                        break
                if ok:
                    tracr_found = True
                    break
            variable += 1
            j += 1
        if tracr_found:
            while len(tracr) < 40:
                base, share, _total = consensus_column(column(group, j), p)
                if base is None or share < p["constant_share"]:
                    break
                tracr += base
                j += 1
        return [{"stem_run": run, "reads": len(group), "share": len(group) / max(n_tso, 1),
                 "offsets": dict(sorted(offsets.items())), "variable_after_run": variable,
                 "tracr_found": tracr_found, "tracr_run": tracr}]

    elements: list = []
    remaining = list(range(n_tso))
    excluded: set = set()
    while len(elements) < p["max_elements"]:
        census: Counter = Counter()
        for i in remaining:
            sfx = suffixes[i]
            seen = set()
            for d in range(lo, min(hi, len(sfx) - k) + 1):
                kmer = sfx[d:d + k]
                if kmer not in excluded and "N" not in kmer:
                    seen.add(kmer)
            census.update(seen)
        if not census:
            break
        kmer, count = min(census.items(), key=lambda kv: (-kv[1], kv[0]))
        if count < floor:
            break
        group = []
        for i in remaining:
            pos = suffixes[i].find(kmer, lo, hi + k)
            if pos >= 0:
                group.append((i, pos))
        found = grow(group, 0)
        elements.extend(e for e in found if e["reads"] >= floor)
        members = {i for i, _ in group}
        remaining = [i for i in remaining if i not in members]
        excluded.add(kmer)
        for e in found:
            run = e["stem_run"]
            for st in range(len(run) - k + 1):
                excluded.add(run[st:st + k])
    elements.sort(key=lambda e: -e["reads"])
    return elements[:p["max_elements"]], {"reads_with_tso": n_tso, "offset_range": [lo, hi]}


def hamming_at_most(a: str, b: str, limit: int) -> bool:
    if len(a) != len(b):
        return False
    d = 0
    for x, y in zip(a, b):
        if x != y:
            d += 1
            if d > limit:
                return False
    return True


def hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))


def element_values(element: Mapping, cfg_stem: str, cfg_tracr: str, ibar_cfg: int):
    """(stem, iBAR length, tracr) proposed by one element; a truncated anchor is never proposed."""
    run = element["stem_run"]
    variable = element["variable_after_run"]
    if variable > 0:
        stem = run
        ibar = variable if element["tracr_found"] else ibar_cfg
    else:
        stem = run[:len(cfg_stem)] if cfg_stem and len(run) >= len(cfg_stem) else (run if not cfg_stem else None)
        ibar = ibar_cfg
    tracr = element["tracr_run"]
    if tracr and cfg_tracr:
        if len(tracr) >= len(cfg_tracr):
            tracr = tracr[:len(cfg_tracr)]
        elif cfg_tracr.startswith(tracr):
            tracr = cfg_tracr
    return stem, ibar, tracr


def changes_apply(cfg: Mapping, ref_df: Any, changes: Mapping) -> tuple[dict, Any]:
    new_cfg = copy.deepcopy(dict(cfg))
    new_cfg["grna_structure"] = dict(new_cfg.get("grna_structure") or {})
    new_ref = ref_df
    gs = new_cfg["grna_structure"]
    for key, value in changes.items():
        if key == "reference":
            for what in value:
                new_ref = transform_reference(new_ref, what)
        else:
            gs[key] = value
    return new_cfg, new_ref


def merge(*dicts: Mapping) -> dict:
    out: dict = {}
    for d in dicts:
        for k, v in d.items():
            if k == "reference":
                out["reference"] = sorted(set(out.get("reference", [])) | set(v))
            else:
                out[k] = v
    return out


def effective_changes(cfg: Mapping, changes: Mapping) -> dict:
    gs = _gs(cfg)
    out = {}
    for k, v in changes.items():
        if k == "reference":
            if v:
                out[k] = sorted(v)
        elif gs.get(k) != v:
            out[k] = v
    return out


def propose_downstream(S3: Any, sub: Sequence[str], cfg: Mapping, ref: Mapping, measured: Mapping,
                       p: Mapping) -> tuple[list, list, dict]:
    """Families 2-6: stems, tracrs, single/dual towards the reference's setting, iBAR
    length, spacer lengths (only lengths the reference has), reference column reading."""
    gs = _gs(cfg)
    single = bool(gs.get("single_guide_mode", False))
    ibar_cfg = _ibar_length(gs)
    elements, info = derive_elements(S3, sub, cfg, ref, p)
    cands = []
    stems_cfg = [("fixed_seq_2", "fixed_seq_4")] + ([] if single else [("fixed_seq_3", "fixed_seq_5")])
    vals = [element_values(e, str(gs.get("fixed_seq_2") or ""), str(gs.get("fixed_seq_4") or ""), ibar_cfg)
            for e in elements]
    if elements:
        fs2, fs3 = str(gs.get("fixed_seq_2") or ""), str(gs.get("fixed_seq_3") or "")

        def dist(x, y):
            # Edit distance: a configured stem with a deleted or inserted base is still
            # matched to its own element.
            return S3.levenshtein_distance(x, y)

        idx = range(len(elements))
        if single or len(elements) == 1:
            if single:
                i = min(idx, key=lambda i: (dist(vals[i][0] or "", fs2), i))
                pairs = [(stems_cfg[0], i)]
            else:
                d0, d1 = dist(vals[0][0] or "", fs2), dist(vals[0][0] or "", fs3)
                pairs = [(stems_cfg[0 if d0 <= d1 else 1], 0)]
        else:
            i, j = min(((i, j) for i in idx for j in idx if i != j),
                       key=lambda ij: (dist(vals[ij[0]][0] or "", fs2) + dist(vals[ij[1]][0] or "", fs3), ij))
            pairs = [(stems_cfg[0], i), (stems_cfg[1], j)]
        anchor_changes = {}
        for (sk, tk), ei in pairs:
            stem, _ibar, tracr = vals[ei]
            if stem and stem != gs.get(sk):
                cands.append((f"stem_{sk}", {sk: stem}))
                anchor_changes[sk] = stem
            if tracr and tracr != gs.get(tk) and ibar_cfg > 0:
                cands.append((f"tracr_{tk}", {tk: tracr}))
                anchor_changes[tk] = tracr
        if len(anchor_changes) > 1:
            cands.append(("anchors_all", dict(anchor_changes)))
        ref_dual = bool(set(ref["positions"]) - {"1"})
        if single and len(elements) >= 2 and ref_dual and vals[pairs[0][1]][0] is not None:
            first = pairs[0][1]
            second = min(i for i in range(len(elements)) if i != first)
            s1, _i1, t1 = vals[first]
            s2, _i2, t2 = vals[second]
            s2 = s2 or elements[second]["stem_run"]
            change = {"single_guide_mode": False, "fixed_seq_3": s2}
            if s1 != gs.get("fixed_seq_2"):
                change["fixed_seq_2"] = s1
            if ibar_cfg > 0:
                change["fixed_seq_5"] = t2 or str(gs.get("fixed_seq_4") or "")
                if t1 and t1 != gs.get("fixed_seq_4"):
                    change["fixed_seq_4"] = t1
            if len(s2) != len(s1):
                change["fixed_seq_3"] = s2[:len(s1)] if len(s2) > len(s1) else s2
            cands.append(("mode_dual", change))
        if not single and len(elements) == 1 and not ref_dual:
            change = {"single_guide_mode": True, "fixed_seq_3": "", "fixed_seq_5": ""}
            (sk, _tk), _ei = pairs[0]
            if sk == "fixed_seq_3":
                change.update(fixed_seq_2=gs.get("fixed_seq_3"), fixed_seq_4=gs.get("fixed_seq_5"))
            cands.append(("mode_single", change))
        main = vals[pairs[0][1]]
        if ibar_cfg > 0 and main[1] and main[1] != ibar_cfg and elements[pairs[0][1]]["tracr_found"]:
            cands.append(("ibar_length_reads", {"ibar_length": int(main[1])}))
        offs: Counter = Counter()
        for e in elements:
            offs.update({int(k): v for k, v in e["offsets"].items()})
        total = sum(offs.values())
        derived = sorted(L for L, c in offs.items() if total and c / total >= p["length_share"] and L > 0
                         and L in ref["spacer_lengths"])
        if derived and derived != sorted(_lengths(gs)):
            cands.append(("grna_lengths_reads", {"grna_lengths": derived}))
    ref_lengths = sorted(ref["spacer_lengths"])
    if ref_lengths and ref_lengths != sorted(_lengths(gs)):
        cands.append(("grna_lengths_reference", {"grna_lengths": ref_lengths}))
    if ibar_cfg > 0 and len(ref["ibar_lengths"]) == 1:
        L = next(iter(ref["ibar_lengths"]))
        if L != ibar_cfg:
            cands.append(("ibar_length_reference", {"ibar_length": L}))
    spacers = measured.get("_spacers", Counter())
    if spacers:
        direct = sum(c for s, c in spacers.items() if s in ref["spacers"])
        rc_set = {revcomp(s) for s in ref["spacers"]}
        rc = sum(c for s, c in spacers.items() if s in rc_set)
        if rc > direct and rc >= p["min_recovered"]:
            cands.append(("reference_grna_rc", {"reference": ["reverse_complement_grna"]}))
    direct, rc = measured.get("_ibars_direct", 0), measured.get("_ibars_rc", 0)
    if ibar_cfg > 0 and (rc > direct or direct == 0):
        cands.append(("reference_ibar_rc", {"reference": ["reverse_complement_ibar"]}))
    return cands, elements, info


def ibar_orientation_counts(S3: Any, reads: Sequence[str], cfg: Mapping, ref: Mapping) -> tuple[int, int]:
    """Extracted iBARs (Step 3's extract_grna_ibar) exactly in the reference iBAR pool / its reverse complement."""
    gs = _gs(cfg)
    single = bool(gs.get("single_guide_mode", False))
    ib = _ibar_length(gs)
    if ib <= 0 or not ref["ibars"]:
        return 0, 0
    rc = {revcomp(s) for s in ref["ibars"]}
    direct = rev = 0
    for read in reads:
        res = S3.extract_grna_ibar(read, gs["fixed_seq_1"], gs["fixed_seq_2"],
                                   None if single else gs.get("fixed_seq_3"),
                                   gs.get("grna_lengths", [20, 21]), ib, gs.get("fixed_seq_4"),
                                   None if single else gs.get("fixed_seq_5"), gs["fixed_seq_max_mismatches"],
                                   gs.get("tso_max_edit_dist", 3))
        if res is None:
            continue
        direct += res["ibar_seq"] in ref["ibars"]
        rev += res["ibar_seq"] in rc
    return direct, rev


def second_scaffold(reads: Sequence[str], win_cfg: Mapping, ref: Mapping, elements: Sequence[Mapping],
                    ends: Sequence[int], p: Mapping) -> dict | None:
    """A13: the largest share of TSO reads carrying a stem that no configured anchor
    explains, at Step 3's offsets after its tolerance."""
    gs = _gs(win_cfg)
    single = bool(gs.get("single_guide_mode", False))
    stems = [str(gs.get("fixed_seq_2") or "")] + ([] if single else [str(gs.get("fixed_seq_3") or "")])
    mm = int(gs["fixed_seq_max_mismatches"])
    best = None
    n_tso = sum(e >= 0 for e in ends)
    others = [str(gs.get(k) or "") for k in ("fixed_seq_1", "fixed_seq_4", "fixed_seq_5")] + \
        [x["tracr_run"] for x in elements if x.get("tracr_run")]
    for e in elements:
        run = e["stem_run"]
        L = len(stems[0])
        stem = run[:L] if len(run) >= L else run
        if any(o and (stem in o or o in run) for o in others if len(o) >= 8):
            continue
        if any(len(s) == len(stem) and hamming(s, stem) <= mm for s in stems if s) or any(
                s and (s in run or run in s) for s in stems):
            continue
        lengths = sorted(int(k) for k, v in e["offsets"].items() if v >= p["length_share"] * e["reads"])
        hits, spacer_hits = 0, 0
        for read, end in zip(reads, ends):
            if end < 0:
                continue
            for Lg in lengths:
                text = read[end + Lg:end + Lg + len(stem)]
                if len(text) == len(stem) and hamming_at_most(text, stem, mm):
                    hits += 1
                    spacer_hits += read[end:end + Lg] in ref["spacers"]
                    break
        share = hits / n_tso if n_tso else 0.0
        cand = {"stem": stem, "lengths": lengths, "reads": hits, "share": round(share, 4),
                "reference_spacer_share": round(spacer_hits / hits, 4) if hits else 0.0}
        if best is None or cand["share"] > best["share"]:
            best = cand
    return best


# --------------------------------------------------------------------------
# The check
# --------------------------------------------------------------------------


def subsample(reads: Sequence[str], size: int) -> tuple[list[str], float]:
    if len(reads) <= size:
        return list(reads), 1
    chosen = sorted(_order(len(reads))[:size])
    return [reads[i] for i in chosen], round(len(reads) / size, 2)


REMEDY_HEADER = ("Remedy (measured layout): change only these values, then run again; set each grna_structure.<key> "
                 "inside the existing grna_structure block and keep its other keys:")


def config_lines(cfg: Mapping, changes: Mapping) -> list[str]:
    """Remedy lines: the measured layout, one dotted key per line with the configured value beside it.
    No bare ``grna_structure:`` line: pasted as a block it would replace the whole block (YAML keeps the
    last duplicate key)."""
    lines = []
    gs = _gs(cfg)
    for k in sorted(k for k in changes if k != "reference"):
        lines.append(f"grna_structure.{k}: {json.dumps(changes[k])}   # configured: {json.dumps(gs.get(k))}")
    for what in changes.get("reference", []):
        if what == "reverse_complement_ibar":
            lines.append("paths.grna_reference: reverse-complement its ibar_seq column (or rebuild it in Step 0 "
                         "with the other value of design.rev_comp_ibar)")
        elif what == "reverse_complement_grna":
            lines.append("paths.grna_reference: reverse-complement its grna_seq column")
    return lines


def remedy_text(cfg: Mapping, changes: Mapping) -> str:
    """The remedy as one line (for the ERROR line): key, measured value, configured value."""
    gs = _gs(cfg)
    parts = [f"grna_structure.{k}: {json.dumps(changes[k])} (configured {json.dumps(gs.get(k))})"
             for k in sorted(k for k in changes if k != "reference")]
    for what in changes.get("reference", []):
        if what == "reverse_complement_ibar":
            parts.append("paths.grna_reference: reverse-complement its ibar_seq column (or rebuild it in Step 0 "
                         "with the other value of design.rev_comp_ibar)")
        elif what == "reverse_complement_grna":
            parts.append("paths.grna_reference: reverse-complement its grna_seq column")
    return "; ".join(parts)


def score(m: Mapping, base: Mapping, n: int) -> float:
    """Search score: min(U_m / U_cfg, E_m / E_cfg) on the same reads (a configured value
    below one read counts as one read). The decision's loss is 1 - 1/score."""
    if m.get("U", -1) < 0:
        return -1.0
    floor = 1.0 / max(n, 1)
    return min(m["U"] / max(base["U"], floor), m["E"] / max(base["E"], floor))


def _new_record(library: str, source: str) -> dict:
    return {"version": RECORD_VERSION, "library": library, "source": source, "step3_sha256": "",
            "status": "ok", "reason": "", "overridden": None, "rows": [], "layouts": [], "remedy": [],
            "remedy_changes": {}, "messages": [], "evaluations": 0, "info": [], "validation": [],
            "nested_pairs": 0}


def not_checked_record(library: str = "", reason: str = "step1c") -> dict:
    """The record of guide reads taken from the GEX library (Step 1c): not checked."""
    record = _new_record(library, SOURCE_STEP1C)
    record["rows"].append({"id": "A11", "status": "not_checked", "reason": reason,
                           "message": "not checked (Step 1c): guide reads taken from the GEX library; the "
                                      "guide-layout checks are not run on them until tested on such reads"})
    record["status"] = "not_checked"
    record["reason"] = reason
    record["messages"] = [f"[A11] not_checked: {record['rows'][0]['message']}"]
    return record


def check(reads: Sequence[Any], cfg: Mapping, reference: Any = None, *, library: str = "",
          source: str = SOURCE_DEDICATED, on_mismatch: str | None = None,
          allow_small_input: bool | None = None, params: Mapping | None = None,
          sample_problem: str | None = None) -> dict:
    """The guide-layout check of one library on its pooled detection sample.

    ``reads``: guide R1 sequences (str or bytes), head and window pooled.
    ``reference``: a path or a table shaped as Step 3's ``load_reference`` returns
    it (default ``paths.grna_reference``). ``on_mismatch`` / ``allow_small_input``
    default to the config's ``auto_detect`` values. ``params`` overrides constants
    (tests only). Returns the record (see docs/AUTO_DETECTION.md).
    """
    p = dict(CONSTANTS, **(params or {}))
    started = time.time()
    record = _new_record(library, source)
    _TRUNCATED.clear()
    if sample_problem:
        record["sample_problem"] = sample_problem

    def row(check_id, status, reason, message, **extra):
        record["rows"].append(dict(id=check_id, status=status, reason=reason, message=message, **extra))

    try:
        auto = pipeline_config.auto_detect_options(cfg)
    except pipeline_config.ConfigError as error:
        row("A10", "error", "config_key", f"the auto_detect block cannot be used: {error}")
        return _decide(record, bool(allow_small_input), on_mismatch or "error", started)
    allow_small = auto["allow_small_input"] if allow_small_input is None else bool(allow_small_input)
    on_mismatch = auto["on_mismatch"] if on_mismatch is None else on_mismatch

    if source == SOURCE_STEP1C:
        return _finish(not_checked_record(library), started)
    if design_aware(cfg):
        row("A11", "skipped", "design_aware", "skipped: the design-aware route (guide_design.enabled) is not "
            "checked until tested")
        return _decide(record, allow_small, on_mismatch, started)
    if not isinstance(cfg.get("grna_structure"), Mapping) or (
            reference is None and not (cfg.get("paths") or {}).get("grna_reference")):
        row("A11", "skipped", "no_guide_layout", "skipped: the config has no grna_structure block or no "
            "paths.grna_reference, so there is no guide layout to check (Step 3 needs both)")
        return _decide(record, allow_small, on_mismatch, started)
    S3, sha = step3()
    record["step3_sha256"] = sha[:16]
    problem = _config_problem(cfg)
    if problem:
        row("A10", "error", "config_key", f"the guide config cannot be used by Step 3: {problem}")
        return _decide(record, allow_small, on_mismatch, started)
    p["stop_loss"] = stop_level(cfg)
    record["stop_loss"] = p["stop_loss"]
    try:
        if reference is None:
            reference = (cfg.get("paths") or {}).get("grna_reference")
        ref_df = load_reference(reference) if not hasattr(reference, "columns") else reference
        _check_reference_frame(ref_df, cfg)
    except Exception as error:   # noqa: BLE001
        row("A10", "error", "reference_unreadable",
            f"paths.grna_reference cannot be used by Step 3: {error}. Step 3 would stop on it")
        return _decide(record, allow_small, on_mismatch, started)
    ref = reference_summary(ref_df)
    gs = _gs(cfg)
    record["validation"] = validate(cfg, ref_df)
    partners, spacer_of, n_pairs = nested_partners(ref_df)
    record["nested_pairs"] = n_pairs
    max_lev = int(cfg["grna_matching"]["max_lev_dist"])
    a = a10(cfg, ref_df, p)
    a_msg = "; ".join(a["problems"] + a["warnings"]) or \
        "grna_lengths, ibar_length and single_guide_mode fit paths.grna_reference"
    row("A10", a["status"], "config_reference" if a["status"] != "ok" else "", a_msg,
        share=a["share"], ops=[list(op) for op in a["ops"]])
    reads = [(r.decode("ascii", "replace") if isinstance(r, (bytes, bytearray)) else str(r)).upper()
             for r in reads]
    reads = [r for r in reads if r]
    record["sample"] = {"reads": len(reads),
                        "read_lengths": {str(k): v for k, v in Counter(len(r) for r in reads).most_common(8)}}
    if not reads:
        row("A11", "insufficient", "no_reads", "the detection sample holds no guide read")
        return _decide(record, allow_small, on_mismatch, started)
    sub, step = subsample(reads, p["search_reads"])
    record["sample"].update(search_reads=len(sub), search_step=step)
    cache: dict = {}
    base_reads: dict = {}   # per-read results of the configured layout, per sample (nested-partner rule)

    def evaluate(label, changes, which="search"):
        changes = effective_changes(cfg, changes)
        key = (json.dumps(changes, sort_keys=True), which)
        if key in cache:
            return cache[key]
        if which == "search" and record["evaluations"] >= p["max_evaluations"]:
            return None
        c2, r2 = changes_apply(cfg, ref_df, changes)
        try:
            m = measure(sub if which == "search" else reads, c2, r2,
                        budget=p["work_search"] if which == "search" else p["work_full"],
                        chunk=p["chunk_reads"], per_read=bool(partners))
            if partners:
                if not changes:
                    base_reads[which] = m["_reads"]
                elif which in base_reads:
                    apply_partner_rule(S3, m, base_reads[which], partners, spacer_of, max_lev)
                m.pop("_reads", None)
        except Exception as error:   # noqa: BLE001 - a layout Step 3 cannot run never wins
            m = {"error": repr(error), "usable": -1, "usable_share": -1.0, "n": 0, "U": -1.0, "E": -1.0,
                 "exact": -1, "exact_share": -1.0}
        if which == "search":
            record["evaluations"] += 1
        rec = {"label": label, "changes": changes, "sample": which,
               **{k: v for k, v in m.items() if not k.startswith("_")}}
        record["layouts"].append(rec)
        cache[key] = (rec, m)
        return cache[key]

    def sc(m):
        return score(m, base_m, len(sub))

    def better(a_m, b_m):
        if a_m.get("U", -1) < 0:
            return False
        return (sc(a_m) > sc(b_m) * (1 + p["search_gain"])
                and max(a_m["U"] - b_m["U"], a_m["E"] - b_m["E"]) * len(sub) >= 1)

    def not_worse(a_m, b_m):
        return a_m.get("U", -1) >= 0 and sc(a_m) >= sc(b_m) * (1 - p["search_gain"])

    def a10_passes(changes):
        c2, r2 = changes_apply(cfg, ref_df, changes)
        return a10(c2, r2, p)["status"] != "error"

    # 1. configured layout on the search subsample
    base_rec, base_m = evaluate("configured", {})
    best = ({}, base_rec, base_m)
    proposals = []
    # 2. TSO family
    try:
        tso_cands, tso_info = derive_tso(S3, sub, cfg, p)
    except Exception as error:   # noqa: BLE001
        tso_cands, tso_info = [], {"error": repr(error)}
    record["proposer"] = {"tso": tso_info}
    for name, value in tso_cands:
        proposals.append(name)
        got = evaluate(name, {"fixed_seq_1": value})
        if got and better(got[1], best[2]):
            best = ({"fixed_seq_1": value}, got[0], got[1])
    # 3. downstream families, greedy rounds on top of the current best
    tried: set = set()
    mode_cands = []
    anchor_cands: list = []
    for round_index in range(3):
        cur_cfg, cur_ref = changes_apply(cfg, ref_df, best[0])
        measured: dict = {}
        try:
            cur_ref_sum = reference_summary(cur_ref)
            measured = dict(best[2])
            d, r = ibar_orientation_counts(S3, sub[:5000], cur_cfg, cur_ref_sum)
            measured["_ibars_direct"], measured["_ibars_rc"] = d, r
            cands, elements, info = propose_downstream(S3, sub, cur_cfg, cur_ref_sum, measured, p)
            if round_index > 0:
                tso_again, _ = derive_tso(S3, sub, cur_cfg, p)
                cands = cands + [(name + "_on_best", {"fixed_seq_1": value}) for name, value in tso_again]
        except Exception as error:   # noqa: BLE001
            cands, elements, info = [], [], {"error": repr(error)}
        if round_index == 0:
            anchor_cands = [(n, c) for n, c in cands if n.startswith(("stem_", "tracr_", "anchors_all"))]
            record["proposer"]["elements"] = elements
            record["proposer"]["element_info"] = info
            record["proposer"]["ibar_orientation_exact"] = {"direct": measured.get("_ibars_direct"),
                                                            "reverse_complement": measured.get("_ibars_rc")}
        gained = []
        mode_cands.extend((n, c) for n, c in cands if n in ("mode_single", "mode_dual"))
        variants = []
        for name, changes in cands:
            variants.append((name, merge(best[0], changes)))
            if round_index == 0 and best[0]:
                variants.append((name + "_alone", merge(changes)))
        for name, total in variants:
            sig = json.dumps(effective_changes(cfg, total), sort_keys=True)
            if sig in tried:
                continue
            tried.add(sig)
            proposals.append(name)
            got = evaluate(name, total)
            if got and better(got[1], best[2]):
                gained.append((sc(got[1]), -len(effective_changes(cfg, total)), name, total, got))
        if not gained:
            break
        gained.sort(key=lambda x: (-x[0], -x[1], x[2]))
        top = gained[0]
        new_best = (top[3], top[4][0], top[4][1])
        if len(gained) > 1:
            combo: dict = {}
            for g in gained:
                combo = merge(combo, effective_changes(cfg, g[3]))
            got = evaluate("combined", combo)
            if got and better(got[1], new_best[2]):
                new_best = (combo, got[0], got[1])
        best = new_best
    # 4. A10 settings enter the winner only when they make A10 pass
    if a["status"] == "error" and not a10_passes(best[0]):
        mode_ops = [op for op in a["ops"] if op[0] == "mode"]
        set_ops = {op[1]: op[2] for op in a["ops"] if op[0] == "set"}
        modes = [("", {})]
        if mode_ops:
            want_single = mode_ops[0][1] == "single"
            modes += [(n, c) for n, c in mode_cands if bool(c.get("single_guide_mode")) == want_single]
            if want_single:
                win_gs = changes_apply(cfg, ref_df, best[0])[0]["grna_structure"]
                modes += [("mode_single_variant1", {"single_guide_mode": True, "fixed_seq_3": "", "fixed_seq_5": ""})]
                for label, g in (("winner", win_gs), ("configured", gs)):
                    if g.get("fixed_seq_3"):
                        modes.append((f"mode_single_variant2_{label}",
                                      {"single_guide_mode": True, "fixed_seq_3": "", "fixed_seq_5": "",
                                       "fixed_seq_2": g.get("fixed_seq_3"), "fixed_seq_4": g.get("fixed_seq_5")}))
        sets = [("", {})] + ([("a10_set", dict(set_ops))] if set_ops else [])
        options, seen = [], set()

        def a10_options(bases):
            for mname, mchange in modes:
                for sname, schange in sets:
                    if not mchange and not schange:
                        continue
                    for base_name, base_changes in bases:
                        total = merge(base_changes, mchange, schange)
                        sig = json.dumps(effective_changes(cfg, total), sort_keys=True)
                        if sig in seen or not a10_passes(total):
                            continue
                        seen.add(sig)
                        got = evaluate(f"a10_{mname or 'nomode'}_{sname or 'noset'}_{base_name}", total)
                        if got and not_worse(got[1], best[2]):
                            options.append((sc(got[1]), -len(effective_changes(cfg, total)), sig, total, got))

        a10_options((("on_winner", best[0]), ("alone", {})))
        if not options:
            # An A10 setting and an anchor error that each lower a measure alone can be right together (spacer
            # lengths +1 with a TSO that ends one base early): the A10 settings on top of the TSO and anchor
            # candidates measured above.
            a10_options([(f"on_{name}", {"fixed_seq_1": value}) for name, value in tso_cands]
                        + [(f"on_{name}", changes) for name, changes in anchor_cands])
        if options:
            options.sort(key=lambda x: (-x[0], -x[1], x[2]))
            best = (options[0][3], options[0][4][0], options[0][4][1])
            try:
                tso_again, _ = derive_tso(S3, sub, changes_apply(cfg, ref_df, best[0])[0], p)
            except Exception:   # noqa: BLE001
                tso_again = []
            for name, value in tso_again:
                total = merge(best[0], {"fixed_seq_1": value})
                got = evaluate(name + "_after_a10", total)
                if got and better(got[1], best[2]):
                    best = (total, got[0], got[1])
    # 5. leave-one-out pruning
    changed = effective_changes(cfg, best[0])
    if len(changed) > 1:
        winner_a10_ok = a10_passes(changed)
        for key in sorted(changed):
            if key in ("single_guide_mode",) or key not in changed:
                continue
            if key in ("fixed_seq_3", "fixed_seq_5") and "single_guide_mode" in changed:
                continue
            trial = {k: v for k, v in changed.items() if k != key}
            if winner_a10_ok and not a10_passes(trial):
                continue
            got = evaluate("prune_" + key, trial)
            if got and not_worse(got[1], best[2]):
                changed = trial
                best = (trial, got[0], got[1])
    record["proposer"]["proposals"] = proposals
    winner_changes = effective_changes(cfg, best[0])
    # 9. information line (never a finding)
    search = [lay for lay in record["layouts"] if lay["sample"] == "search" and lay.get("U", -1) >= 0]
    if search:
        top_u = max(search, key=lambda lay: (lay["U"], -len(lay["changes"])))
        win_sub = best[1]
        if top_u["changes"] != win_sub["changes"] and win_sub["U"] < top_u["U"] * (1 - p["warn_loss"]):
            record["info"].append({
                "kind": "higher_usable_not_exact", "changes": top_u["changes"],
                "U": round(top_u["U"], 5), "E": round(top_u["E"], 5),
                "U_winner": round(win_sub["U"], 5), "E_winner": round(win_sub["E"], 5),
                "message": (f"information: the layout {json.dumps(top_u['changes'], sort_keys=True)} yields more "
                            f"usable reads on the search subsample ({_pct(top_u['U'])} against {_pct(win_sub['U'])}) "
                            f"but not more exact reads by the search gain ({_pct(top_u['E'])} against "
                            f"{_pct(win_sub['E'])}): fuzzy matches only, not a finding")})
    # 8. full pooled sample: configured and winner
    cfg_rec, cfg_m = evaluate("configured", {}, "full")
    if winner_changes:
        win_rec, win_m = evaluate("winner", winner_changes, "full")
    else:
        win_rec, win_m = cfg_rec, cfg_m
    if cfg_m.get("U", -1) < 0:
        row("A11", "error", "configured_layout_fails",
            f"Step 3 cannot run the configured guide layout on the sample: {cfg_m.get('error')}")
        return _decide(record, allow_small, on_mismatch, started)
    record["configured"] = cfg_rec
    record["winner"] = win_rec
    record["winner_changes"] = winner_changes
    loss, loss_u, loss_e = loss_of(cfg_m, win_m) if winner_changes else (0.0, 0.0, 0.0)
    rec_u = int(round(max(0.0, win_m["U"] - cfg_m["U"]) * len(reads)))
    rec_e = int(round(max(0.0, win_m["E"] - cfg_m["E"]) * len(reads)))
    record.update(loss=round(loss, 6), loss_U=round(loss_u, 6), loss_E=round(loss_e, 6),
                  recovered_reads=rec_u, recovered_exact=rec_e)
    winner_better = bool(winner_changes) and loss > 0
    record["winner_better"] = winner_better
    record["winner_passes_a10"] = bool(winner_changes) and a10_passes(winner_changes)
    # reads with the TSO, read length
    tso_cfg = str(gs["fixed_seq_1"]).upper()
    ends_cfg = tso_ends(S3, reads, tso_cfg, int(gs.get("tso_max_edit_dist", 3)))
    n_tso_cfg = sum(e >= 0 for e in ends_cfg)
    win_cfg, win_ref = changes_apply(cfg, ref_df, winner_changes)
    tso_win = str(win_cfg["grna_structure"]["fixed_seq_1"]).upper()
    if tso_win != tso_cfg:
        ends_win = tso_ends(S3, reads, tso_win, int(win_cfg["grna_structure"].get("tso_max_edit_dist", 3)))
    else:
        ends_win = ends_cfg
    n_tso = max(n_tso_cfg, sum(e >= 0 for e in ends_win))
    record["reads_with_tso"] = {"configured": n_tso_cfg, "winner": sum(e >= 0 for e in ends_win)}
    ib = _ibar_length(gs)
    short = _short_read(gs)
    lengths = _lengths(gs)
    end_counts = Counter(e for e in ends_cfg if e >= 0)
    modal_end = min(end_counts.items(), key=lambda kv: (-kv[1], kv[0]))[0] if end_counts else None
    need = None
    long_enough = 0.0
    if modal_end is not None:
        need = modal_end + 1 if short else modal_end + min(lengths) + len(str(gs["fixed_seq_2"])) + ib
        long_enough = sum(len(r) >= need for r in reads) / len(reads)
    record["read_length"] = {"needed": need, "share_long_enough": round(long_enough, 4),
                             "modal_tso_end": modal_end}
    # decision rows
    if n_tso < p["min_tso_reads"]:
        row("A11", "insufficient", "few_tso_reads",
            f"only {n_tso} of {len(reads)} sampled reads carry the TSO (grna_structure.fixed_seq_1); "
            f"{p['min_tso_reads']} are needed to judge the guide layout; add reads or set "
            "auto_detect.allow_small_input: true")
        return _decide(record, allow_small, on_mismatch, started)

    def long_enough_share(c):
        g = c["grna_structure"]
        e = Counter(x for x in tso_ends(S3, reads[:20000], str(g["fixed_seq_1"]).upper(),
                                        int(g.get("tso_max_edit_dist", 3))) if x >= 0)
        if not e:
            return 0.0
        mode_end = min(e.items(), key=lambda kv: (-kv[1], kv[0]))[0]
        nd = mode_end + 1 if _short_read(g) else \
            mode_end + min(_lengths(g)) + len(str(g["fixed_seq_2"])) + _ibar_length(g)
        return sum(len(r) >= nd for r in reads) / len(reads)

    too_short = long_enough < p["read_length_share"]
    repaired = False
    if too_short and winner_changes and LENGTH_KEYS & set(winner_changes):
        repaired = long_enough_share(win_cfg) >= p["read_length_share"]
    record["read_length"]["winner_repairs_needed_length"] = repaired
    what = "reference spacer" + (" and reference iBAR" if ib > 0 and not short else "")
    measures = (f"Step 3 with the configured guide layout yields a usable read ({what}) for "
                f"{_pct(cfg_m['U'])} and an exact one for {_pct(cfg_m['E'])} of the {len(reads):,} sampled reads "
                f"(head and window); with the measured layout it yields {_pct(win_m['U'])} usable "
                f"({rec_u:,} reads more) and {_pct(win_m['E'])} exact ({rec_e:,} more): loss {_pct(loss)} "
                f"(usable {_pct(loss_u)}, exact {_pct(loss_e)}; the smaller decides)")
    if winner_changes and (win_m.get("partner_usable") or 0):
        measures += (f"; {win_m['partner_usable']:,} reads that the measured layout assigns to the nested "
                     f"partner of their configured guide are not counted")
    keys_text = ", ".join(f"grna_structure.{k}" for k in sorted(k for k in winner_changes if k != "reference"))
    if "reference" in winner_changes:
        keys_text = ", ".join(filter(None, [keys_text, "paths.grna_reference"]))
    status, reason = decide_loss(loss, rec_u, rec_e, p["stop_loss"], too_short=too_short and not repaired,
                                 params=p)
    loss_fields = dict(loss=round(loss, 6), loss_U=round(loss_u, 6), loss_E=round(loss_e, 6),
                       U_configured=round(cfg_m["U"], 6), E_configured=round(cfg_m["E"], 6),
                       U_winner=round(win_m["U"], 6), E_winner=round(win_m["E"], 6),
                       recovered_reads=rec_u, recovered_exact=rec_e)
    if reason == "measured_loss_short_reads":
        row("A11", status, reason, f"{keys_text}: " + measures + ". The reads are too short for the configured "
            "layout (A12); the measured layout fits more of them but is not a remedy", **loss_fields)
    elif status == "error":
        row("A11", status, reason, f"{keys_text}: " + measures + f". {stop_level_phrase(p['stop_loss'])} (stop "
            f"level auto_detect.{STOP_LOSS_KEY} {p['stop_loss']:.2f}). Apply the measured layout (remedy), then run "
            "again", **loss_fields)
    elif status == "warn":
        row("A11", status, reason, f"{keys_text}: " + measures + f". Below the stop level auto_detect."
            f"{STOP_LOSS_KEY} {p['stop_loss']:.2f}, so Step 3 runs; the measured layout (remedy) would recover "
            "them", **loss_fields)
    else:
        text = (f"Step 3 with the configured layout: {_pct(cfg_m['U'])} usable, {_pct(cfg_m['E'])} exact; no "
                f"measured layout recovers 1 % more on both measures")
        if winner_changes:
            text += f" (best measured layout {_pct(win_m['U'])} usable, {_pct(win_m['E'])} exact)"
        row("A11", "ok", "", text, **loss_fields)
    # A12 read length
    if too_short and not repaired:
        hist = ", ".join(f"{L} nt {c / len(reads):.1%}" for L, c in Counter(len(r) for r in reads).most_common(4))
        if set(ref["positions"]) <= {"1"}:
            hint = ("check the sequencing read length or set grna_structure.ibar_length: 0 with "
                    "grna_structure.single_guide_mode: true for short-read mode")
        else:
            # Short-read mode is single-guide; with this dual-guide reference A10 would stop it.
            hint = ("check the sequencing read length (short-read mode, grna_structure.ibar_length: 0 with "
                    "single_guide_mode: true, needs a single-guide reference; paths.grna_reference is dual-guide)")
        row("A12", "error", "reads_too_short",
            f"only {long_enough:.1%} of the sampled reads are long enough for the configured layout: Step 3 needs "
            f"{need} nt (TSO end at {modal_end} + shortest spacer {min(lengths)} + stem {len(str(gs['fixed_seq_2']))} "
            f"+ iBAR {ib}); read lengths: {hist}. No config change recovers them; " + hint,
            share=round(long_enough, 4), needed=need)
    elif too_short:
        row("A12", "ok", "repaired_by_winner", f"only {long_enough:.1%} of the reads reach the {need} nt the "
            f"configured layout needs; the measured layout of A11 changes the keys that set this length and fits "
            f"the reads", share=round(long_enough, 4), needed=need)
    else:
        row("A12", "ok", "", f"{long_enough:.1%} of the reads reach the {need} nt the configured layout needs",
            share=round(long_enough, 4), needed=need)
    # A14 reference foreign / completeness (extracted spacers of the winner)
    spacers = win_m.get("_spacers", Counter())
    extracted_spacers = sum(spacers.values())
    ref_spacers_now = reference_summary(win_ref)["spacers"]
    in_ref = win_m.get("matched_d1", 0)
    top = spacers.most_common(p["completeness_top"])
    top_reads = sum(c for _, c in top)
    top_share = (sum(c for s, c in top if s in ref_spacers_now) / top_reads) if top_reads else 0.0
    record["reference"] = {"extracted_spacers": extracted_spacers,
                           "share_in_reference": round(in_ref / extracted_spacers, 4) if extracted_spacers else None,
                           "top_segments": len(top), "top_share_in_reference": round(top_share, 4),
                           "commonest_not_in_reference": [[s, c] for s, c in top if s not in ref_spacers_now][:5]}
    commonest_other = ", ".join(f"{s} ({c})" for s, c in record["reference"]["commonest_not_in_reference"])
    if extracted_spacers >= p["min_recovered"] and in_ref / extracted_spacers < p["foreign_share"]:
        row("A14", "error", "foreign_reference",
            f"of the {extracted_spacers:,} spacers Step 3 extracts under the best layout, "
            f"{in_ref / extracted_spacers:.2%} are matched by Step 3 to a spacer of paths.grna_reference within "
            f"distance 1 (needed {p['foreign_share']:.0%}): paths.grna_reference is not the reference of this "
            f"library; give the reference of this library. Commonest extracted spacers: "
            + ", ".join(f"{s} ({c})" for s, c in top[:5]), share=round(in_ref / extracted_spacers, 4))
    elif top and top_share < p["completeness_warn"]:
        row("A14", "warn", "incomplete_reference",
            f"{top_share:.0%} of the reads of the {len(top)} commonest extracted spacers carry reference spacers "
            f"(below one half): paths.grna_reference is incomplete or of a related library. Commonest others: "
            + commonest_other, share=round(top_share, 4))
    else:
        row("A14", "ok", "", f"{top_share:.0%} of the reads of the {len(top)} commonest extracted spacers carry "
            "reference spacers", share=round(top_share, 4))
    # A13 second scaffold that no measured layout uses
    sub_ends = tso_ends(S3, sub, tso_win, int(win_cfg["grna_structure"].get("tso_max_edit_dist", 3)))
    scaffold = second_scaffold(sub, win_cfg, ref, record.get("proposer", {}).get("elements", []), sub_ends, p)
    record["second_scaffold"] = scaffold
    if scaffold and scaffold["share"] >= p["second_scaffold_share"]:
        if scaffold["reference_spacer_share"] >= 0.5:
            text = ("this is a dual-guide library (its spacers are reference spacers at either position): check "
                    "grna_structure.single_guide_mode and grna_structure.fixed_seq_3")
        else:
            text = ("a second scaffold whose spacers are not in the reference: another library mixed in, or a "
                    "dual-guide library with a single-guide reference (check paths.grna_reference)")
        row("A13", "error", "second_scaffold",
            f"{scaffold['share']:.1%} of the reads with the TSO carry a second stem {scaffold['stem']} at Step 3's "
            f"offsets (spacer lengths {scaffold['lengths']}), which no measured layout uses: {text}. "
            f"{scaffold['reference_spacer_share']:.0%} of the spacers before it are reference spacers",
            share=scaffold["share"])
    else:
        row("A13", "ok", "", "no second scaffold sequence that the layout leaves unused",
            share=(scaffold or {}).get("share", 0.0))
    # A11 nothing usable under any measured layout (a stop without a remedy)
    no_other_stop = not any(r["status"] == "error" for r in record["rows"] if r["id"] in ("A12", "A13", "A14"))
    best_u = max(cfg_m["U"], win_m["U"])
    if no_other_stop and best_u * len(reads) < p["nothing_usable_share"] * n_tso:
        row("A11", "error", "nothing_usable",
            f"of the {n_tso:,} sampled reads with the TSO, fewer than {p['nothing_usable_share']:.0%} yield a "
            f"usable read under the configured layout ({_pct(cfg_m['U'])} of all reads) or any measured layout; "
            f"no config change recovers them (check grna_structure and paths.grna_reference). Commonest extracted "
            f"spacers not in the reference: " + commonest_other)
    elif cfg_m["U"] * len(reads) < p["low_usable_share"] * n_tso and \
            not any(r["status"] == "error" for r in record["rows"]):
        row("A11", "warn", "low_usable_unexplained",
            f"only {cfg_m['U']:.1%} of the sampled reads ({n_tso:,} carry the TSO) yield a usable read and no "
            f"measured layout recovers them; commonest extracted spacers not in the reference: " + commonest_other)
    # A15 iBARs
    if ib > 0 and not short and win_m.get("matched"):
        share = win_m["usable"] / win_m["matched"]
        record["ibar_match"] = {"reads_with_reference_spacer": win_m["matched"],
                                "with_reference_ibar": win_m["usable"], "share": round(share, 4)}
        if share < p["ibar_match_warn"]:
            row("A15", "warn", "ibar_not_in_reference",
                f"of the reads with a reference spacer, {share:.1%} carry an iBAR of paths.grna_reference (within "
                f"grna_matching.max_lev_dist_ibar) and no measured layout or reading of the iBAR column recovers "
                f"more: the ibar_seq column does not hold this library's iBARs", share=round(share, 4))
    if ib > 0 and not short and win_m.get("with_ibar"):
        assigned = win_m.get("_assigned", Counter())
        per_guide = ref["ibars_per_guide"]
        total_ibars = max(len(ref["ibars"]), 1)
        chance = sum(c * per_guide.get(g, 0) for g, c in assigned.items()) / max(sum(assigned.values()), 1) \
            / total_ibars
        own = win_m["own_ibar"] / win_m["with_ibar"]
        record["pairing"] = {"own_share": round(own, 4), "chance": round(chance, 6)}
        if own < p["pairing_ratio"] * chance:
            row("A15", "warn", "pairing_at_chance",
                f"{own:.1%} of the usable reads carry an iBAR of their own guide, chance {chance:.1%}: the iBAR "
                f"column is assigned to other guides, or the library is fully recombined (information only; the "
                f"spacer decides)", share=round(own, 4))
        else:
            row("A15", "ok", "", f"{own:.1%} of the usable reads carry an iBAR of their own guide "
                f"(chance {chance:.2%})", share=round(own, 4))
    _compose_remedy(record, cfg, winner_changes, a, winner_better)
    return _decide(record, allow_small, on_mismatch, started)


def _compose_remedy(record: dict, cfg: Mapping, winner_changes: Mapping, a: Mapping, winner_better: bool) -> None:
    """One remedy per record: a foreign reference supersedes every reference-dependent row;
    otherwise exactly the measured winner, printed only when it is better than the configured
    layout on the full sample and A11 reports a measured loss or A10 errs."""
    rows = record["rows"]
    if any(r["id"] == "A14" and r["status"] == "error" for r in rows):
        for r in rows:
            if r["id"] in ("A10", "A11", "A13", "A15") and r["status"] in ("error", "warn") \
                    and r.get("reason") not in ("reference_unreadable", "config_key"):
                r["superseded_by"] = "A14 foreign_reference"
                r["status_before"] = r["status"]
                r["status"] = "superseded"
        record["remedy_changes"] = {}
        record["remedy"] = ["paths.grna_reference: give the reference of this library"]
        record["remedy_text"] = record["remedy"][0]
        return
    finding = any(r["id"] == "A11" and r["status"] in ("error", "warn") and r.get("reason") == "measured_loss"
                  for r in rows)
    changes: dict = {}
    if winner_better and (finding or a["status"] == "error"):
        changes = dict(winner_changes)
    changes = effective_changes(cfg, changes)
    record["remedy_changes"] = changes
    record["remedy"] = config_lines(cfg, changes)
    record["remedy_text"] = remedy_text(cfg, changes)
    if a["status"] == "error" and not changes:
        r10 = next(r for r in rows if r["id"] == "A10")
        ref = record.get("reference") or {}
        win, conf = record.get("winner") or {}, record.get("configured") or {}
        if winner_changes and record.get("winner_passes_a10") and not winner_better:
            r10["message"] += (
                f". The best measured layout that passes this check ({remedy_text(cfg, winner_changes)}) does not "
                f"raise both measures on the sample (usable {_pct(conf.get('U', 0))} -> {_pct(win.get('U', 0))}, "
                f"exact {_pct(conf.get('E', 0))} -> {_pct(win.get('E', 0))}), so it is not printed as a remedy")
        else:
            r10["message"] += ". No measured layout both passes this check and recovers reads, so no config lines " \
                              "are printed"
        top_share = ref.get("top_share_in_reference") or 0
        r10["message"] += (
            f". Reference statistics: of the {ref.get('extracted_spacers', 0):,} spacers Step 3 extracts, "
            f"{(ref.get('share_in_reference') or 0):.1%} are within distance 1 of a spacer of paths.grna_reference; "
            f"{top_share:.0%} of the reads of the {ref.get('top_segments', 0)} commonest extracted spacers carry "
            f"reference spacers")
        if top_share >= CONSTANTS["completeness_warn"]:
            # The A14 statistics show the reference fits the reads; the keys named above are what contradicts it.
            r10["message"] += (". The commonest extracted spacers are reference spacers, so these statistics do not "
                               "point to another library's reference: correct the keys named above, or the column "
                               "of paths.grna_reference they are compared with")
        else:
            r10["message"] += ". Check paths.grna_reference (is it the reference of this library?) and the keys " \
                              "named above"
        r10["no_remedy"] = True


def _decide(record: dict, allow_small: bool, on_mismatch: str, started: float) -> dict:
    """Overall status: error when a row is error or insufficient (insufficient: unless
    allow_small_input), else warn when a row warns, else ok; on_mismatch: warn turns a
    blocking result into a warning and records ``overridden``."""
    statuses = [r["status"] for r in record["rows"]]
    blocking = [r for r in record["rows"] if r["status"] == "error"
                or (r["status"] == "insufficient" and not allow_small)]
    if blocking:
        record["status"] = "error" if any(r["status"] == "error" for r in blocking) else "insufficient"
        record["reason"] = ",".join(r["reason"] for r in blocking)
    elif "warn" in statuses or "insufficient" in statuses:
        record["status"] = "warn"
        record["reason"] = ",".join(r["reason"] for r in record["rows"] if r["status"] in ("warn", "insufficient"))
    elif statuses and all(s in ("skipped", "not_checked") for s in statuses):
        record["status"] = statuses[0]
        record["reason"] = record["rows"][0]["reason"]
    else:
        record["status"] = "ok"
        record["reason"] = ""
    record["overridden"] = None
    if on_mismatch == "warn" and record["status"] in ("error", "insufficient"):
        record["overridden"] = record["status"]
        record["status"] = "warn"
    prefix = f"[guide layout {{}}] {record['library']}: " if record.get("library") else "[guide layout {}] "
    record["messages"] = [prefix.format(r["id"]) + f"{r['status']}: {r['message']}" for r in record["rows"]
                          if r["status"] in ("error", "warn", "insufficient", "skipped", "not_checked",
                                             "superseded")]
    if record.get("remedy") and (record["status"] in ("error", "warn", "insufficient") or record["overridden"]):
        record["messages"].append(REMEDY_HEADER + "\n    " + "\n    ".join(record["remedy"]))
    for item in record.get("info", []):
        record["messages"].append(prefix.format("A11") + item["message"])
    for item in record.get("validation", []) or []:
        record["messages"].append("[config validation] warning: " + item["message"])
    return _finish(record, started)


def _finish(record: dict, started: float) -> dict:
    record["seconds"] = round(time.time() - started, 3)
    record["params"] = {k: v for k, v in CONSTANTS.items()}
    if "stop_loss" in record:
        record["params"]["stop_loss"] = record["stop_loss"]
    return record


def text(record: Mapping) -> str:
    """The record as printed lines."""
    lines = [f"guide layout: {record['status']}" + (f" ({record['reason']})" if record.get("reason") else "")
             + (f", overridden from {record['overridden']} by auto_detect.on_mismatch: warn"
                if record.get("overridden") else "")]
    lines.extend(record.get("messages", []))
    return "\n".join(lines)


# --------------------------------------------------------------------------
# Records for Step 2 statistics and Step 5
# --------------------------------------------------------------------------

MEASURE_FIELDS = ("n", "sample_reads", "usable", "exact", "usable_share", "exact_share", "usable_counted",
                  "exact_counted", "partner_usable", "partner_exact", "U", "E", "work_capped")


def stats_record(record: Mapping | None) -> dict | None:
    """The compact record written to the Step 2 statistics (``layout_detection.guide_layout``)."""
    if not record:
        return None
    out = {key: record.get(key) for key in ("version", "step3_sha256", "library", "source", "status", "reason",
                                            "overridden", "stop_loss", "loss", "loss_U", "loss_E",
                                            "recovered_reads", "recovered_exact", "winner_changes",
                                            "winner_better", "remedy", "nested_pairs", "evaluations", "seconds")
           if key in record}
    for side in ("configured", "winner"):
        if isinstance(record.get(side), Mapping):
            out[side] = {k: record[side].get(k) for k in MEASURE_FIELDS if k in record[side]}
    out["rows"] = [{k: r.get(k) for k in ("id", "status", "reason", "message", "status_before") if k in r}
                   for r in record.get("rows", [])]
    out["validation"] = [v.get("message") for v in record.get("validation", []) or []]
    out["info"] = [i.get("message") for i in record.get("info", []) or []]
    return json.loads(json.dumps(out, default=str))


UNS_COLUMNS = ("library", "source", "status", "reason", "overridden", "loss", "loss_U", "loss_E",
               "recovered_reads", "recovered_exact", "usable_configured", "exact_configured",
               "usable_winner", "exact_winner", "remedy", "record_json")


def uns_row(library: str, record: Mapping | None, *, source: str) -> dict:
    """One row of ``uns['guide_layout_detection']`` (Step 5)."""
    record = record or {}
    nan = float("nan")

    def number(value):
        return float(value) if isinstance(value, (int, float)) and not isinstance(value, bool) else nan

    status = record.get("status") or ("not_checked" if source == SOURCE_STEP1C else "absent")
    return {
        "library": str(library), "source": str(source), "status": str(status),
        "reason": str(record.get("reason") or ("step1c" if source == SOURCE_STEP1C and not record else "")),
        "overridden": str(record.get("overridden") or ""),
        "loss": number(record.get("loss")), "loss_U": number(record.get("loss_U")),
        "loss_E": number(record.get("loss_E")),
        "recovered_reads": number(record.get("recovered_reads")),
        "recovered_exact": number(record.get("recovered_exact")),
        "usable_configured": number((record.get("configured") or {}).get("U")),
        "exact_configured": number((record.get("configured") or {}).get("E")),
        "usable_winner": number((record.get("winner") or {}).get("U")),
        "exact_winner": number((record.get("winner") or {}).get("E")),
        "remedy": "\n".join(record.get("remedy") or []),
        "record_json": json.dumps(record, sort_keys=True, default=str) if record else "{}",
    }
