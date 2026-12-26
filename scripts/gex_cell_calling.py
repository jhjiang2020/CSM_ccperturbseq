"""Cell calling for the native GEX arm: one transcript-count threshold per sample.

Implements `.agents/dev/native_gex_v3/DESIGN.md` sections 7.5 and 15 and
`cell_calling/BARCODE_TO_CELL_DESIGN.md` (B2C) sections 3.2-3.4. The rule is
the knee of the smoothed log-log rank curve: barcodes are ranked by transcript
count, the curve log10(count) against log10(rank) is resampled, smoothed and
differentiated, and the steepest point inside a search window gives the
threshold. Every barcode whose count is at least the rounded threshold is a
cell. There is no ambient model and no second pass.

Besides the call the module provides the rank bounds of a sample
(`sample_bounds`; the bound comes from the declared loaded cells or from one
of two explicit cell_calling keys, never from a kit), the loading record and
its checks (`loading_summary`, `config_loading_check`,
`called_over_loaded_check`, `post_run_loading_checks`) and two comparison
rules that are reported, never used (`inflection_rule`,
`order_of_magnitude_rule`).

The module is pure: numpy only, no configuration, no barcode layout and no
file access. `gex_run_context.GexRunContext.call_cells` turns configuration
into numbers with `sample_bounds` and passes the sample's counts to
`call_cells`.

Numerical conventions (they are what makes the result reproducible, and they
are pinned by `tests/test_gex_cell_calling.py` against the four pilot
sublibraries):

* ranks are 1-based over the counts sorted in descending order;
* the curve is resampled by linear interpolation at `CURVE_STEPS` points
  evenly spaced in log10(rank), from rank 1 to the last rank;
* smoothing is a centred rolling mean truncated at both ends;
* the slope is a finite difference of the smoothed curve that is not divided
  by the step and whose window is one point longer on the right;
* every rounding is Python `round()` (round half to even);
* the knee is the first maximum of the edge-weighted slope.
"""
from __future__ import annotations

import math
import numbers
from dataclasses import dataclass, replace
from fractions import Fraction
from typing import Any, Mapping, Sequence

import numpy as np


# Curve analysis constants. They are fixed: the names in the right-hand
# comments are the recipe keys under which they are reported.
CURVE_STEPS = 1000                  # cv_steps
SMOOTH_WINDOW_FRACTION = 0.02       # cv_smooth_win
SLOPE_WINDOW_FRACTION = 0.02        # cv_slope_win
EDGE_PENALTY_X = 0.5                # edge_pen_x: central share of the window left unpenalised
EDGE_PENALTY_Y = 0.25               # edge_pen_y: penalty at both window ends
COUNT_SCALE_FACTOR = 1              # cnt_scale_fac

# Bounds arithmetic (DESIGN.md sections 7.5 and 15.4).
EXPECTED_CELLS_FOLD = 3
BASE_MIN_CELLS = 10
HARD_MIN_CELLS = 5

# Source of a sample's rank bound (DESIGN.md section 15.6, `cell_bound_source`).
BOUND_SOURCE_LOADED = "loaded_cells"
BOUND_SOURCE_EXPECTED = "expected_cells"
BOUND_SOURCE_MAX = "max_cells"
BOUND_SOURCE_NONE = "none"

# Pin rule (B2C section 3.2): relative change of the called-cell count when the
# rank bound is doubled. Defaults of auto_detect.cell_bound_change_warn and
# auto_detect.cell_bound_change_error.
CELL_BOUND_CHANGE_WARN = 0.06
CELL_BOUND_CHANGE_ERROR = 0.12

# Knee ambiguity (DESIGN 18.5 item 6; warning only, provisional): every local
# maximum of the edge-weighted slope within KNEE_MAXIMA_WITHIN (relative) of the
# best is recorded with the cell number it would give; a warning is raised when
# one of them differs from the chosen cell number by more than KNEE_AMBIGUITY_WARN
# (relative). The call itself is unchanged.
KNEE_MAXIMA_WITHIN = 0.01
KNEE_AMBIGUITY_WARN = 0.25

# Check statuses (the values of barcode_detect.CheckResult.status).
STATUS_OK = "ok"
STATUS_WARN = "warn"
STATUS_ERROR = "error"
# A check that was not evaluated (its inputs are absent); the message says why.
STATUS_SKIPPED = "skipped"

# Loading checks (DESIGN.md section 15.7). Defaults of
# auto_detect.min_combinations_per_loaded_cell and
# auto_detect.called_over_loaded_range.
MIN_COMBINATIONS_PER_LOADED_CELL = 5.0
CALLED_OVER_LOADED_RANGE = (0.10, 0.90)
# Below this occupancy the doublet fraction is lambda / 2 (planner formula).
SMALL_OCCUPANCY = 1e-6

# Comparison rules (B2C section 3.3).
RULE_INFLECTION = "inflection"
RULE_ORDER_OF_MAGNITUDE = "order_of_magnitude"
INFLECTION_MIN_TOTAL = 100          # keep unique totals strictly above this
INFLECTION_MIN_RANK = 50            # ... whose (average) rank is strictly above this
INFLECTION_ARC_LENGTH = 1.0         # window length along the log-log curve
INFLECTION_MAX_GRADIENT = -1.0      # a stopping window is steeper than this
ORDER_OF_MAGNITUDE_PERCENT = 1      # rank = 1 % of the loaded cells of the sample
ORDER_OF_MAGNITUDE_FOLD = 10        # threshold = count at that rank / 10

UPPER_BOUND_RANK = "rank"                 # max_cells closed the search window
UPPER_BOUND_COUNT = "count"               # min_count closed the search window
UPPER_BOUND_CURVE_END = "curve_end"       # neither bound lies inside the curve
UPPER_BOUND_GIVEN = "given_threshold"     # no search: the threshold was supplied

CELL_CALL_KNEE = "native_knee"
CELL_CALL_GIVEN = "given_umi_threshold"

# Keys a caller may pass in `recipe`. The first four replace the keyword
# argument of the same meaning; the others are accepted only with the fixed
# value shown, so that a recipe read from an older `tscp_cutoff_calc.csv` can
# be replayed and a recipe this module cannot honour is refused.
RECIPE_ARGUMENT_KEYS = ("min_cnt", "min_cells", "max_cells", "min_cell_auc")
RECIPE_FIXED_VALUES: Mapping[str, float] = {
    "cv_steps": CURVE_STEPS,
    "cv_smooth_win": SMOOTH_WINDOW_FRACTION,
    "cv_slope_win": SLOPE_WINDOW_FRACTION,
    "edge_pen_x": EDGE_PENALTY_X,
    "edge_pen_y": EDGE_PENALTY_Y,
    "cnt_scale_fac": COUNT_SCALE_FACTOR,
    "use_cells": 0,
    "use_cnt": 0,
}
RECIPE_KEYS = RECIPE_ARGUMENT_KEYS + tuple(RECIPE_FIXED_VALUES)


@dataclass(frozen=True)
class CellCall:
    """Result of one cell call.

    ok                  False when no threshold could be determined; `problem`
                        then says why and `threshold`, `threshold_raw`,
                        `n_cells` are None.
    threshold           Integer transcript-count cutoff; cells have
                        count >= threshold.
    threshold_raw       Knee value before the `min_count` floor and rounding
                        (None when the threshold was given).
    n_cells             Number of barcodes with count >= threshold.
    window              Search window in rank units, (lower, upper); None when
                        no search was made.
    upper_bound_source  One of the UPPER_BOUND_* constants; None when the call
                        failed before the window was built.
    pinned_at_bound     True when the rank bound closed the window and doubling
                        `max_cells` moves the called-cell count by more than
                        the error level (B2C section 3.2).
    problem             Empty string on success.
    recipe              JSON-serialisable record of the inputs, the results,
                        index diagnostics (`diagnostics`) and, when a rank
                        bound was given, the doubled call (`pin_check`).
    bound_change        Relative change |n(2 max_cells) - n| / n of the
                        called-cell count when the rank bound is doubled;
                        recorded for every successful knee call with a rank
                        bound, None otherwise.
    bound_change_status "ok", "warn" (above the warning level) or "error"
                        (above the error level); None when not evaluated.
    """

    ok: bool
    threshold: int | None
    threshold_raw: float | None
    n_cells: int | None
    window: tuple[float, float] | None
    upper_bound_source: str | None
    pinned_at_bound: bool
    problem: str
    recipe: dict[str, Any]
    bound_change: float | None = None
    bound_change_status: str | None = None


@dataclass(frozen=True)
class CellBounds:
    """Rank bounds of one sample, as produced by `sample_bounds`.

    max_cells_source     the BOUND_SOURCE_* value that set `max_cells`
                         ("loaded_cells", "expected_cells", "max_cells" or
                         "none").
    scale_factor         f applied to the bound and to `min_cells`.
    loaded_cells         L of the sublibrary when declared, else None.
    loaded_fraction      f of the loaded cells: sample Round-1 wells over the
                         union of all samples' Round-1 wells (None without L).
    loaded_cells_sample  L * loaded_fraction, unrounded (None without L).
    """

    min_cells: int
    max_cells: int | None
    scale_factor: float
    unscaled_max_cells: int | None
    max_cells_source: str
    loaded_cells: int | None = None
    loaded_fraction: float | None = None
    loaded_cells_sample: float | None = None


@dataclass(frozen=True)
class _Settings:
    min_count: int
    min_cells: int
    max_cells: int | None
    auc_min: float


@dataclass(frozen=True)
class _Search:
    """Outcome of one window search on a prepared count vector."""

    problem: str
    threshold: int | None = None
    threshold_raw: float | None = None
    n_cells: int | None = None
    n_cells_raw: int | None = None
    window: tuple[float, float] | None = None
    upper_bound_source: str | None = None
    diagnostics: dict[str, Any] | None = None


def _well_fraction(sample_wells: Any, denominator: Any, denominator_name: str) -> Fraction:
    """`sample_wells / denominator` as an exact fraction; both positive integers,
    the first not larger. Callers round products of it exactly and convert to
    float only for the record."""
    wells = _integer("sample Round-1 well count", sample_wells, minimum=1)
    total = _integer(denominator_name, denominator, minimum=1)
    if wells > total:
        raise ValueError(
            f"the sample has {wells} Round-1 wells but the {denominator_name} is "
            f"{total}; it must cover every well of the sample"
        )
    return Fraction(wells, total)


def sample_bounds(
    *,
    expected_cells: float | None = None,
    max_cells: int | None = None,
    loaded_cells: int | None = None,
    sample_wells: int | None = None,
    round1_wells: int | None = None,
    all_sample_wells: int | None = None,
    scale_by_sample_wells: bool = True,
) -> CellBounds:
    """Turn the configured cell-calling numbers into one sample's rank bounds.

    loaded_cells     L, the cells loaded into the sublibrary's sample wells
                     (`libraries[].loaded_cells` or
                     `cell_calling.loaded_cells_per_sublibrary`).
    expected_cells   value of `cell_calling.expected_cells_per_sublibrary`;
                     gives `max_cells = round(3 * expected_cells)`. It never
                     selects the rank of the threshold.
    max_cells        value of `cell_calling.max_cells_per_sublibrary`.
    sample_wells     number of Round-1 wells of the sample.
    round1_wells     the Round-1 denominator D of the layout
                     (`layout.round1_denominator()`), for the expected-cells
                     and max-cells sources.
    all_sample_wells number of Round-1 wells in the union of all samples
                     (`len(layout.allowed_round1_winds())`), for loaded cells.

    Exactly one source sets the bound (DESIGN.md section 15.3).
    `expected_cells` and `max_cells` together are an error. Loaded cells set
    the bound when neither of the other two is given: `f = sample_wells /
    all_sample_wells` (declared wells; excluded wells are in neither),
    `max_cells = round(L * f)` and `min_cells = max(round(10 * f), 5)`; this f
    is always applied, because the bound is the physical number of cells in
    the sample. Given together with another source, loaded cells are recorded
    (`loaded_cells_sample = L * f`) but do not set the bound. The other two
    sources keep the section 7.5 rule: with scaling `f = sample_wells /
    round1_wells`, without it `f = 1`. With no source `max_cells` is None (no
    rank bound); whether that is allowed is the caller's decision.
    """
    if expected_cells is not None and max_cells is not None:
        raise ValueError(
            "cell_calling.expected_cells_per_sublibrary and "
            "cell_calling.max_cells_per_sublibrary are both set; keep exactly one "
            "(expected cells is multiplied by "
            f"{EXPECTED_CELLS_FOLD} to give the same bound)"
        )

    loaded: int | None = None
    loaded_fraction: Fraction | None = None
    if loaded_cells is not None:
        loaded = _integer("libraries[].loaded_cells (or "
                          "cell_calling.loaded_cells_per_sublibrary)", loaded_cells, minimum=1)
        if sample_wells is None or all_sample_wells is None:
            raise ValueError(
                "loaded cells are declared, so the number of Round-1 wells of the sample "
                "and of the union of all samples' Round-1 wells are both required"
            )
        loaded_fraction = _well_fraction(
            sample_wells, all_sample_wells, "union of all samples' Round-1 wells")

    if expected_cells is not None:
        if (isinstance(expected_cells, bool) or not isinstance(expected_cells, numbers.Real)
                or not math.isfinite(expected_cells) or expected_cells <= 0):
            raise ValueError(
                "cell_calling.expected_cells_per_sublibrary must be a positive number, "
                f"got {expected_cells!r}"
            )
        unscaled: int | None = round(EXPECTED_CELLS_FOLD * expected_cells)
        source = BOUND_SOURCE_EXPECTED
    elif max_cells is not None:
        unscaled = _integer("cell_calling.max_cells_per_sublibrary", max_cells, minimum=1)
        source = BOUND_SOURCE_MAX
    elif loaded is not None:
        unscaled = loaded
        source = BOUND_SOURCE_LOADED
    else:
        unscaled = None
        source = BOUND_SOURCE_NONE

    if source == BOUND_SOURCE_LOADED:
        factor = loaded_fraction
    elif scale_by_sample_wells:
        if sample_wells is None or round1_wells is None:
            raise ValueError(
                "cell_calling.scale_by_sample_wells is true, so the number of Round-1 "
                "wells of the sample and the Round-1 denominator are both required"
            )
        factor = _well_fraction(sample_wells, round1_wells, "Round-1 denominator")
    else:
        factor = Fraction(1)

    # Exact arithmetic: round(L * wells / total) is decided on the exact ratio,
    # so a tie or a value next to .5 cannot be moved by float rounding.
    min_cells = max(round(BASE_MIN_CELLS * factor), HARD_MIN_CELLS)
    scaled = None if unscaled is None else round(unscaled * factor)
    if scaled is not None and scaled < 1:
        raise ValueError(
            f"the rank bound of this sample is {scaled} after scaling {unscaled} by "
            f"{float(factor):.6g}; raise libraries[].loaded_cells, "
            "cell_calling.expected_cells_per_sublibrary or "
            "cell_calling.max_cells_per_sublibrary"
        )
    return CellBounds(
        min_cells=min_cells,
        max_cells=scaled,
        scale_factor=float(factor),
        unscaled_max_cells=unscaled,
        max_cells_source=source,
        loaded_cells=loaded,
        loaded_fraction=None if loaded_fraction is None else float(loaded_fraction),
        loaded_cells_sample=None if loaded is None else float(loaded * loaded_fraction),
    )


def call_cells(
    tscp_counts: Any,
    *,
    max_cells: int | None,
    min_cells: int = 10,
    min_count: int = 30,
    auc_min: float = 0.5,
    given_threshold: int | None = None,
    recipe: Mapping[str, Any] | None = None,
    bound_change_warn: float = CELL_BOUND_CHANGE_WARN,
    bound_change_error: float = CELL_BOUND_CHANGE_ERROR,
) -> CellCall:
    """Call cells for one sample of one sublibrary.

    tscp_counts      transcript counts of the sample's barcodes (any shape;
                     entries that are not positive are ignored).
    max_cells        upper rank bound of the search window; None for no rank
                     bound.
    min_cells        lower rank bound of the search window; the barcode at this
                     rank must reach `min_count` or the call fails.
    min_count        lower count bound of the search window and floor of the
                     threshold.
    auc_min          further lower rank bound: the search starts no earlier
                     than the point where this share of the area under the
                     smoothed log-log curve has been passed.
    given_threshold  hard override: no curve analysis, no floor, no pin rule.
    recipe           optional values under the keys of RECIPE_KEYS. `min_cnt`,
                     `min_cells`, `max_cells` and `min_cell_auc` replace the
                     keyword arguments `min_count`, `min_cells`, `max_cells`
                     and `auc_min`; the remaining keys must carry the fixed
                     values of this module.
    bound_change_warn, bound_change_error
                     levels of the pin rule (B2C section 3.2;
                     auto_detect.cell_bound_change_warn / _error). With a rank
                     bound the search is repeated with the bound doubled and
                     the relative change of the cell count is always
                     recorded; above the warning level `bound_change_status`
                     is "warn", above the error level "error". The call is
                     `pinned_at_bound` when the rank bound closed the window
                     and the change is above the error level.

    Data never makes this function raise: a sample that cannot be called
    returns `ok=False` with `problem` set. Invalid arguments raise ValueError.
    """
    settings = _resolve_settings(max_cells, min_cells, min_count, auc_min, recipe)
    for name, level in (("bound_change_warn", bound_change_warn),
                        ("bound_change_error", bound_change_error)):
        if (isinstance(level, bool) or not isinstance(level, numbers.Real)
                or not math.isfinite(level) or level < 0):
            raise ValueError(f"{name} must be a number of at least 0, got {level!r}")
    if bound_change_warn > bound_change_error:
        raise ValueError(
            f"bound_change_warn ({bound_change_warn}) is above bound_change_error "
            f"({bound_change_error}); the warning level must not exceed the error level"
        )
    if given_threshold is not None:
        given_threshold = _integer("given_threshold", given_threshold, minimum=1)

    counts, problem = _prepare_counts(tscp_counts)
    if given_threshold is not None:
        return _given_call(counts, problem, given_threshold)

    record = _recipe_record(settings)
    if counts is None:
        return _failure(record, problem, n_barcodes=None)

    search = _search(counts, settings)
    if search.problem:
        return _failure(record, search.problem, n_barcodes=int(counts.size),
                        upper_bound_source=search.upper_bound_source,
                        window=search.window, diagnostics=search.diagnostics)
    if search.n_cells == 0:
        # Integer counts cannot get here (the rounded knee never exceeds the
        # top count); fractional counts can, when rounding lifts the knee
        # above every barcode.
        return _failure(record, (
            f"no barcode reaches the knee threshold {search.threshold} (largest "
            f"transcript count {float(counts[0]):g}); set cell_calling.cell_umi_threshold"
        ), n_barcodes=int(counts.size), upper_bound_source=search.upper_bound_source,
            window=search.window, diagnostics=search.diagnostics)

    pinned = False
    pin_check: dict[str, Any] | None = None
    change: float | None = None
    status: str | None = None
    if settings.max_cells is not None:
        # A larger rank bound can only lengthen the window, so this second
        # search succeeds whenever the first one did. When the count bound or
        # the curve end closed the window the doubled call is the same call.
        doubled = _search(counts, replace(settings, max_cells=2 * settings.max_cells))
        change = abs(doubled.n_cells - search.n_cells) / search.n_cells
        if change > bound_change_error:
            status = STATUS_ERROR
        elif change > bound_change_warn:
            status = STATUS_WARN
        else:
            status = STATUS_OK
        rank_closed = search.upper_bound_source == UPPER_BOUND_RANK
        pinned = rank_closed and change > bound_change_error
        pin_check = {
            "warn_level": float(bound_change_warn),
            "error_level": float(bound_change_error),
            "rank_bound_closed_window": rank_closed,
            "max_cells": settings.max_cells,
            "n_cells": search.n_cells,
            "max_cells_doubled": 2 * settings.max_cells,
            "cell_tscp_cutoff_doubled": doubled.threshold,
            "thresh_raw_doubled": doubled.threshold_raw,
            "n_cells_doubled": doubled.n_cells,
            "upper_bound_source_doubled": doubled.upper_bound_source,
            "relative_change": change,
            "status": status,
            "pinned": pinned,
        }

    record.update({
        "problem": "",
        "nbc_tot": int(counts.size),
        "thresh_raw": search.threshold_raw,
        "threshold": search.threshold_raw * COUNT_SCALE_FACTOR,
        "thwin_min": search.window[0],
        "thwin_max": search.window[1],
        "ncell_thresh": search.n_cells_raw,
        "cell_call": CELL_CALL_KNEE,
        "cell_tscp_cutoff": search.threshold,
        "n_cells": search.n_cells,
        "upper_bound_source": search.upper_bound_source,
        "pinned_at_bound": pinned,
        "bound_change": change,
        "bound_change_status": status,
        "diagnostics": search.diagnostics,
        "pin_check": pin_check,
        # DESIGN 18.5 item 6 (warning only): the call above is unchanged.
        "knee_ambiguity": knee_ambiguity(search.diagnostics.get("knee_maxima", []),
                                         search.n_cells),
    })
    return CellCall(
        ok=True,
        threshold=search.threshold,
        threshold_raw=search.threshold_raw,
        n_cells=search.n_cells,
        window=search.window,
        upper_bound_source=search.upper_bound_source,
        pinned_at_bound=pinned,
        problem="",
        recipe=record,
        bound_change=change,
        bound_change_status=status,
    )


def _integer(name: str, value: Any, *, minimum: int) -> int:
    """Return `value` as an int, refusing booleans, fractions and small values."""
    if (isinstance(value, bool) or not isinstance(value, numbers.Real)
            or not math.isfinite(value) or value != int(value)):
        raise ValueError(f"{name} must be an integer, got {value!r}")
    if value < minimum:
        raise ValueError(f"{name} must be at least {minimum}, got {value!r}")
    return int(value)


def _resolve_settings(
    max_cells: int | None,
    min_cells: int,
    min_count: int,
    auc_min: float,
    recipe: Mapping[str, Any] | None,
) -> _Settings:
    """Validate the arguments and apply the `recipe` overrides."""
    if recipe is not None:
        unknown = sorted(set(recipe) - set(RECIPE_KEYS))
        if unknown:
            raise ValueError(
                f"call_cells recipe has unknown keys {unknown}; allowed keys are "
                f"{list(RECIPE_KEYS)}"
            )
        for key, fixed in RECIPE_FIXED_VALUES.items():
            if key in recipe and recipe[key] != fixed:
                raise ValueError(
                    f"call_cells recipe key {key!r} is {recipe[key]!r}, but this "
                    f"implementation supports only {fixed!r}; drop the key, or use "
                    "given_threshold for a fixed cutoff"
                )
        min_count = recipe.get("min_cnt", min_count)
        min_cells = recipe.get("min_cells", min_cells)
        max_cells = recipe.get("max_cells", max_cells)
        auc_min = recipe.get("min_cell_auc", auc_min)

    if (isinstance(auc_min, bool) or not isinstance(auc_min, numbers.Real)
            or not 0.0 <= auc_min <= 1.0):
        raise ValueError(f"auc_min must be a number between 0 and 1, got {auc_min!r}")
    return _Settings(
        min_count=_integer("min_count", min_count, minimum=1),
        min_cells=_integer("min_cells", min_cells, minimum=1),
        max_cells=None if max_cells is None else _integer("max_cells", max_cells, minimum=1),
        auc_min=float(auc_min),
    )


def _prepare_counts(tscp_counts: Any) -> tuple[np.ndarray | None, str]:
    """Return the positive counts sorted in descending order, or a problem."""
    try:
        values = np.asarray(tscp_counts, dtype=float).ravel()
    except (TypeError, ValueError):
        return None, "transcript counts are not numeric"
    if not np.all(np.isfinite(values)):
        return None, "transcript counts contain NaN or infinite values"
    return np.sort(values[values > 0])[::-1], ""


def _recipe_record(settings: _Settings) -> dict[str, Any]:
    """The inputs of a knee call, under the recipe key names."""
    record: dict[str, Any] = {
        "min_cnt": settings.min_count,
        "min_cells": settings.min_cells,
        "max_cells": settings.max_cells,
        "min_cell_auc": settings.auc_min,
    }
    record.update(RECIPE_FIXED_VALUES)
    return record


def _failure(
    record: dict[str, Any],
    problem: str,
    *,
    n_barcodes: int | None,
    upper_bound_source: str | None = None,
    window: tuple[float, float] | None = None,
    diagnostics: dict[str, Any] | None = None,
) -> CellCall:
    record.update({
        "problem": problem,
        "nbc_tot": n_barcodes,
        "cell_call": CELL_CALL_KNEE,
        "cell_tscp_cutoff": None,
        "n_cells": None,
        "upper_bound_source": upper_bound_source,
        "pinned_at_bound": False,
        "bound_change": None,
        "bound_change_status": None,
        "diagnostics": diagnostics,
        "pin_check": None,
    })
    return CellCall(
        ok=False, threshold=None, threshold_raw=None, n_cells=None, window=window,
        upper_bound_source=upper_bound_source, pinned_at_bound=False,
        problem=problem, recipe=record,
    )


def _given_call(counts: np.ndarray | None, problem: str, threshold: int) -> CellCall:
    """Apply a supplied threshold: no curve, no floor, no pin rule."""
    n_cells: int | None = None
    if counts is not None:
        n_cells = int(np.count_nonzero(counts >= threshold))
        if n_cells == 0:
            largest = float(counts[0]) if counts.size else 0.0
            problem = (
                f"no barcode reaches the given threshold {threshold} (largest "
                f"transcript count {largest:g}); lower cell_calling.cell_umi_threshold"
            )
    ok = not problem
    return CellCall(
        ok=ok,
        threshold=threshold if ok else None,
        threshold_raw=None,
        n_cells=n_cells if ok else None,
        window=None,
        upper_bound_source=UPPER_BOUND_GIVEN,
        pinned_at_bound=False,
        problem=problem,
        recipe={
            "thresh_given": threshold,
            "problem": problem,
            "nbc_tot": None if counts is None else int(counts.size),
            "cell_call": CELL_CALL_GIVEN,
            "cell_tscp_cutoff": threshold if ok else None,
            "n_cells": n_cells if ok else None,
            "upper_bound_source": UPPER_BOUND_GIVEN,
            "pinned_at_bound": False,
            "bound_change": None,
            "bound_change_status": None,
            "pin_check": None,
        },
    )


def _rolling_mean(values: np.ndarray, half_width: int) -> np.ndarray:
    """Centred mean over `2 * half_width + 1` points, truncated at both ends."""
    smoothed = np.empty(values.size, dtype=float)
    for index in range(values.size):
        smoothed[index] = values[max(0, index - half_width):index + half_width + 1].mean()
    return smoothed


def _first_index(mask: np.ndarray) -> int | None:
    """Index of the first True element, or None."""
    hits = np.flatnonzero(mask)
    return int(hits[0]) if hits.size else None


def _edge_weights(length: int) -> np.ndarray:
    """Weights that favour the middle of a search window of `length` points.

    1 over the central half of the window, falling quadratically to
    `1 - EDGE_PENALTY_Y` at both ends, then smoothed with the rolling mean.
    """
    position = np.arange(length) / (length - 1)
    flat = EDGE_PENALTY_X ** 2
    excess = np.clip((2 * position - 1) ** 2 - flat, 0, 1)
    weights = 1 - EDGE_PENALTY_Y * excess / (1 - flat)
    return _rolling_mean(weights, round(length * SMOOTH_WINDOW_FRACTION))


def _knee_maxima(weighted: np.ndarray, y_smooth: np.ndarray, start: int, counts: np.ndarray,
                 min_count: float) -> list[dict[str, Any]]:
    """Local maxima of the edge-weighted slope within KNEE_MAXIMA_WITHIN of the best,
    each with the cutoff and cell number the knee rule would give at it.

    A local maximum rises from its left neighbour and does not fall to its right
    one (so a plateau counts once, at its first point, as ``np.argmax`` does).
    Empty when no slope is positive (the knee then falls back to the window start).
    """
    steepest = float(weighted.max()) if weighted.size else 0.0
    if steepest <= 0:
        return []
    maxima = []
    last = weighted.size - 1
    for index in range(weighted.size):
        value = float(weighted[index])
        if value < (1.0 - KNEE_MAXIMA_WITHIN) * steepest:
            continue
        if index > 0 and not value > weighted[index - 1]:
            continue
        if index < last and not value >= weighted[index + 1]:
            continue
        raw = float(10.0 ** y_smooth[start + index])
        cutoff = round(max(raw * COUNT_SCALE_FACTOR, min_count))
        maxima.append({"knee_index": start + index, "weighted_slope": value,
                       "slope_shortfall": 1.0 - value / steepest,
                       "thresh_raw": raw, "cell_tscp_cutoff": cutoff,
                       "n_cells": int(np.count_nonzero(counts >= cutoff))})
    return maxima


def knee_ambiguity(maxima: Sequence[Mapping[str, Any]], n_cells: int, *,
                   within: float = KNEE_MAXIMA_WITHIN,
                   warn_level: float = KNEE_AMBIGUITY_WARN) -> dict[str, Any]:
    """Record of DESIGN 18.5 item 6: the cell numbers of the slope maxima within
    `within` of the best, their largest relative difference from the chosen
    `n_cells`, and ``status`` "warn" when that difference exceeds `warn_level`
    (else "ok"). Information only: it never changes the call."""
    if n_cells <= 0:
        raise ValueError(f"n_cells must be positive, got {n_cells!r}")
    differences = [abs(item["n_cells"] - n_cells) / n_cells for item in maxima]
    largest = max(differences, default=0.0)
    return {
        "within": float(within),
        "warn_level": float(warn_level),
        "n_cells_chosen": int(n_cells),
        "maxima": [dict(item, relative_difference=difference)
                   for item, difference in zip(maxima, differences)],
        "n_cells_of_maxima": [int(item["n_cells"]) for item in maxima],
        "max_relative_difference": float(largest),
        "status": STATUS_WARN if largest > warn_level else STATUS_OK,
    }


def _search(counts: np.ndarray, settings: _Settings) -> _Search:
    """Find the knee of `counts` (positive, sorted in descending order)."""
    n_barcodes = int(counts.size)
    if n_barcodes < settings.min_cells:
        return _Search(problem=(
            f"too few barcodes: {n_barcodes} with at least one transcript, but the "
            f"lower rank bound min_cells is {settings.min_cells}; check the sample's "
            "Round-1 wells, or set cell_calling.cell_umi_threshold"
        ))
    at_min_rank = float(counts[settings.min_cells - 1])
    if at_min_rank < settings.min_count:
        return _Search(problem=(
            f"count at rank min_cells below min_count: the barcode at rank "
            f"{settings.min_cells} has {at_min_rank:g} transcripts, fewer than "
            f"{settings.min_count}; check the sample's Round-1 wells, or set "
            "cell_calling.cell_umi_threshold"
        ))

    last = CURVE_STEPS - 1
    log_rank = np.log10(np.arange(1, n_barcodes + 1))
    x_curve = np.linspace(0.0, log_rank[-1], CURVE_STEPS)
    y_curve = np.interp(x_curve, log_rank, np.log10(counts))
    y_smooth = _rolling_mean(y_curve, round(CURVE_STEPS * SMOOTH_WINDOW_FRACTION))

    slope_half_width = round(CURVE_STEPS * SLOPE_WINDOW_FRACTION)
    index = np.arange(CURVE_STEPS)
    slope = -(y_smooth[np.minimum(index + slope_half_width + 1, last)]
              - y_smooth[np.maximum(index - slope_half_width, 0)])

    count_bound = _first_index(y_smooth < np.log10(settings.min_count))
    area = float(y_smooth.sum())
    if area <= 0:
        return _Search(problem=(
            "degenerate curve: the area under the smoothed log-log rank curve is not "
            "positive, so the search window has no start; set "
            "cell_calling.cell_umi_threshold"
        ))
    auc_bound = _first_index(np.cumsum(y_smooth) / area >= settings.auc_min)
    if auc_bound is None:
        # Only for auc_min at (or within rounding of) 1: the running sum ends a
        # hair under the total. The whole area is passed at the last point.
        auc_bound = last
    min_cells_bound = _first_index(x_curve > np.log10(settings.min_cells))
    rank_bound = (None if settings.max_cells is None
                  else _first_index(x_curve > np.log10(settings.max_cells)))

    if rank_bound is not None and (count_bound is None or rank_bound < count_bound):
        source = UPPER_BOUND_RANK
    elif count_bound is not None:
        source = UPPER_BOUND_COUNT
    else:
        source = UPPER_BOUND_CURVE_END

    start = max(auc_bound, -1 if min_cells_bound is None else min_cells_bound)
    upper = min(last if count_bound is None else count_bound,
                last if rank_bound is None else rank_bound)
    end = min(upper + 1, last)
    window = (float(10.0 ** x_curve[start]), float(10.0 ** x_curve[end]))
    diagnostics: dict[str, Any] = {
        "window_start_index": start,
        "window_end_index": end,
        "count_bound_index": count_bound,
        "rank_bound_index": rank_bound,
        "auc_bound_index": auc_bound,
        "min_cells_bound_index": min_cells_bound,
    }
    if end - start < 2:
        # DESIGN.md 18.4 item 13: the remedy names the bound that closed the window.
        lower = ("min_cells" if min_cells_bound is not None and min_cells_bound >= auc_bound
                 else "auc_min")
        if source == UPPER_BOUND_RANK:
            remedy = (f"the rank bound max_cells {settings.max_cells} (the cell bound of the "
                      f"sample) closed the window against its start from {lower}: raise the "
                      "cell bound of the sample, or set cell_calling.cell_umi_threshold")
        elif source == UPPER_BOUND_COUNT:
            remedy = (f"the count bound min_count {settings.min_count} closed the window "
                      f"against its start from {lower}: the curve falls below "
                      f"{settings.min_count} transcripts before the search can start, so "
                      "raising the cell bound does not help; sequence the sample deeper, "
                      "check its Round-1 wells, or set cell_calling.cell_umi_threshold")
        else:
            remedy = (f"the curve ends before the window opens (start from {lower}); set "
                      "cell_calling.cell_umi_threshold")
        return _Search(
            problem=(
                f"degenerate window: the search window covers ranks {window[0]:.6g} to "
                f"{window[1]:.6g} ({end - start} curve points, upper bound from "
                f"{source}; min_cells {settings.min_cells}, max_cells "
                f"{settings.max_cells}, min_count {settings.min_count}); {remedy}"
            ),
            window=window, upper_bound_source=source, diagnostics=diagnostics,
        )

    weighted = slope[start:end] * _edge_weights(end - start)
    steepest = float(weighted.max())
    knee = int(np.argmax(weighted)) if steepest > 0 else 0
    threshold_raw = float(10.0 ** y_smooth[start + knee])
    threshold = round(max(threshold_raw * COUNT_SCALE_FACTOR, settings.min_count))
    diagnostics.update({
        "knee_index": start + knee,
        "knee_weighted_slope": float(weighted[knee]),
        "knee_maxima": _knee_maxima(weighted, y_smooth, start, counts, settings.min_count),
    })
    return _Search(
        problem="",
        threshold=threshold,
        threshold_raw=threshold_raw,
        n_cells=int(np.count_nonzero(counts >= threshold)),
        n_cells_raw=int(np.count_nonzero(counts >= threshold_raw * COUNT_SCALE_FACTOR)),
        window=window,
        upper_bound_source=source,
        diagnostics=diagnostics,
    )


# --------------------------------------------------------------------------
# Loading record and checks (DESIGN.md sections 15.6 and 15.7)
# --------------------------------------------------------------------------


def round_half_up(value: float) -> int:
    """`floor(value + 0.5)` computed without float error: 162.5 gives 163, not 162."""
    floor = math.floor(value)
    return int(floor + 1 if value - floor >= 0.5 else floor)


def loading_statistics(loaded_cells: int, barcode_space: int) -> dict[str, float]:
    """The planner's barcode-collision formulas for L loaded cells in S barcodes.

    occupancy `lambda = L / S`; combinations per loaded cell `r = S / L`;
    expected fraction of cells sharing a barcode `1 - exp(-lambda)`; expected
    doublets among called barcodes
    `(1 - exp(-lambda) - lambda * exp(-lambda)) / (1 - exp(-lambda))`, which is
    `lambda / 2` when `lambda < 1e-6` (ccperturbseq-planner, "Barcodes and
    sublibraries").
    """
    loaded = _integer("loaded cells", loaded_cells, minimum=1)
    space = _integer("barcode space", barcode_space, minimum=1)
    occupancy = loaded / space
    sharing = -math.expm1(-occupancy)
    if occupancy < SMALL_OCCUPANCY:
        doublets = occupancy / 2
    else:
        doublets = (sharing - occupancy * math.exp(-occupancy)) / sharing
    return {
        "combinations_per_loaded_cell": space / loaded,
        "occupancy": occupancy,
        "expected_fraction_cells_sharing_barcode": sharing,
        "expected_doublets_among_called_barcodes": doublets,
    }


def _ratio(numerator: float | None, denominator: float | None) -> float | None:
    if numerator is None or denominator is None or denominator == 0:
        return None
    return numerator / denominator


def loading_summary(
    *,
    loaded_cells: int | None,
    barcode_space: int,
    all_sample_wells: int,
    samples: Mapping[str, Mapping[str, Any]],
) -> dict[str, Any]:
    """The loading record of one sublibrary (DESIGN.md section 15.6). Pure.

    loaded_cells      L declared for the sublibrary, or None.
    barcode_space     `layout.barcode_space()`.
    all_sample_wells  Round-1 wells in the union of all samples
                      (`len(layout.allowed_round1_winds())`).
    samples           per sample, in order: `sample_wells` (its Round-1 wells),
                      `called_cells` (None when the call failed),
                      `cell_bound` (the `max_cells` used, or None) and
                      `cell_bound_source` (loaded_cells | expected_cells |
                      max_cells | none).

    Returns `{"loaded_cells_declared", "sublibrary", "samples", "note"}`.
    `sublibrary` holds `loaded_cells`, `barcode_space`,
    `combinations_per_loaded_cell`, `occupancy`,
    `expected_fraction_cells_sharing_barcode`,
    `expected_doublets_among_called_barcodes`, `called_cells` (sum over the
    samples; None if one failed) and `called_over_loaded`. Each sample holds
    `sample_wells`, `loaded_fraction` (f), `loaded_cells_sample` (L * f,
    unrounded), `called_cells`, `called_over_loaded`, `cell_bound` and
    `cell_bound_source`. Fields that need loaded cells are None when they are
    not declared, and `note` then says so (once, for the log).
    """
    space = _integer("barcode space", barcode_space, minimum=1)
    total_wells = _integer("union of all samples' Round-1 wells", all_sample_wells, minimum=1)
    loaded = None if loaded_cells is None else _integer("loaded cells", loaded_cells, minimum=1)
    sources = (BOUND_SOURCE_LOADED, BOUND_SOURCE_EXPECTED, BOUND_SOURCE_MAX, BOUND_SOURCE_NONE)

    sample_records: dict[str, dict[str, Any]] = {}
    for name, entry in samples.items():
        wells = _integer(f"sample {name}: sample_wells", entry["sample_wells"], minimum=1)
        if wells > total_wells:
            raise ValueError(
                f"sample {name} has {wells} Round-1 wells, more than the union of all "
                f"samples ({total_wells})"
            )
        called = entry.get("called_cells")
        if called is not None:
            called = _integer(f"sample {name}: called_cells", called, minimum=0)
        bound = entry.get("cell_bound")
        if bound is not None:
            bound = _integer(f"sample {name}: cell_bound", bound, minimum=1)
        source = entry.get("cell_bound_source", BOUND_SOURCE_NONE)
        if source not in sources:
            raise ValueError(
                f"sample {name}: cell_bound_source must be one of {', '.join(sources)}; "
                f"got {source!r}"
            )
        fraction = Fraction(wells, total_wells)
        # From the exact ratio, as in `sample_bounds`.
        loaded_sample = None if loaded is None else float(loaded * fraction)
        sample_records[name] = {
            "sample_wells": wells,
            "loaded_fraction": float(fraction),
            "loaded_cells_sample": loaded_sample,
            "called_cells": called,
            "called_over_loaded": _ratio(called, loaded_sample),
            "cell_bound": bound,
            "cell_bound_source": source,
        }

    called_values = [record["called_cells"] for record in sample_records.values()]
    called_total = (None if not called_values or any(v is None for v in called_values)
                    else sum(called_values))
    sublibrary: dict[str, Any] = {
        "loaded_cells": loaded,
        "barcode_space": space,
        "combinations_per_loaded_cell": None,
        "occupancy": None,
        "expected_fraction_cells_sharing_barcode": None,
        "expected_doublets_among_called_barcodes": None,
        "called_cells": called_total,
        "called_over_loaded": _ratio(called_total, loaded),
    }
    note = None
    if loaded is None:
        note = ("loaded cells are not declared (libraries[].loaded_cells or "
                "cell_calling.loaded_cells_per_sublibrary); the loading fields are null")
    else:
        sublibrary.update(loading_statistics(loaded, space))
    return {
        "loaded_cells_declared": loaded is not None,
        "sublibrary": sublibrary,
        "samples": sample_records,
        "note": note,
    }


def _check(check_id: str, status: str, observed: Any, threshold: Any,
           message: str, remedy: str = "") -> dict[str, Any]:
    """A check result with the fields of `barcode_detect.CheckResult` plus a message."""
    return {"id": check_id, "status": status, "observed": observed,
            "threshold": threshold, "message": message, "remedy": remedy}


def config_loading_check(
    loaded_cells: int | None,
    barcode_space: int,
    *,
    min_combinations_per_loaded_cell: float = MIN_COMBINATIONS_PER_LOADED_CELL,
) -> dict[str, Any]:
    """Config-time loading check of one sublibrary (DESIGN.md section 15.7).

    `r = S / L` below 1 is an error (more loaded cells than barcode
    combinations); below `min_combinations_per_loaded_cell`
    (auto_detect.min_combinations_per_loaded_cell; the planner plans at 10) a
    warning that gives the expected fraction of cells sharing a barcode.
    Without declared loaded cells the check is not made: the status is
    "skipped" and the message gives the reason.
    """
    check_id = "loaded_cells_combinations"
    if (isinstance(min_combinations_per_loaded_cell, bool)
            or not isinstance(min_combinations_per_loaded_cell, numbers.Real)
            or not min_combinations_per_loaded_cell > 0):
        raise ValueError(
            "min_combinations_per_loaded_cell must be a positive number, got "
            f"{min_combinations_per_loaded_cell!r}"
        )
    if loaded_cells is None:
        _integer("barcode space", barcode_space, minimum=1)
        return _check(check_id, STATUS_SKIPPED, None, min_combinations_per_loaded_cell,
                      "loaded cells are not declared; the combinations per loaded cell "
                      "are not checked")
    stats = loading_statistics(loaded_cells, barcode_space)
    ratio = stats["combinations_per_loaded_cell"]
    sharing = stats["expected_fraction_cells_sharing_barcode"]
    summary = (f"{loaded_cells} loaded cells in {barcode_space} barcode combinations: "
               f"{ratio:.3g} combinations per loaded cell, expected fraction of cells "
               f"sharing a barcode {sharing:.3g}")
    if ratio < 1:
        return _check(check_id, STATUS_ERROR, ratio, 1.0,
                      f"more loaded cells than barcode combinations ({summary})",
                      "check libraries[].loaded_cells (or "
                      "cell_calling.loaded_cells_per_sublibrary) and the declared wells")
    if ratio < min_combinations_per_loaded_cell:
        return _check(check_id, STATUS_WARN, ratio, float(min_combinations_per_loaded_cell),
                      f"few barcode combinations per loaded cell ({summary}); below "
                      "auto_detect.min_combinations_per_loaded_cell "
                      f"{min_combinations_per_loaded_cell:g}",
                      "expect barcode sharing at the stated fraction; load fewer cells "
                      "per sublibrary in future runs")
    return _check(check_id, STATUS_OK, ratio, float(min_combinations_per_loaded_cell), summary)


def called_over_loaded_check(
    sample: str,
    called_cells: int | None,
    loaded_cells_sample: float | None,
    *,
    called_over_loaded_range: tuple[float, float] = CALLED_OVER_LOADED_RANGE,
) -> dict[str, Any]:
    """Post-run assertion B for one sample (DESIGN.md section 15.7).

    More called cells than the sample's loaded cells (L * f) is an error;
    `called_over_loaded` outside `called_over_loaded_range`
    (auto_detect.called_over_loaded_range) a warning. Not checked without
    declared loaded cells or without a successful call: the status is then
    "skipped" and the message gives the reason.
    """
    check_id = "called_over_loaded"
    low, high = _range(called_over_loaded_range)
    if loaded_cells_sample is None or called_cells is None:
        missing = "loaded cells are not declared" if loaded_cells_sample is None \
            else "the sample has no successful cell call"
        return _check(check_id, STATUS_SKIPPED, None, [low, high],
                      f"sample {sample}: {missing}; called over loaded is not checked")
    if loaded_cells_sample <= 0:
        raise ValueError(f"sample {sample}: loaded_cells_sample must be positive, "
                         f"got {loaded_cells_sample!r}")
    ratio = called_cells / loaded_cells_sample
    summary = (f"sample {sample}: {called_cells} called cells, "
               f"{loaded_cells_sample:.6g} loaded cells, called over loaded {ratio:.3g}")
    if called_cells > loaded_cells_sample:
        return _check(check_id, STATUS_ERROR, ratio, [low, high],
                      f"{summary}: more cells called than were loaded into the sample",
                      "check the loaded cells and the sample wells; the call may have "
                      "collapsed into background (cell_calling.cell_umi_threshold)")
    if not low <= ratio <= high:
        return _check(check_id, STATUS_WARN, ratio, [low, high],
                      f"{summary}: outside auto_detect.called_over_loaded_range "
                      f"[{low:g}, {high:g}]",
                      "check the loaded cells, the sample wells and the knee plot")
    return _check(check_id, STATUS_OK, ratio, [low, high], summary)


def post_run_loading_checks(
    summary: Mapping[str, Any],
    *,
    called_over_loaded_range: tuple[float, float] = CALLED_OVER_LOADED_RANGE,
) -> list[dict[str, Any]]:
    """`called_over_loaded_check` for every sample of a `loading_summary` result."""
    return [
        called_over_loaded_check(
            name, record["called_cells"], record["loaded_cells_sample"],
            called_over_loaded_range=called_over_loaded_range,
        )
        for name, record in summary["samples"].items()
    ]


def _range(bounds: Any) -> tuple[float, float]:
    try:
        low, high = (float(value) for value in bounds)
    except (TypeError, ValueError):
        raise ValueError(f"called_over_loaded_range must be [low, high], got {bounds!r}") from None
    if not 0 <= low <= high:
        raise ValueError(
            f"called_over_loaded_range must be [low, high] with 0 <= low <= high, got {bounds!r}"
        )
    return low, high


# --------------------------------------------------------------------------
# Comparison rules (B2C section 3.3): reported, never used for the call
# --------------------------------------------------------------------------


def _rule_record(rule: str, threshold: int | None, n_cells: int | None,
                 knee_n_cells: int | None) -> dict[str, Any]:
    difference = None
    if n_cells is not None and knee_n_cells:
        difference = (n_cells - knee_n_cells) / knee_n_cells
    return {"rule": rule, "threshold": threshold, "n_cells": n_cells,
            "relative_difference_from_knee": difference}


def _knee_cells(knee_n_cells: int | None) -> int | None:
    return None if knee_n_cells is None else _integer("knee_n_cells", knee_n_cells, minimum=0)


def _unique_totals_with_average_ranks(totals: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Distinct totals in descending order and the average rank each one holds.

    Ranks are 1-based in descending order; tied totals share the mean of the
    ranks they occupy (R's `rank(ties.method = "average")` on `-total`).
    """
    negated, multiplicity = np.unique(-totals, return_counts=True)
    first_rank = np.cumsum(multiplicity) - multiplicity + 1
    average_rank = first_rank + (multiplicity - 1) / 2.0
    return -negated, average_rank


def _inflection_index(x: np.ndarray, y: np.ndarray) -> int | None:
    """Point whose total is the inflection threshold, on the curve (x, y).

    x = log10(rank) increasing, y = log10(total). For each point i, the window
    runs from i to the first point j at arc length >= INFLECTION_ARC_LENGTH
    along the polyline; its chord gradient is (y[j]-y[i]) / (x[j]-x[i]) and its
    midpoint is the window point whose arc length is closest to the middle of
    the window (the earlier one on a tie). The first window whose midpoint is
    not strictly above the chord and whose gradient is below
    INFLECTION_MAX_GRADIENT ends the search; the answer is the midpoint of the
    window with the most negative gradient among the windows before it (all
    windows when none ends the search). None when there is no such window.
    """
    if x.size < 2:
        return None
    arc = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), np.diff(y)))])
    best_gradient = math.inf
    best_midpoint: int | None = None
    for start in range(x.size):
        end = int(np.searchsorted(arc, arc[start] + INFLECTION_ARC_LENGTH, side="left"))
        if end >= x.size:
            break
        gradient = (y[end] - y[start]) / (x[end] - x[start])
        middle = arc[start] + (arc[end] - arc[start]) / 2
        midpoint = start + int(np.argmin(np.abs(arc[start:end + 1] - middle)))
        chord = y[start] + gradient * (x[midpoint] - x[start])
        if not y[midpoint] > chord and gradient < INFLECTION_MAX_GRADIENT:
            break
        if gradient < best_gradient:
            best_gradient, best_midpoint = gradient, midpoint
    return best_midpoint


def inflection_rule(tscp_counts: Any, *, knee_n_cells: int | None) -> dict[str, Any]:
    """What a barcodeRanks-style inflection rule would call (B2C section 3.3).

    1. totals are rounded to integers (half to even, as R's `round`) and ranked
       in descending order, tied totals sharing their average rank;
    2. the distinct totals strictly above INFLECTION_MIN_TOTAL whose rank is
       strictly above INFLECTION_MIN_RANK are kept, as x = log10(rank),
       y = log10(total);
    3.-5. see `_inflection_index`; the threshold is the total at the chosen
       midpoint and a barcode is a cell when its rounded total is at or above
       it.

    Returns `{rule, threshold, n_cells, relative_difference_from_knee}`; the
    last three are None when the curve has no qualifying window. The
    difference is `(n_cells - knee_n_cells) / knee_n_cells`.
    """
    knee = _knee_cells(knee_n_cells)
    counts, _ = _prepare_counts(tscp_counts)
    if counts is None:
        return _rule_record(RULE_INFLECTION, None, None, knee)
    totals = np.rint(counts)
    unique, ranks = _unique_totals_with_average_ranks(totals)
    keep = (unique > INFLECTION_MIN_TOTAL) & (ranks > INFLECTION_MIN_RANK)
    index = _inflection_index(np.log10(ranks[keep]), np.log10(unique[keep]))
    if index is None:
        return _rule_record(RULE_INFLECTION, None, None, knee)
    threshold = int(unique[keep][index])
    n_cells = int(np.count_nonzero(totals >= threshold))
    return _rule_record(RULE_INFLECTION, threshold, n_cells, knee)


def order_of_magnitude_rule(
    tscp_counts: Any,
    *,
    loaded_cells_sample: float | None,
    knee_n_cells: int | None,
) -> dict[str, Any]:
    """What the classic Cell Ranger order-of-magnitude rule would call (B2C 3.3).

    `N = round(L * f)` (`loaded_cells_sample`); `m` = the count of the barcode
    at rank `max(1, round(0.01 * N))`; threshold `max(1, round(m / 10))`; a
    barcode is a cell at or above it. Every round is half-up
    (`round_half_up`), so rank 162.5 is 163. Not reported (threshold, n_cells
    and difference None) when loaded cells are not declared, when the counts
    are unusable, or when fewer barcodes than that rank have a transcript.
    """
    knee = _knee_cells(knee_n_cells)
    if loaded_cells_sample is None:
        return _rule_record(RULE_ORDER_OF_MAGNITUDE, None, None, knee)
    if (isinstance(loaded_cells_sample, bool) or not isinstance(loaded_cells_sample, numbers.Real)
            or not math.isfinite(loaded_cells_sample) or loaded_cells_sample <= 0):
        raise ValueError(f"loaded_cells_sample must be a positive number, got {loaded_cells_sample!r}")
    counts, _ = _prepare_counts(tscp_counts)
    expected = round_half_up(loaded_cells_sample)
    rank = max(1, round_half_up(expected * ORDER_OF_MAGNITUDE_PERCENT / 100))
    if counts is None or counts.size < rank:
        return _rule_record(RULE_ORDER_OF_MAGNITUDE, None, None, knee)
    at_rank = float(counts[rank - 1])
    threshold = max(1, round_half_up(at_rank / ORDER_OF_MAGNITUDE_FOLD))
    n_cells = int(np.count_nonzero(counts >= threshold))
    return _rule_record(RULE_ORDER_OF_MAGNITUDE, threshold, n_cells, knee)
