"""Run context of native GEX counting (DESIGN.md section 7.4; B2C sections 3.2-3.4).

`build_run_context(config, config_path, library)` gathers everything the
counter used to take from Parse's run object, from the library's
`process/run_definition.json` and the config:

* the barcode layout (sample masks on `bc1_wind`, well labels, Round-1 set
  of a well, cell-key parsing -- all through `barcode_layout`);
* the GEX reference tables (`gex_reference.load_gex_reference`);
* the fixed thresholds of the molecule products (`Thresholds`);
* the rank bound of every sample's cell call, from
  `gex_cell_calling.sample_bounds` with the library's loaded cells
  (`pipeline_config.loaded_cells`), the sample's and all samples' Round-1
  well counts and the layout's Round-1 denominator. No kit cell number is read
  anywhere; a run with no bound source and no `cell_calling.cell_umi_threshold`
  stops here unless `auto_detect.on_missing_cell_bound: warn`;
* the config-time loading check (`gex_cell_calling.config_loading_check`).

`check_cell_bound(config, config_path, library)` is the cell-bound rule on its
own (no output directory needed); `scripts/run_gex_step1a.py` calls it before
any work starts.

`GexRunContext.call_cells` makes one sample's knee call with the
`auto_detect.cell_bound_change_warn` / `_error` levels, and
`GexRunContext.cell_calling_qc` assembles the cell-calling QC record keyed by
(sublibrary, sample): rule, bound and its source, threshold, cells, the
bound-doubling change and status, both comparison rules
(`inflection_rule`, `order_of_magnitude_rule`) with the rule-disagreement flag
against `auto_detect.cell_rule_disagreement`, the sanity flags of DESIGN.md
section 14.17, the loading record with its post-run checks, and the second
clause of check B3 (`cells_per_well`: a sample's called cells per Round-1 well
against the median over the sublibrary's samples).

Barcodes of declared excluded Round-1 wells belong to no sample, so they enter
no sample mask and no call. The existing-alignment sandbox route is rejected
(DESIGN.md sections 7.8 and 14.18), and a legacy (Parse-made) directory is not
resumable.
"""
from __future__ import annotations

import json
import math
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping

import numpy as np
import pandas as pd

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
    import scripts.gex_reference as gex_reference
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_reference"):
        raise
    import gex_reference
try:
    import scripts.gex_cell_calling as gex_cell_calling
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_cell_calling"):
        raise
    import gex_cell_calling
try:
    import scripts.gex_alignment as gex_alignment
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_alignment"):
        raise
    import gex_alignment
try:
    import scripts.gex_counting as gex_counting
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_counting"):
        raise
    import gex_counting
try:
    import scripts.grna_io as grna_io
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.grna_io"):
        raise
    import grna_io


# Written last by scripts/gex_preprocess.py, after its B checks passed (DESIGN.md 6.8).
PREPROCESS_COMPLETE_NAME = "preprocess.complete.json"
PREPROCESS_COMPLETE_SCHEMA = 1
BARCODE_HEAD_NAME = "barcode_head.fastq.gz"
CELL_CALLING_QC_NAME = "cell_calling_qc.json"
# cell_calling is part of the settings identity that preprocessing records
# (DESIGN.md 7.7), so a changed cell-calling key needs a new output directory.
NEW_OUTPUT_DIR_NOTE = ("; cell_calling keys are part of the settings identity, so after changing one "
                       "rerun Step 1a (preprocessing, alignment, counting) in a new paths.output_dir")
CELL_CALLING_QC_SCHEMA = 1
RULE_KNEE = "knee"
RULE_GIVEN = "given_threshold"
BOUND_KEYS = ("libraries[].loaded_cells", "cell_calling.loaded_cells_per_sublibrary",
              "cell_calling.expected_cells_per_sublibrary", "cell_calling.max_cells_per_sublibrary")
CELL_COLUMNS = ("bc1_wind", "bc2_wind", "bc3_wind", "bc1_well", "bc2_well", "bc3_well",
                "bc1_set", "sublibrary", "sample")


class RunContextError(pipeline_config.ConfigError):
    """The config and the library's Step 1a directory cannot be counted together."""


@dataclass(frozen=True)
class Thresholds:
    """Fixed thresholds of the molecule products (Parse 1.6.4 defaults).

    min_reads_per_molecule      reads a molecule needs to enter the matrices
    unfiltered_matrix_min_tscp  transcripts a barcode needs for the process
                                matrix (`in_mat`)
    unfiltered_product_min_tscp transcripts a barcode needs for DGE_unfiltered
    species_purity              a cell is of one species when that genome holds
                                strictly more than this share of its transcripts
    """

    min_reads_per_molecule: int = 1
    unfiltered_matrix_min_tscp: int = 3
    unfiltered_product_min_tscp: int = 10
    species_purity: float = 0.9


def reject_existing_alignment(config: Mapping) -> None:
    """The existing-alignment sandbox is not part of the native arm (DESIGN.md 7.8)."""
    decontam = config.get("gex_decontamination") or {}
    existing = decontam.get("existing_alignment") if isinstance(decontam, Mapping) else None
    if isinstance(existing, Mapping) and existing.get("enabled", False):
        raise RunContextError(
            "config key gex_decontamination.existing_alignment.enabled is true: the "
            "existing-alignment route needs a Parse-made source alignment and the v2.1 checkout. "
            "The native arm runs only the fresh route; set it to false "
            f"(see {pipeline_config.MIGRATION_GUIDE})")


def settings_identity(config: Mapping, config_path, library: str) -> str:
    """Native settings identity of ``library`` (DESIGN.md section 7.7).

    The value preprocessing records in ``run_definition.json`` and the counter
    and validators compare against; computed by
    ``gex_alignment.settings_identity``.
    """
    if library is None:
        raise RunContextError("settings_identity needs the library (sublibrary_name)")
    return gex_alignment.settings_identity(config, config_path, library)


def check_preprocess_complete(process, library: str, settings: str, *, layout_identity: str | None = None,
                              head_sha256: bool = False) -> dict:
    """Check B5: Step 1a preprocessing finished for these settings (DESIGN.md 6.8, 7.7, 8).

    ``process/preprocess.complete.json`` is written by preprocessing only after
    its B1/B2 assertions passed. It must be a complete schema-1 GEX record of
    ``library`` whose settings identity equals ``settings`` (and, when given,
    whose layout identity equals ``layout_identity``); every artifact it
    records must still have its recorded SHA-256, and ``barcode_head.fastq.gz``
    its recorded size (and SHA-256 with ``head_sha256``). Returns the record.
    """
    process = Path(process)
    path = process / PREPROCESS_COMPLETE_NAME
    rerun = "rerun Step 1a preprocessing (scripts/gex_preprocess.py) for this library"
    try:
        marker = json.loads(path.read_text(encoding="ascii"))
    except FileNotFoundError:
        raise RunContextError(
            f"{path} is missing: preprocessing of library {library} did not finish (it stopped on a "
            f"blocking check or was killed); {rerun}") from None
    except (OSError, ValueError) as error:
        raise RunContextError(f"{path} is unreadable ({error}); {rerun}") from None
    if (not isinstance(marker, dict) or marker.get("complete") is not True
            or marker.get("schema") != PREPROCESS_COMPLETE_SCHEMA):
        raise RunContextError(f"{path} is not a complete schema-{PREPROCESS_COMPLETE_SCHEMA} record; {rerun}")
    if marker.get("library") != library or marker.get("arm", "gex") != "gex":
        raise RunContextError(f"{path} belongs to library {marker.get('library')!r}, arm "
                              f"{marker.get('arm')!r}; expected {library!r}, gex")
    if marker.get("settings_identity") != settings:
        raise RunContextError(
            f"library {library}: the settings identity in {path} differs from the current config "
            "(gex_alignment, gex_decontamination, barcode_layout, barcode_decoding.gex, cell_calling "
            "or paths.genome_dir changed). Rerun Step 1a in a new paths.output_dir")
    if layout_identity is not None and marker.get("layout_identity") != layout_identity:
        raise RunContextError(f"library {library}: the layout identity in {path} differs from the "
                              f"run definition; {rerun}")
    for name, digest in sorted((marker.get("artifacts") or {}).items()):
        artifact = process / name
        if not artifact.is_file() or gex_alignment.sha256_file(artifact) != digest:
            raise RunContextError(f"{artifact} is missing or changed since {path} was written; {rerun}")
    head = marker.get("barcode_head")
    if not isinstance(head, Mapping):
        raise RunContextError(f"{path} lacks the barcode_head record; {rerun}")
    fastq = process / BARCODE_HEAD_NAME
    if not fastq.is_file():
        raise RunContextError(f"{fastq} is missing; {rerun}")
    if fastq.stat().st_size != head.get("size_bytes"):
        raise RunContextError(f"{fastq} has {fastq.stat().st_size} bytes but {path} records "
                              f"{head.get('size_bytes')}; {rerun}")
    if head_sha256 and gex_alignment.sha256_file(fastq) != head.get("sha256"):
        raise RunContextError(f"{fastq} changed since {path} was written (SHA-256 differs); {rerun}")
    return marker


def check_gene_names(reference: Any, style: str) -> None:
    """Reject ``gex_output.gene_names`` before any read is processed (DESIGN.md 7.6)."""
    try:
        gex_counting.gene_var_names(reference.all_genes, style)
    except ValueError as error:
        raise RunContextError(str(error)) from None


def _jsonable(value: Any) -> Any:
    """Plain JSON types (numpy scalars and tuples converted; NaN becomes None)."""
    if isinstance(value, Mapping):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


@dataclass(eq=False)
class GexRunContext:
    """Everything one library's counter needs (DESIGN.md section 7.4)."""

    library: str
    out_dir: str
    layout: Any
    reference: Any
    thresholds: Thresholds
    position: int
    run_definition: dict
    cell_options: dict
    auto_detect: dict
    loaded_cells: int | None
    bounds: dict
    loading_check: dict
    gene_names: str
    config: Mapping = field(repr=False)
    config_path: str = ""
    preprocess_record: dict = field(default_factory=dict, repr=False)
    _set_by_wind: dict = field(default_factory=dict, repr=False)

    def __post_init__(self) -> None:
        self._set_by_wind = {row.wind: row.set_id for row in self.layout.rounds[1].barcode_rows}

    # -- layout ------------------------------------------------------------

    @property
    def process_dir(self) -> Path:
        return Path(self.out_dir) / "process"

    def sample_names(self) -> list[str]:
        """Samples of this library in layout order."""
        return list(self.layout.samples)

    def sample_winds(self, sample: str) -> frozenset:
        if sample not in self.layout.samples:
            raise RunContextError(f"library {self.library} has no sample {sample!r} "
                                  f"(samples: {', '.join(self.layout.samples)})")
        return self.layout.samples[sample]

    def sample_mask(self, obs: pd.DataFrame, sample: str) -> np.ndarray:
        """Rows of ``obs`` whose integer ``bc1_wind`` is a Round-1 well of ``sample``."""
        winds = np.fromiter(sorted(self.sample_winds(sample)), dtype=np.int64)
        return np.isin(obs["bc1_wind"].to_numpy(dtype=np.int64), winds)

    def well_label(self, rnd: int, wind: int) -> str:
        return self.layout.well_label(rnd, wind)

    def sample_for_round1_wind(self, w1: int) -> str | None:
        """Sample of a Round-1 well; None for excluded and undeclared wells."""
        return self.layout.sample_for_round1_wind(w1)

    def round1_set(self, w1: int) -> str:
        """Barcode set id of a Round-1 well."""
        return self._set_by_wind[w1]

    def cell_annotations(self, keys) -> pd.DataFrame:
        """Per-cell well indices (int), labels, Round-1 set, sublibrary and sample.

        ``keys`` are cell keys ``w1_w2_w3`` of this layout. The sample is empty
        for a barcode whose Round-1 well is in no sample (excluded or
        undeclared wells).
        """
        keys = list(keys)
        parsed = [self.layout.parse_cell_key(key) for key in keys]
        frame = pd.DataFrame(index=pd.Index(np.asarray(keys, dtype=object), dtype=object, name="bc_wells"))
        for rnd in (1, 2, 3):
            winds = [winds_[rnd - 1] for winds_ in parsed]
            frame[f"bc{rnd}_wind"] = np.asarray(winds, dtype=np.int64)
        for rnd in (1, 2, 3):
            labels = {wind: self.well_label(rnd, wind) for wind in set(frame[f"bc{rnd}_wind"])}
            frame[f"bc{rnd}_well"] = pd.Series([labels[w] for w in frame[f"bc{rnd}_wind"]],
                                               index=frame.index, dtype=object)
        frame["bc1_set"] = pd.Series([self.round1_set(w) for w in frame["bc1_wind"]],
                                     index=frame.index, dtype=object)
        frame["sublibrary"] = pd.Series([self.library] * len(frame), index=frame.index, dtype=object)
        samples = {w: self.sample_for_round1_wind(w) or "" for w in set(frame["bc1_wind"])}
        frame["sample"] = pd.Series([samples[w] for w in frame["bc1_wind"]],
                                    index=frame.index, dtype=object)
        return frame

    # -- cell calling ------------------------------------------------------

    @property
    def cell_umi_threshold(self) -> int | None:
        return self.cell_options["cell_umi_threshold"]

    def population(self, tscp_counts) -> np.ndarray:
        """Counts of the barcodes that enter the call (at least ``input_min_tscp``)."""
        counts = np.asarray(tscp_counts, dtype=float).ravel()
        return counts[counts >= self.cell_options["input_min_tscp"]]

    def call_cells(self, sample: str, tscp_counts) -> Any:
        """Knee call of one sample on its barcodes' transcript counts.

        ``tscp_counts`` may hold every barcode of the sample; those below
        ``cell_calling.input_min_tscp`` are left out first.
        """
        bounds = self.bounds[sample]
        return gex_cell_calling.call_cells(
            self.population(tscp_counts),
            max_cells=bounds.max_cells,
            min_cells=bounds.min_cells,
            given_threshold=self.cell_umi_threshold,
            bound_change_warn=self.auto_detect["cell_bound_change_warn"],
            bound_change_error=self.auto_detect["cell_bound_change_error"],
        )

    def _sample_record(self, sample: str, counts: np.ndarray, call: Any) -> dict:
        bounds = self.bounds[sample]
        winds = sorted(self.sample_winds(sample))
        given = self.cell_umi_threshold is not None
        population = self.population(counts)
        knee_cells = call.n_cells if call.ok else None
        comparisons = {
            gex_cell_calling.RULE_INFLECTION: gex_cell_calling.inflection_rule(
                population, knee_n_cells=knee_cells),
            gex_cell_calling.RULE_ORDER_OF_MAGNITUDE: gex_cell_calling.order_of_magnitude_rule(
                population, loaded_cells_sample=bounds.loaded_cells_sample, knee_n_cells=knee_cells),
        }
        level = self.auto_detect["cell_rule_disagreement"]
        disagreeing = [name for name, rule in comparisons.items()
                       if rule["relative_difference_from_knee"] is not None
                       and abs(rule["relative_difference_from_knee"]) > level]
        sanity = {
            "bound_inactive": bool(call.ok and not given and bounds.max_cells is not None
                                   and call.upper_bound_source != gex_cell_calling.UPPER_BOUND_RANK),
            "threshold_at_floor": bool(call.ok and not given
                                       and call.threshold == call.recipe.get("min_cnt")),
        }
        return {
            "sublibrary": self.library,
            "sublibrary_position": self.position,
            "sample": sample,
            "sample_wells": [self.well_label(1, wind) for wind in winds],
            "n_sample_wells": len(winds),
            "rule": RULE_GIVEN if given else RULE_KNEE,
            "cell_bound": bounds.max_cells,
            "cell_bound_source": bounds.max_cells_source,
            "unscaled_cell_bound": bounds.unscaled_max_cells,
            "min_cells": bounds.min_cells,
            "scale_factor": bounds.scale_factor,
            "input_min_tscp": self.cell_options["input_min_tscp"],
            "n_barcodes": int(population.size),
            "ok": bool(call.ok),
            "problem": call.problem,
            "threshold": call.threshold,
            "threshold_raw": call.threshold_raw,
            "cells": call.n_cells,
            "upper_bound_source": call.upper_bound_source,
            "window": None if call.window is None else list(call.window),
            "bound_change": call.bound_change,
            "bound_change_status": call.bound_change_status,
            "bound_change_levels": {"warn": self.auto_detect["cell_bound_change_warn"],
                                    "error": self.auto_detect["cell_bound_change_error"]},
            "pinned_at_bound": bool(call.pinned_at_bound),
            "comparison_rules": comparisons,
            "rule_disagreement": {"level": level, "flagged": bool(disagreeing), "rules": disagreeing},
            "sanity_flags": sanity,
            # DESIGN 18.5 item 6 (warning only, provisional); None without a knee call.
            "knee_ambiguity": call.recipe.get("knee_ambiguity") if call.ok and not given else None,
            "recipe": call.recipe,
        }

    def cell_calling_qc(self, calls: Mapping[str, tuple]) -> dict:
        """The cell-calling QC record of this library.

        ``calls`` maps each sample to ``(tscp_counts, CellCall)`` as returned by
        ``call_cells``. Returns a JSON-ready mapping with one record per
        (sublibrary, sample) under ``cell_calling``, the loading record
        (``loading``, from ``gex_cell_calling.loading_summary``), the config-time
        and post-run loading checks, the second clause of check B3
        (``cells_per_well``: called cells per Round-1 well against the median
        over this sublibrary's samples, ``barcode_detect.check_cells_per_well``;
        a warning also lands in the sample's ``checks`` and ``messages``),
        per-record ``status`` (ok, warn, error) with messages, and
        ``failures``: the records that stop the run.
        """
        missing = [name for name in self.sample_names() if name not in calls]
        if missing:
            raise RunContextError(f"library {self.library}: no cell call for sample(s) {missing}")
        records = [self._sample_record(name, *calls[name]) for name in self.sample_names()]
        loading = gex_cell_calling.loading_summary(
            loaded_cells=self.loaded_cells,
            barcode_space=self.layout.barcode_space(),
            all_sample_wells=len(self.layout.allowed_round1_winds()),
            samples={record["sample"]: {"sample_wells": record["n_sample_wells"],
                                        "called_cells": record["cells"] if record["ok"] else None,
                                        "cell_bound": record["cell_bound"],
                                        "cell_bound_source": record["cell_bound_source"]}
                     for record in records},
        )
        post = gex_cell_calling.post_run_loading_checks(
            loading, called_over_loaded_range=self.auto_detect["called_over_loaded_range"])
        post_by_sample = dict(zip(loading["samples"], post))
        proportion = cells_per_well_check(self.config, self.layout, records)
        proportion_by_sample = {item["observed"]["sample"]: item for item in proportion
                                if isinstance(item.get("observed"), Mapping)
                                and "sample" in item["observed"]}
        failures = []
        for record in records:
            record["loading"] = loading["samples"][record["sample"]]
            check = post_by_sample[record["sample"]]
            record["checks"] = [check]
            errors, warnings = [], []
            per_well = proportion_by_sample.get(record["sample"])
            if per_well is not None:
                record["checks"].append(per_well)
                if per_well["status"] == "warn":
                    warnings.append(f"B3 cells per well: {per_well['message']}")
            wells = ",".join(record["sample_wells"])
            if not record["ok"]:
                errors.append(
                    f"cell calling failed: {record['problem']} (sample wells {wells}; to fix the "
                    f"cutoff set cell_calling.cell_umi_threshold{NEW_OUTPUT_DIR_NOTE})")
            if record["pinned_at_bound"]:
                text = (f"cell call pinned at its bound: doubling the bound {record['cell_bound']} "
                        f"changes the call by {record['bound_change']:.1%}, above "
                        f"auto_detect.cell_bound_change_error {record['bound_change_levels']['error']:g}; "
                        "check the bound source or set cell_calling.cell_umi_threshold"
                        + NEW_OUTPUT_DIR_NOTE)
                (errors if self.auto_detect["on_cell_bound"] == "error" else warnings).append(text)
            elif record["bound_change_status"] in (gex_cell_calling.STATUS_WARN, gex_cell_calling.STATUS_ERROR):
                warnings.append(
                    f"doubling the bound changes the call by {record['bound_change']:.1%} (above "
                    f"auto_detect.cell_bound_change_warn {record['bound_change_levels']['warn']:g})")
            if record["sanity_flags"]["bound_inactive"]:
                warnings.append(
                    f"bound_inactive: the bound {record['cell_bound']} did not close the search window "
                    f"(closed by {record['upper_bound_source']}); a bound this large cannot stop a "
                    "collapsed call -- check the knee plot or set cell_calling.cell_umi_threshold")
            if record["sanity_flags"]["threshold_at_floor"]:
                warnings.append(
                    f"threshold_at_floor: the threshold equals the floor min_count "
                    f"{record['recipe'].get('min_cnt')}")
            ambiguity = record.get("knee_ambiguity")
            if ambiguity and ambiguity["status"] == gex_cell_calling.STATUS_WARN:
                warnings.append(
                    f"knee ambiguity: slope maxima within {ambiguity['within']:.0%} of the best give "
                    f"{', '.join(f'{n:,}' for n in ambiguity['n_cells_of_maxima'])} cells against the "
                    f"chosen {ambiguity['n_cells_chosen']:,} (up to "
                    f"{ambiguity['max_relative_difference']:.0%} apart, above "
                    f"{ambiguity['warn_level']:.0%}); the call is unchanged -- inspect the knee plot "
                    "or set cell_calling.cell_umi_threshold")
            if record["rule_disagreement"]["flagged"]:
                warnings.append(
                    f"comparison rule(s) {', '.join(record['rule_disagreement']['rules'])} differ from "
                    f"the knee by more than auto_detect.cell_rule_disagreement "
                    f"{record['rule_disagreement']['level']:g}")
            if check["status"] == gex_cell_calling.STATUS_ERROR:
                errors.append(check["message"] + NEW_OUTPUT_DIR_NOTE)
            elif check["status"] == gex_cell_calling.STATUS_WARN:
                warnings.append(check["message"])
            record["messages"] = errors + warnings
            record["status"] = ("error" if errors else "warn" if warnings else "ok")
            if errors:
                failures.append({"sublibrary": self.library, "sample": record["sample"],
                                 "sample_wells": record["sample_wells"], "errors": errors})
        statuses = {record["status"] for record in records}
        if self.loading_check["status"] == gex_cell_calling.STATUS_WARN:
            statuses.add("warn")
        return _jsonable({
            "schema": CELL_CALLING_QC_SCHEMA,
            "sublibrary": self.library,
            "sublibrary_position": self.position,
            "key": ["sublibrary", "sample"],
            "cell_calling": records,
            "loading": loading,
            "loading_checks": {"config": self.loading_check, "post_run": post},
            "cells_per_well": proportion,
            "auto_detect": {key: self.auto_detect[key] for key in (
                "on_cell_bound", "on_missing_cell_bound", "cell_bound_change_warn",
                "cell_bound_change_error", "cell_rule_disagreement",
                "min_combinations_per_loaded_cell", "called_over_loaded_range",
                "cells_per_well_gross_factor")},
            # Thresholds in force and code identity (DESIGN.md 18.2 items 6, 7);
            # recorded only, never compared.
            "auto_detect_overrides": pipeline_config.auto_detect_overrides(self.config),
            "code_sha256": grna_io.code_sha256(),
            # Peak memory (DESIGN.md 18.4 item 11): recorded only, never compared.
            "peak_rss_bytes": grna_io.peak_rss_bytes(),
            "status": "error" if "error" in statuses else "warn" if "warn" in statuses else "ok",
            "failures": failures,
        })

    def write_cell_calling_qc(self, qc: Mapping) -> Path:
        """Write ``process/cell_calling_qc.json`` and print the step-log lines."""
        path = self.process_dir / CELL_CALLING_QC_NAME
        gex_alignment.atomic_json(path, dict(qc))
        if qc["loading"].get("note"):
            print(f"[cell_calling] {self.library}: {qc['loading']['note']}")
        for record in qc["cell_calling"]:
            loading = record["loading"]
            ratio = loading.get("called_over_loaded")
            print(f"[cell_calling] {self.library}/{record['sample']}: {record['status']}; "
                  f"cells {record['cells']}, threshold {record['threshold']} ({record['rule']}), "
                  f"bound {record['cell_bound']} from {record['cell_bound_source']}, "
                  f"bound-doubling change {record['bound_change']}"
                  + (f", called over loaded {ratio:.3g}" if ratio is not None else ""))
            for message in record["messages"]:
                print(f"[cell_calling]   {message}")
        for item in qc.get("cells_per_well") or []:
            if item.get("status") == "skipped":
                print(f"[cell_calling] {self.library}: B3 cells per well skipped: {item['message']}")
        sys.stdout.flush()
        return path


def _barcode_detect():
    """``barcode_detect``, imported on first use (it pulls in the decoder)."""
    try:
        import scripts.barcode_detect as module
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.barcode_detect"):
            raise
        import barcode_detect as module
    return module


def cells_per_well_check(config: Mapping, layout: Any, records) -> list[dict]:
    """Check B3, second clause, on one library's sample records (DESIGN.md section 8).

    ``records`` are the per-sample records of ``GexRunContext.cell_calling_qc``
    (``sample``, ``ok``, ``cells``, ``n_sample_wells``). Returns the JSON-ready
    results of ``barcode_detect.check_cells_per_well``: one per sample with a
    successful call (``observed.sample`` names it), or one ``skipped`` result
    with the reason when fewer than two samples have one.
    """
    calls = {record["sample"]: {"ok": bool(record["ok"]), "n_cells": record["cells"]}
             for record in records}
    wells = {record["sample"]: record["n_sample_wells"] for record in records}
    results = _barcode_detect().check_cells_per_well(calls, wells, config, layout=layout)
    return [_jsonable(result.to_dict()) for result in results]


def missing_bound_text(library: str, samples=None) -> str:
    """The message for a library whose cell call has no rank-bound source."""
    which = f" of sample(s) {', '.join(samples)}" if samples else ""
    return (f"library {library}: no source for the cell-calling bound{which}. Declare the cells "
            f"loaded into the sublibrary with {BOUND_KEYS[0]} or {BOUND_KEYS[1]} (recommended), "
            f"or set {BOUND_KEYS[2]} or {BOUND_KEYS[3]}, or give cell_calling.cell_umi_threshold. "
            "A kit no longer supplies the bound")


def check_cell_bound(config: Mapping, config_path, library: str, *,
                     log_prefix: str = "[cell_calling]") -> str:
    """The cell-bound rule of B2C section 3.2, before any work starts.

    Returns the source that sets the rank bound of ``library``'s samples
    (``gex_cell_calling.BOUND_SOURCE_*``; the order of
    ``gex_cell_calling.sample_bounds``: expected cells, max cells, loaded
    cells). Raises ``pipeline_config.ConfigError`` naming the key for an
    invalid ``cell_calling`` block (for example both
    ``cell_calling.expected_cells_per_sublibrary`` and
    ``cell_calling.max_cells_per_sublibrary``), and ``RunContextError`` when
    there is no source, no ``cell_calling.cell_umi_threshold`` and
    ``auto_detect.on_missing_cell_bound`` is ``error``; under ``warn`` it
    prints a warning and returns ``BOUND_SOURCE_NONE``. ``config_path`` is
    accepted for the callers' symmetry with the other checks.
    """
    names = pipeline_config.library_names(config)
    if library not in names:
        raise RunContextError(f"library {library!r} is not in config key libraries "
                              f"(sublibrary_name values: {', '.join(names)})")
    # cell_calling_options refuses invalid keys, including both of
    # expected_cells_per_sublibrary and max_cells_per_sublibrary.
    options = pipeline_config.cell_calling_options(config)
    if options["expected_cells_per_sublibrary"] is not None:
        return gex_cell_calling.BOUND_SOURCE_EXPECTED
    if options["max_cells_per_sublibrary"] is not None:
        return gex_cell_calling.BOUND_SOURCE_MAX
    if pipeline_config.loaded_cells(config, library) is not None:
        return gex_cell_calling.BOUND_SOURCE_LOADED
    if options["cell_umi_threshold"] is None:
        text = missing_bound_text(library)
        if pipeline_config.auto_detect_options(config)["on_missing_cell_bound"] == "error":
            raise RunContextError(text + " (auto_detect.on_missing_cell_bound: warn runs without a bound)")
        print(f"{log_prefix} warning: {text}; the cell call runs with no rank bound "
              "(auto_detect.on_missing_cell_bound: warn)", flush=True)
    return gex_cell_calling.BOUND_SOURCE_NONE


def sample_cell_bounds(layout, library: str, options: Mapping, loaded: int | None) -> dict:
    """``{sample: gex_cell_calling.CellBounds}`` of ``library``: the rank bounds
    the cell call uses (``options``: ``pipeline_config.cell_calling_options``;
    ``loaded``: ``pipeline_config.loaded_cells``). No missing-bound rule here."""
    bounds = {}
    for sample, winds in layout.samples.items():
        try:
            bounds[sample] = gex_cell_calling.sample_bounds(
                expected_cells=options["expected_cells_per_sublibrary"],
                max_cells=options["max_cells_per_sublibrary"],
                loaded_cells=loaded,
                sample_wells=len(winds),
                round1_wells=layout.round1_denominator(),
                all_sample_wells=len(layout.allowed_round1_winds()),
                scale_by_sample_wells=options["scale_by_sample_wells"],
            )
        except ValueError as error:
            raise RunContextError(
                f"library {library}, sample {sample}: the cell bound cannot be set: {error}") from None
    return bounds


def library_cell_bound(config: Mapping, layout, library: str) -> tuple[int | None, str]:
    """``(bound, source)``: the library's cell bound for the pairing checks A8b
    and B4, the sum over its samples of the rank bound the cell call uses
    (``sample_cell_bounds``), and the ``gex_cell_calling.BOUND_SOURCE_*`` that
    set it. ``(None, BOUND_SOURCE_NONE)`` when a sample has no bound."""
    bounds = sample_cell_bounds(layout, library, pipeline_config.cell_calling_options(config),
                                pipeline_config.loaded_cells(config, library))
    if not bounds or any(value.max_cells is None for value in bounds.values()):
        return None, gex_cell_calling.BOUND_SOURCE_NONE
    sources = sorted({value.max_cells_source for value in bounds.values()})
    return int(sum(value.max_cells for value in bounds.values())), ",".join(sources)


def _bounds(config, layout, library: str, options: Mapping, loaded: int | None,
            auto: Mapping) -> dict:
    bounds = sample_cell_bounds(layout, library, options, loaded)
    unbounded = [name for name, value in bounds.items()
                 if value.max_cells_source == gex_cell_calling.BOUND_SOURCE_NONE]
    if unbounded and options["cell_umi_threshold"] is None:
        # The rule of check_cell_bound, with the samples named.
        text = missing_bound_text(library, unbounded)
        if auto["on_missing_cell_bound"] == "error":
            raise RunContextError(text + " (auto_detect.on_missing_cell_bound: warn runs without a bound)")
        print(f"[cell_calling] warning: {text}; running with no rank bound "
              "(auto_detect.on_missing_cell_bound: warn)")
    return bounds


def build_run_context(config: Mapping, config_path, library: str, *,
                      check_settings: bool = True, head_sha256: bool = False) -> GexRunContext:
    """Build the counting context of ``library`` from its run definition and the config.

    Config problems raise ``RunContextError`` (a ``pipeline_config.ConfigError``)
    naming the key. ``check_settings`` compares the settings identity recorded
    by preprocessing with the current config and requires a matching
    ``process/preprocess.complete.json`` (check B5, `check_preprocess_complete`;
    ``head_sha256`` also re-hashes ``barcode_head.fastq.gz``). The
    ``gex_output.gene_names`` style is checked against the reference here, so a
    symbol clash across genomes stops the run before any read is processed.
    """
    reject_existing_alignment(config)
    names = pipeline_config.library_names(config)
    if library not in names:
        raise RunContextError(f"library {library!r} is not in config key libraries "
                              f"(sublibrary_name values: {', '.join(names)})")
    out_dir = gex_alignment.library_output_dir(config, config_path, library)
    process = out_dir / "process"
    vintage = barcode_layout.process_vintage(process)
    if vintage != gex_alignment.NATIVE:
        raise RunContextError(
            f"{process} was written by the Parse-based pipeline (run_proc_def.json); legacy "
            "directories are not resumable for Step 1a/1b. Point paths.output_dir at a new "
            f"directory ({pipeline_config.MIGRATION_GUIDE})")
    definition = barcode_layout.read_run_definition(process)
    if definition["library"] != library or definition["arm"] != "gex":
        raise RunContextError(
            f"{process / barcode_layout.RUN_DEFINITION_NAME} belongs to library "
            f"{definition['library']!r}, arm {definition['arm']!r}; expected {library!r}, gex")
    layout = barcode_layout.layout_from_run_definition(process)
    if check_settings:
        current = gex_alignment.settings_identity(config, config_path, library)
        if definition["settings_identity"] != current:
            raise RunContextError(
                f"library {library}: the settings identity recorded by preprocessing in "
                f"{process / barcode_layout.RUN_DEFINITION_NAME} differs from the current config "
                "(gex_alignment, gex_decontamination, barcode_layout, barcode_decoding.gex, "
                "cell_calling or paths.genome_dir changed). Rerun Step 1a in a new paths.output_dir")
        # Check B5: preprocessing finished (its B checks passed) for these settings.
        preprocess_record = check_preprocess_complete(
            process, library, current, layout_identity=layout.layout_identity, head_sha256=head_sha256)
    else:
        preprocess_record = {}
    genome = gex_alignment.genome_dir(config, config_path)
    gex_alignment.check_run_definition_genome(config, config_path, process)
    reference = gex_reference.load_gex_reference(genome)
    recorded = definition["genome"].get("reference_identity")
    if reference.identity != recorded:
        raise RunContextError(
            f"the GEX reference in paths.genome_dir ({genome}) has identity {reference.identity}, "
            f"but preprocessing recorded {recorded}; the reference changed. Rerun Step 1a")
    gene_style = pipeline_config.gex_output_options(config)["gene_names"]
    check_gene_names(reference, gene_style)
    options = pipeline_config.cell_calling_options(config)
    auto = pipeline_config.auto_detect_options(config)
    loaded = pipeline_config.loaded_cells(config, library)
    loading_check = gex_cell_calling.config_loading_check(
        loaded, layout.barcode_space(),
        min_combinations_per_loaded_cell=auto["min_combinations_per_loaded_cell"])
    if loading_check["status"] == gex_cell_calling.STATUS_ERROR:
        raise RunContextError(f"library {library}: {loading_check['message']}; "
                              f"{loading_check['remedy']}")
    if loading_check["status"] == gex_cell_calling.STATUS_WARN:
        print(f"[cell_calling] warning: library {library}: {loading_check['message']}")
    bounds = _bounds(config, layout, library, options, loaded, auto)
    return GexRunContext(
        library=library,
        out_dir=str(out_dir),
        layout=layout,
        reference=reference,
        thresholds=Thresholds(),
        position=names.index(library),
        run_definition=definition,
        cell_options=dict(options),
        auto_detect=dict(auto),
        loaded_cells=loaded,
        bounds=bounds,
        loading_check=_jsonable(loading_check),
        gene_names=gene_style,
        config=config,
        config_path=str(config_path),
        preprocess_record=preprocess_record,
    )
