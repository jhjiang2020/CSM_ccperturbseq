#!/usr/bin/env python3
"""Pipeline configuration: loading, key validation and legacy translation.

Implements DESIGN.md section 10 of the native GEX arm (v3.0), with the config
keys of sections 4.2 (``barcode_layout``, ``libraries[]``), 5.1
(``barcode_decoding`` and the ``DecoderProfile``), 7.5 (``cell_calling``),
7.6 (``gex_output``) and 8 (``auto_detect``).

This module is the only place where the legacy keys are read:

* ``splitpipe.kit`` / ``splitpipe.chemistry`` / ``splitpipe.sample_wells`` and
  ``libraries[].sample_name`` become a ``barcode_layout`` block and one sample
  per library (less that library's ``excluded_round1_wells``, DESIGN.md
  section 18.1);
* ``barcode_extraction.bc_max_edit_dist`` / ``min_r1_length`` /
  ``min_r2_length`` become ``barcode_decoding.grna.*``;
* ``gex_alignment.kallisto.cell_umi_threshold`` becomes
  ``cell_calling.cell_umi_threshold``.

No cell number is ever derived from the kit (DESIGN.md section 15): the rank
bound of the cell call comes from the loaded cells the user declares
(``libraries[].loaded_cells`` or ``cell_calling.loaded_cells_per_sublibrary``)
or from one of the two explicit ``cell_calling`` keys.

Every public accessor accepts the raw config (as returned by
:func:`load_config`) or an already translated one; translation is idempotent.
Each legacy key produces one :class:`LegacyConfigWarning` per process.
"""

from __future__ import annotations

import copy
import dataclasses
import difflib
import os
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping

import yaml

# Fall back to the bare name only when the sibling itself is what is missing; a
# sibling whose own import fails keeps its real error.
try:
    from scripts.barcode_sets import DEFAULT_SET_DIRS_RELATIVE, repository_root
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_sets"):
        raise
    from barcode_sets import DEFAULT_SET_DIRS_RELATIVE, repository_root

# Marker written by translate_legacy; never valid in a config file.
TRANSLATION_KEY = "_legacy_translation"

BARCODE_LAYOUT_KEYS = (
    "schema",
    "read_structure",
    "round1",
    "round2",
    "round3",
    "samples",
    "min_hamming",
    "restrict_to_declared_wells",
    "accept_unpinned_stock",
)
ROUND_BLOCK_KEYS = {
    "round1": ("sets",),
    "round2": ("sets", "wells"),
    "round3": ("sets", "wells"),
}
READ_STRUCTURE_KEYS = ("umi", "bc1", "bc2", "bc3", "linkers", "star_clip3p")
LINKER_KEYS = ("span", "sequence")
LIBRARY_KEYS = (
    "sublibrary_name",
    "gex_prefix",
    "grna_prefix",
    "sample_name",
    "samples",
    "gex_fastqs",
    "grna_fastqs",
    "loaded_cells",
    "excluded_round1_wells",
)
FASTQ_ENTRY_KEYS = ("r1", "r2")
# libraries[].excluded_round1_wells (B2C section 3.5): Round-1 wells that were
# loaded but belong to no sample of this run, with a free-text reason.
EXCLUDED_WELLS_KEYS = ("wells", "reason")

ARMS = ("gex", "grna")
DECODING_KEYS = (
    "mode",
    "max_distance",
    "calibration",
    "min_cdna_length",
    "min_barcode_read_length",
    "min_posterior",
    "e_chem",
    "junk_rate",
    "alpha",
    "prior_min_count",
)
CALIBRATION_KEYS = ("first_record", "n_records", "fallback_head")
DECODING_MODES = ("parity", "quality")
PARITY_MAX_DISTANCES = (0, 1, 2)

# Defaults reproduce Parse 1.6.4 preprocess (gex) and today's Step 2 (grna).
# gex min_barcode_read_length defaults to the read-structure length.
DECODING_DEFAULTS: dict[str, dict[str, Any]] = {
    "gex": {
        "mode": "parity",
        "max_distance": 2,
        "calibration": {
            "first_record": 2_999_999,
            "n_records": 1_000_000,
            "fallback_head": True,
        },
        "min_cdna_length": 45,
        "min_barcode_read_length": None,
    },
    "grna": {
        "mode": "parity",
        "max_distance": 1,
        "calibration": {"first_record": 0, "n_records": 200_000, "fallback_head": False},
        "min_cdna_length": 20,
        "min_barcode_read_length": 50,
    },
}
QUALITY_DEFAULTS: dict[str, Any] = {
    "min_posterior": 0.99,
    "e_chem": 0.004,
    "junk_rate": 0.15,
    "alpha": 0.0,
    "prior_min_count": None,
}

# barcode_extraction.<legacy> -> barcode_decoding.grna.<new>
LEGACY_DECODING_KEYS = {
    "bc_max_edit_dist": "max_distance",
    "min_r1_length": "min_cdna_length",
    "min_r2_length": "min_barcode_read_length",
}

CELL_CALLING_DEFAULTS: dict[str, Any] = {
    "input_min_tscp": 1,
    "expected_cells_per_sublibrary": None,
    "max_cells_per_sublibrary": None,
    "loaded_cells_per_sublibrary": None,
    "scale_by_sample_wells": True,
    "cell_umi_threshold": None,
}

# Guide steps (B2C sections 4.2 and 4.3; DESIGN.md section 18, item 6).
MIN_READS_PER_UMI_CHOICES = (1, 2)
GRNA_MATCHING_COMPAT_CHOICES = ("v2_1",)

GEX_OUTPUT_DEFAULTS: dict[str, Any] = {"gene_names": "symbol"}
GENE_NAME_STYLES = ("symbol", "symbol_genome")

# gex_alignment.kallisto.max_genes_per_molecule (DESIGN.md D22, ruling of
# 2026-12-26): kallisto fractional route only. A molecule with more candidate
# genes is written to no gene; 0 turns the cap off. Off by default under
# grna_matching.compat: v2_1 (the parity/compat form) when the key is absent.
MAX_GENES_PER_MOLECULE_KEY = "max_genes_per_molecule"
MAX_GENES_PER_MOLECULE_DEFAULT = 1000
MAX_GENES_PER_MOLECULE_OFF = 0

# auto_detect keys: (default, kind). Kinds: bool; choice (error | warn);
# fraction (0..1); positive (number > 0); count (integer >= 0); arm_fractions
# ({gex, grna} of fractions); fraction_range ([low, high] of fractions, low <=
# high; returned as a tuple); stop_loss (number from 0.01 to 1). Defaults are those of DESIGN.md section 8, the
# loading checks of section 15.7 and the levels of B2C sections 3.2, 3.3 and 5.
AUTO_DETECT_SPEC: dict[str, tuple[Any, str]] = {
    "enabled": (True, "bool"),
    "on_mismatch": ("error", "choice"),
    "allow_small_input": (False, "bool"),
    "on_missing_cell_bound": ("error", "choice"),
    "on_cell_bound": ("error", "choice"),
    # read sample
    "sample_head_records": (100_000, "count"),
    "sample_window_first_record": (3_000_000, "count"),
    "sample_window_records": (300_000, "count"),
    "other_pair_records": (20_000, "count"),
    "min_lane_correlation": (0.8, "fraction"),
    # A1b lanes of one library agree (amended after wave 1): distance within
    # lane_noise_factor x the sampling-noise distance, or correlation with a
    # first pair whose index of dispersion is at least lane_min_dispersion
    "lane_noise_factor": (2.0, "positive"),
    "lane_min_dispersion": (3.0, "positive"),
    "min_expected_exact_per_barcode": (50, "count"),
    # occupancy levels
    "occupancy_top_fraction": (0.05, "fraction"),
    "occupied_fraction": (0.10, "fraction"),
    "empty_fraction": (0.01, "fraction"),
    # A2/A3 read roles and structure, A7 orientation
    "min_linker_score": (0.20, "fraction"),
    "min_linker_ratio": (3.0, "positive"),
    "min_barcode_read_length_fraction": (0.9, "fraction"),
    "min_cdna_length_fraction": (0.5, "fraction"),
    "min_orientation_ratio": (3.0, "positive"),
    # A4 declared sets, A4b unexplained abundant barcodes
    "min_set_occupied_fraction": (0.05, "fraction"),
    "hamming1_abundance_ratio": (20.0, "positive"),
    # A8b and B4 pairing checks: error rate shared by the two guide sets of the
    # declared pairing (evidence level ln(2 / pairing_alpha)); comparisons with
    # the other libraries of the run are judged at pairing_alpha / (2 x their
    # number). A probability in (0, 0.05].
    "pairing_alpha": (0.001, "pairing_alpha"),
    # Retired (RETIRED_PAIRING_KEYS): the chance-corrected share levels of A8b
    # and B4. Accepted and recorded with the old fields; they decide nothing.
    "min_arm_concordance": (0.30, "fraction"),
    "warn_arm_concordance": (0.50, "fraction"),
    # A9 arm identity: the gRNA TSO (edit distance <= grna_tso_max_edit) at
    # grna_tso_offset +- grna_tso_offset_tolerance of the cDNA read
    "max_gex_grna_tso_fraction": (0.5, "fraction"),
    "min_grna_tso_fraction": (0.2, "fraction"),
    "grna_tso_offset": (7, "count"),
    "grna_tso_offset_tolerance": (1, "count"),
    "grna_tso_max_edit": (3, "count"),
    # B1 valid-barcode fraction
    "min_valid_fraction": ({"gex": 0.30, "grna": 0.60}, "arm_fractions"),
    "min_round_exact_fraction": (0.30, "fraction"),
    "warn_round_exact_fraction": (0.50, "fraction"),
    "max_baseline_drop": (0.10, "fraction"),
    # B2 off-layout reads
    "max_offlayout_fraction": (0.01, "fraction"),
    "warn_offlayout_fraction": (0.001, "fraction"),
    # Retired (RETIRED_PAIRING_KEYS): the B4 levels of the chance-corrected
    # shares and the ranked-barcode floor. Accepted and recorded; they decide
    # nothing (B4 judges on the evidence at pairing_alpha).
    "min_overlap_fraction": (0.30, "fraction"),
    "min_arm_overlap": (0.5, "fraction"),
    "min_arm_overlap_barcodes": (100, "count"),
    "max_calibration_overlap": (0.90, "fraction"),
    # B6 alignment
    "min_unique_map_fraction": (0.10, "fraction"),
    "warn_unique_map_fraction": (0.33, "fraction"),
    # B6 gene contigs (DESIGN.md 18.2 item 1): share of mapped reads on contigs
    # of the gene table; error below min_contig_fraction, warning below
    # warn_contig_fraction
    "min_contig_fraction": (0.50, "fraction"),
    "warn_contig_fraction": (0.90, "fraction"),
    "min_valid_barcode_reads": (50_000, "count"),
    # B3 cell calling: relative change of the call when the rank bound is
    # doubled (B2C section 3.2), and comparison-rule disagreement (section 3.3)
    "cell_bound_change_warn": (0.06, "fraction"),
    "cell_bound_change_error": (0.12, "fraction"),
    "cell_rule_disagreement": (0.15, "fraction"),
    # B3 second clause: called cells per Round-1 well above this factor x the
    # declared loaded cells per well (warning)
    "cells_per_well_gross_factor": (3.0, "positive"),
    # Barcode evidence labels (B2C section 5)
    "max_guide_not_called_fraction": (0.25, "fraction"),
    "max_copy_fraction": (0.20, "fraction"),
    # Cell loading (DESIGN.md section 15.7)
    "min_combinations_per_loaded_cell": (5.0, "positive"),
    "called_over_loaded_range": ((0.10, 0.90), "fraction_range"),
    # Guide-layout checks (scripts/guide_layout.py): a measured layout whose loss
    # on both measures (usable and exact reads) is at least this stops the run;
    # 0.01-1, and 1 means the measured loss never stops a run.
    "guide_layout_stop_loss": (0.5, "stop_loss"),
}
ON_PROBLEM_CHOICES = ("error", "warn")
# auto_detect keys of the share-based pairing rules that A8b and B4 no longer
# read for a decision: accepted, recorded, one notice per process when set.
RETIRED_PAIRING_KEYS = ("min_arm_concordance", "warn_arm_concordance", "min_overlap_fraction",
                        "min_arm_overlap", "min_arm_overlap_barcodes")
MAX_PAIRING_ALPHA = 0.05

MIGRATION_GUIDE = "docs/MIGRATING_TO_V3.md"


class ConfigError(ValueError):
    """The pipeline config is invalid; the message names the key and the remedy."""


class LegacyConfigWarning(UserWarning):
    """A deprecated config key was read and translated."""


@dataclass(frozen=True)
class DecoderProfile:
    """Resolved ``barcode_decoding.<arm>`` settings (DESIGN.md section 5.1)."""

    arm: str
    mode: str
    max_distance: int
    calibration_first_record: int
    calibration_n_records: int
    calibration_fallback_head: bool
    min_cdna_length: int
    min_barcode_read_length: int
    min_posterior: float
    e_chem: tuple[float, float, float]
    junk_rate: float
    alpha: float
    prior_min_count: int | None

    def to_dict(self) -> dict[str, Any]:
        """JSON-ready mapping of every field (written to the run definition)."""
        fields = dataclasses.asdict(self)
        fields["e_chem"] = list(self.e_chem)
        return fields


_WARNED_KEYS: set[str] = set()


def reset_legacy_warnings() -> None:
    """Forget which legacy keys were already reported (for tests)."""
    _WARNED_KEYS.clear()


def _warn_legacy(key: str, replacement: str) -> None:
    if key in _WARNED_KEYS:
        return
    _WARNED_KEYS.add(key)
    warnings.warn(
        f"config key {key} is deprecated: {replacement} (see {MIGRATION_GUIDE})",
        LegacyConfigWarning,
        stacklevel=4,
    )


# --------------------------------------------------------------------------
# Small validation helpers
# --------------------------------------------------------------------------


def _mapping(value: Any, key: str, *, optional: bool = False) -> Mapping:
    """Return ``value`` as a mapping; ``None`` is an empty mapping when optional."""
    if value is None and optional:
        return {}
    if not isinstance(value, Mapping):
        raise ConfigError(
            f"config key {key} must be a mapping, got {type(value).__name__}"
        )
    return value


def _unknown_keys(block: Mapping, allowed: tuple[str, ...], key: str) -> None:
    for name in block:
        if not isinstance(name, str):
            raise ConfigError(
                f"config key {key} has a non-string key {name!r}; quote it in the YAML"
            )
        if name not in allowed:
            close = difflib.get_close_matches(name, allowed, n=1)
            hint = f" Did you mean {close[0]!r}?" if close else ""
            raise ConfigError(
                f"config key {key}.{name} is not recognised (allowed: "
                f"{', '.join(allowed)}).{hint}"
            )


def _is_integer(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _is_number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _integer(value: Any, key: str, *, minimum: int) -> int:
    if not _is_integer(value) or value < minimum:
        raise ConfigError(
            f"config key {key} must be an integer of at least {minimum}, got {value!r}"
        )
    return value


def _boolean(value: Any, key: str) -> bool:
    if not isinstance(value, bool):
        raise ConfigError(f"config key {key} must be true or false, got {value!r}")
    return value


def _fraction(value: Any, key: str) -> float:
    if not _is_number(value) or not 0.0 <= value <= 1.0:
        raise ConfigError(
            f"config key {key} must be a number between 0 and 1, got {value!r}"
        )
    return float(value)


def _choice(value: Any, key: str, choices: tuple[str, ...]) -> str:
    if value not in choices:
        raise ConfigError(
            f"config key {key} must be one of {', '.join(choices)}; got {value!r}"
        )
    return value


# --------------------------------------------------------------------------
# Libraries
# --------------------------------------------------------------------------


def _libraries(cfg: Mapping) -> list[Mapping]:
    libraries = cfg.get("libraries")
    if not isinstance(libraries, list) or not libraries:
        raise ConfigError("config key libraries must be a non-empty list of mappings")
    for index, entry in enumerate(libraries):
        _mapping(entry, f"libraries[{index}]")
        name = entry.get("sublibrary_name")
        if not isinstance(name, str) or not name:
            raise ConfigError(
                f"config key libraries[{index}].sublibrary_name must be a non-empty string"
            )
    return libraries


def library_names(cfg: Mapping) -> list[str]:
    """``libraries[].sublibrary_name`` in config order (the order is a contract)."""
    return [entry["sublibrary_name"] for entry in _libraries(cfg)]


def library_entry(cfg: Mapping, library: str) -> Mapping:
    """The ``libraries[]`` entry whose ``sublibrary_name`` is ``library``."""
    for entry in _libraries(cfg):
        if entry["sublibrary_name"] == library:
            return entry
    raise ConfigError(
        f"library {library!r} is not in config key libraries "
        f"(sublibrary_name values: {', '.join(library_names(cfg))})"
    )


def _validate_excluded_wells(block: Any, key: str) -> None:
    """Shape of ``libraries[].excluded_round1_wells``: ``{wells, reason}``.

    The well specification itself is expanded by ``barcode_layout.load_layout``.
    """
    block = _mapping(block, key)
    _unknown_keys(block, EXCLUDED_WELLS_KEYS, key)
    wells = block.get("wells")
    if not isinstance(wells, (str, Mapping)) or not wells:
        raise ConfigError(
            f"config key {key}.wells must be a well specification such as 'A1' (or a "
            f"mapping {{set_id: spec}} when Round 1 has several sets); got {wells!r}"
        )
    reason = block.get("reason")
    if not isinstance(reason, str) or not reason.strip():
        raise ConfigError(
            f"config key {key}.reason must be a non-empty text saying why the wells "
            "are left out of every sample (for example 'other cell type, not in this run')"
        )


def _validate_libraries(cfg: Mapping) -> None:
    libraries = _libraries(cfg)
    for index, entry in enumerate(libraries):
        key = f"libraries[{index}]"
        _unknown_keys(entry, LIBRARY_KEYS, key)
        if entry.get("samples") is not None:
            _mapping(entry["samples"], f"{key}.samples")
        if entry.get("loaded_cells") is not None:
            _integer(entry["loaded_cells"], f"{key}.loaded_cells", minimum=1)
        if entry.get("excluded_round1_wells") is not None:
            _validate_excluded_wells(entry["excluded_round1_wells"], f"{key}.excluded_round1_wells")
        for arm_key in ("gex_fastqs", "grna_fastqs"):
            pairs = entry.get(arm_key)
            if pairs is None:
                continue
            if not isinstance(pairs, list) or not pairs:
                raise ConfigError(
                    f"config key {key}.{arm_key} must be a non-empty list of {{r1, r2}}"
                )
            for position, pair in enumerate(pairs):
                pair_key = f"{key}.{arm_key}[{position}]"
                _unknown_keys(_mapping(pair, pair_key), FASTQ_ENTRY_KEYS, pair_key)
                for mate in FASTQ_ENTRY_KEYS:
                    if not isinstance(pair.get(mate), str) or not pair[mate]:
                        raise ConfigError(f"config key {pair_key}.{mate} must be a path")
    for field in ("sublibrary_name", "gex_prefix", "grna_prefix"):
        seen: dict[str, int] = {}
        for index, entry in enumerate(libraries):
            value = entry.get(field)
            if value is None:
                continue
            if not isinstance(value, str):
                # sublibrary_name is checked by _libraries; this is a prefix.
                raise ConfigError(
                    f"config key libraries[{index}].{field} must be one FASTQ name "
                    f"prefix written as a string, got {type(value).__name__}; quote "
                    "a numeric prefix, and list several files under "
                    f"libraries[{index}].{field.replace('_prefix', '_fastqs')}"
                )
            if value in seen:
                raise ConfigError(
                    f"config key libraries[{index}].{field} repeats libraries"
                    f"[{seen[value]}].{field} ({value!r}); each library needs its own"
                )
            seen[value] = index


# --------------------------------------------------------------------------
# Block validation
# --------------------------------------------------------------------------


def _legacy_layout_keys(cfg: Mapping) -> list[str]:
    """Dotted names of the legacy layout keys that are set in ``cfg``."""
    present = []
    splitpipe = cfg.get("splitpipe")
    if isinstance(splitpipe, Mapping):
        present.extend(
            f"splitpipe.{key}"
            for key in ("kit", "chemistry", "sample_wells")
            if splitpipe.get(key) is not None
        )
    libraries = cfg.get("libraries")
    if isinstance(libraries, list):
        present.extend(
            f"libraries[{index}].sample_name"
            for index, entry in enumerate(libraries)
            if isinstance(entry, Mapping) and entry.get("sample_name") is not None
        )
    return present


def _check_layout_forms(cfg: Mapping, where: str) -> None:
    if "barcode_layout" not in cfg:
        return
    legacy = _legacy_layout_keys(cfg)
    if legacy:
        raise ConfigError(
            f"{where}: the config has both a barcode_layout block and the legacy "
            f"keys {', '.join(legacy)}. Keep one form: remove the legacy keys (samples "
            f"are named under barcode_layout.samples), see {MIGRATION_GUIDE}"
        )


def _validate_barcode_layout_block(block: Any) -> None:
    block = _mapping(block, "barcode_layout")
    _unknown_keys(block, BARCODE_LAYOUT_KEYS, "barcode_layout")
    for round_key, allowed in ROUND_BLOCK_KEYS.items():
        if round_key not in block:
            continue
        round_block = _mapping(block[round_key], f"barcode_layout.{round_key}")
        if round_key == "round1" and "wells" in round_block:
            raise ConfigError(
                "config key barcode_layout.round1.wells is not accepted: the Round-1 "
                "expectation is the union of the sample wells (barcode_layout.samples)"
            )
        _unknown_keys(round_block, allowed, f"barcode_layout.{round_key}")
    structure = block.get("read_structure")
    if isinstance(structure, Mapping):
        _unknown_keys(structure, READ_STRUCTURE_KEYS, "barcode_layout.read_structure")
        linkers = structure.get("linkers")
        if isinstance(linkers, list):
            for index, linker in enumerate(linkers):
                key = f"barcode_layout.read_structure.linkers[{index}]"
                _unknown_keys(_mapping(linker, key), LINKER_KEYS, key)
    if block.get("samples") is not None:
        _mapping(block["samples"], "barcode_layout.samples")


def validate_blocks(cfg: Mapping) -> None:
    """Raise :class:`ConfigError` on unknown keys or invalid values.

    Covers ``barcode_layout``, ``barcode_decoding``, ``auto_detect``,
    ``cell_calling``, ``gex_output``, ``paths.barcode_set_dirs``, every
    ``libraries[]`` entry, and the two guide-step keys
    ``guide_assignment.min_reads_per_umi`` and ``grna_matching.compat``, and the
    kallisto gene cap ``gex_alignment.kallisto.max_genes_per_molecule``; rejects
    a config that carries both layout forms. Other keys of other sections are
    not inspected. Well specifications, set ids and names are checked by
    ``barcode_layout.load_layout``.
    """
    _mapping(cfg, "(top level)")
    if "barcode_layout" in cfg:
        _validate_barcode_layout_block(cfg["barcode_layout"])
    if TRANSLATION_KEY not in cfg:
        _check_layout_forms(cfg, "config")
    decoding = _mapping(cfg.get("barcode_decoding"), "barcode_decoding", optional=True)
    _unknown_keys(decoding, ARMS, "barcode_decoding")
    for arm in ARMS:
        _resolve_profile(arm, decoding.get(arm), structure_length=0)
    _resolve_auto_detect(cfg.get("auto_detect"))
    cell_calling = _resolve_cell_calling(cfg.get("cell_calling"))
    _resolve_gex_output(cfg.get("gex_output"))
    kallisto_gene_cap(cfg)
    _configured_set_dirs(cfg)
    if "libraries" in cfg:
        _validate_libraries(cfg)
        _check_loaded_cells_names(cell_calling["loaded_cells_per_sublibrary"], cfg)
    guide_options(cfg)


def load_config(path: str | os.PathLike) -> dict:
    """Read a pipeline config, validate its blocks and return it untranslated."""
    with open(path, encoding="utf-8") as handle:
        cfg = yaml.safe_load(handle)
    if not isinstance(cfg, dict):
        raise ConfigError(f"{path}: the config must be a YAML mapping")
    if TRANSLATION_KEY in cfg:
        raise ConfigError(
            f"{path}: the key {TRANSLATION_KEY} is reserved for the pipeline; remove it"
        )
    try:
        validate_blocks(cfg)
    except ConfigError as error:
        raise ConfigError(f"{path}: {error}") from None
    return cfg


# --------------------------------------------------------------------------
# Legacy translation
# --------------------------------------------------------------------------


def _barcode_layout_module():
    """``barcode_layout``, imported on first use because it imports this module."""
    try:
        import scripts.barcode_layout as module
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.barcode_layout"):
            raise
        import barcode_layout as module
    return module


def chemistry_number(value: Any) -> int:
    """Chemistry 1, 2 or 3 from ``v1|v2|v3|1|2|3`` (1 and 2 share preset ``v2``)."""
    text = str(value).strip().lower()
    if text.startswith("v"):
        text = text[1:]
    if text not in ("1", "2", "3") or isinstance(value, bool):
        raise ConfigError(
            f"chemistry must be one of v1, v2, v3, 1, 2, 3 (config key "
            f"splitpipe.chemistry); got {value!r}"
        )
    return int(text)


def _legacy_sample_wells_less_excluded(
    entry: Mapping,
    index: int,
    wells: list[tuple[int, str]],
    round1_set: str,
    where: str,
) -> list[tuple[int, str]]:
    """``splitpipe.sample_wells`` of one library without its excluded wells.

    DESIGN.md section 18.1: in a legacy config a library's
    ``excluded_round1_wells`` are taken out of that library's one sample, so
    the layout holds them as excluded wells and in no sample. The excluded
    block itself is kept as written; ``barcode_layout.load_layout`` checks it
    against the real Round-1 set.
    """
    block = entry.get("excluded_round1_wells")
    if block is None:
        return wells
    key = f"libraries[{index}].excluded_round1_wells"
    _validate_excluded_wells(block, key)
    spec = block["wells"]
    if isinstance(spec, Mapping):
        if set(spec) != {round1_set}:
            raise ConfigError(
                f"{where}: config key {key}.wells: Round 1 of splitpipe.kit has the one "
                f"set {round1_set}; write the wells as a plain specification such as 'A1' "
                f"(or a mapping with the one key {round1_set}); got keys {sorted(map(str, spec))}"
            )
        spec = spec[round1_set]
    plates = max(4, max(plate for plate, _ in wells))
    try:
        excluded = set(_barcode_layout_module().parse_wells_on_grid(spec, plates))
    except ConfigError as error:
        raise ConfigError(f"{where}: config key {key}.wells: {error}") from None
    remaining = [well for well in wells if well not in excluded]
    if not remaining:
        raise ConfigError(
            f"{where}: config key {key}.wells excludes every well of sample "
            f"{entry.get('sample_name')!r} of library {entry.get('sublibrary_name')!r} "
            "(splitpipe.sample_wells); a library needs at least one sample well"
        )
    return remaining


def _translate_layout(cfg: Mapping, out: dict, where: str) -> dict | None:
    barcode_layout = _barcode_layout_module()
    LEGACY_KIT_SETS = barcode_layout.LEGACY_KIT_SETS
    LEGACY_TWO_ROUND_KITS = barcode_layout.LEGACY_TWO_ROUND_KITS

    _check_layout_forms(cfg, where)
    if "barcode_layout" in cfg or not _legacy_layout_keys(cfg):
        return None

    splitpipe = _mapping(cfg.get("splitpipe"), "splitpipe", optional=True)
    for key in ("kit", "chemistry", "sample_wells"):
        if splitpipe.get(key) is None:
            raise ConfigError(
                f"{where}: config key splitpipe.{key} is missing. A config without a "
                "barcode_layout block needs splitpipe.kit, splitpipe.chemistry and "
                "splitpipe.sample_wells (or write a barcode_layout block, see "
                f"{MIGRATION_GUIDE})"
            )
    libraries = _libraries(cfg)
    for index, entry in enumerate(libraries):
        name = entry.get("sample_name")
        if not isinstance(name, str) or not name:
            raise ConfigError(
                f"{where}: config key libraries[{index}].sample_name must be a "
                "non-empty string in a config without a barcode_layout block"
            )
        if entry.get("samples") is not None:
            raise ConfigError(
                f"{where}: config key libraries[{index}].samples needs a "
                "barcode_layout block; a legacy config names its one sample with "
                "sample_name"
            )

    kit_text = str(splitpipe["kit"]).strip().replace("-", "_")
    known_kits = {name.lower(): name for name, _ in LEGACY_KIT_SETS} | {
        name.lower(): name for name in LEGACY_TWO_ROUND_KITS
    }
    kit = known_kits.get(kit_text.lower())
    chemistry = chemistry_number(splitpipe["chemistry"])
    if kit in LEGACY_TWO_ROUND_KITS:
        raise ConfigError(
            f"{where}: splitpipe.kit {kit} defines samples by two barcode rounds, "
            "which the legacy translation does not cover. Write an explicit "
            f"barcode_layout block (see {MIGRATION_GUIDE})"
        )
    if kit is None or (kit, chemistry) not in LEGACY_KIT_SETS:
        supported = ", ".join(f"{name} v{chem}" for name, chem in sorted(LEGACY_KIT_SETS))
        raise ConfigError(
            f"{where}: splitpipe.kit {splitpipe['kit']!r} with chemistry "
            f"{splitpipe['chemistry']!r} is not a known kit (supported: {supported}). "
            "Write an explicit barcode_layout block for other designs"
        )
    try:
        wells = barcode_layout.parse_legacy_wells(str(splitpipe["sample_wells"]))
    except ConfigError as error:
        raise ConfigError(f"{where}: config key splitpipe.sample_wells: {error}") from None
    spec = ",".join(
        well if plate == 1 else f"p{plate}.{well}" for plate, well in wells
    )

    for key in ("kit", "chemistry", "sample_wells"):
        _warn_legacy(f"splitpipe.{key}", "write a barcode_layout block")
    _warn_legacy(
        "libraries[].sample_name",
        "name samples under barcode_layout.samples or libraries[].samples",
    )

    round1, round2, round3 = LEGACY_KIT_SETS[(kit, chemistry)]
    out["barcode_layout"] = {
        "schema": 1,
        "read_structure": "v3" if chemistry == 3 else "v2",
        "round1": {"sets": [round1]},
        "round2": {"sets": [round2]},
        "round3": {"sets": [round3]},
    }
    for index, entry in enumerate(out["libraries"]):
        own_wells = _legacy_sample_wells_less_excluded(
            entry, index, wells, round1, where
        )
        entry["samples"] = {
            entry["sample_name"]: spec
            if own_wells == wells
            else ",".join(
                well if plate == 1 else f"p{plate}.{well}" for plate, well in own_wells
            )
        }
    return {
        "kit": kit,
        "chemistry": chemistry,
        "sample_wells": str(splitpipe["sample_wells"]),
    }


def _translate_decoding(cfg: Mapping, out: dict, where: str) -> list[str]:
    extraction = cfg.get("barcode_extraction")
    if not isinstance(extraction, Mapping):
        return []
    configured = _mapping(cfg.get("barcode_decoding"), "barcode_decoding", optional=True)
    configured_grna = _mapping(
        configured.get("grna"), "barcode_decoding.grna", optional=True
    )
    translated = []
    for legacy, new in LEGACY_DECODING_KEYS.items():
        if extraction.get(legacy) is None:
            continue
        if new in configured_grna:
            raise ConfigError(
                f"{where}: both barcode_extraction.{legacy} and its replacement "
                f"barcode_decoding.grna.{new} are set; remove barcode_extraction.{legacy}"
            )
        decoding = out.get("barcode_decoding")
        if not isinstance(decoding, dict):
            decoding = out["barcode_decoding"] = {}
        if not isinstance(decoding.get("grna"), dict):
            decoding["grna"] = {}
        decoding["grna"][new] = extraction[legacy]
        _warn_legacy(
            f"barcode_extraction.{legacy}", f"use barcode_decoding.grna.{new}"
        )
        translated.append(legacy)
    return translated


def _translate_cell_calling(cfg: Mapping, out: dict, where: str) -> list[str]:
    """Translate the legacy kallisto threshold; no cell bound is ever filled in."""
    cell = dict(_mapping(cfg.get("cell_calling"), "cell_calling", optional=True))
    translated = []
    alignment = cfg.get("gex_alignment")
    kallisto = alignment.get("kallisto") if isinstance(alignment, Mapping) else None
    legacy_threshold = (
        kallisto.get("cell_umi_threshold") if isinstance(kallisto, Mapping) else None
    )
    if legacy_threshold is not None:
        current = cell.get("cell_umi_threshold")
        if current is not None and current != legacy_threshold:
            raise ConfigError(
                f"{where}: gex_alignment.kallisto.cell_umi_threshold "
                f"({legacy_threshold!r}) and cell_calling.cell_umi_threshold "
                f"({current!r}) differ; keep cell_calling.cell_umi_threshold only"
            )
        cell["cell_umi_threshold"] = legacy_threshold
        _warn_legacy(
            "gex_alignment.kallisto.cell_umi_threshold",
            "use cell_calling.cell_umi_threshold",
        )
        translated.append("cell_umi_threshold")
    if translated:
        out["cell_calling"] = cell
    return translated


def translate_legacy(cfg: Mapping, config_path: str | os.PathLike | None = None) -> dict:
    """Return ``cfg`` with every legacy key expressed in the v3 blocks.

    Fills ``barcode_layout`` (sets from the tracked kit table, one sample per
    library named ``sample_name`` holding the explicit well list of
    ``splitpipe.sample_wells`` less the library's
    ``excluded_round1_wells``), ``barcode_decoding`` and
    ``cell_calling.cell_umi_threshold``. The kit never yields a cell number:
    the cell bound of a legacy config is declared like any other (DESIGN.md
    section 15). The input is not modified; the legacy
    keys stay in the result so unported readers keep working. The result
    carries the marker key ``_legacy_translation`` and is returned unchanged
    when passed in again. A config with both layout forms, or with a legacy key
    and its replacement, is an error.
    """
    _mapping(cfg, "(top level)")
    if TRANSLATION_KEY in cfg:
        return cfg  # type: ignore[return-value]
    where = str(config_path) if config_path is not None else "config"
    out = copy.deepcopy(dict(cfg))
    layout = _translate_layout(cfg, out, where)
    out[TRANSLATION_KEY] = {
        "layout": layout,
        "barcode_decoding": _translate_decoding(cfg, out, where),
        "cell_calling": _translate_cell_calling(cfg, out, where),
    }
    return out


def is_legacy_layout(cfg: Mapping) -> bool:
    """True when the layout of ``cfg`` comes from the legacy ``splitpipe`` keys."""
    return translate_legacy(cfg)[TRANSLATION_KEY]["layout"] is not None


# --------------------------------------------------------------------------
# Option accessors
# --------------------------------------------------------------------------


def _resolve_profile(arm: str, block: Any, *, structure_length: int | None) -> DecoderProfile:
    key = f"barcode_decoding.{arm}"
    block = _mapping(block, key, optional=True)
    _unknown_keys(block, DECODING_KEYS, key)
    settings = {**DECODING_DEFAULTS[arm], **QUALITY_DEFAULTS}
    settings.update({name: value for name, value in block.items() if name != "calibration"})

    calibration = dict(DECODING_DEFAULTS[arm]["calibration"])
    override = _mapping(block.get("calibration"), f"{key}.calibration", optional=True)
    _unknown_keys(override, CALIBRATION_KEYS, f"{key}.calibration")
    calibration.update(override)

    mode = _choice(settings["mode"], f"{key}.mode", DECODING_MODES)
    if settings["max_distance"] not in PARITY_MAX_DISTANCES or not _is_integer(
        settings["max_distance"]
    ):
        raise ConfigError(
            f"config key {key}.max_distance must be 0, 1 or 2 "
            f"(got {settings['max_distance']!r})"
        )
    barcode_read_length = settings["min_barcode_read_length"]
    if barcode_read_length is None:
        if structure_length is None:
            raise ConfigError(
                f"config key {key}.min_barcode_read_length defaults to the read-structure "
                "length, but the config has neither a barcode_layout block nor "
                "splitpipe.chemistry; set one of them"
            )
        barcode_read_length = structure_length

    e_chem = settings["e_chem"]
    if _is_number(e_chem):
        e_chem = [e_chem] * 3
    if (
        not isinstance(e_chem, (list, tuple))
        or len(e_chem) != 3
        or not all(_is_number(value) and 0.0 <= value < 1.0 for value in e_chem)
    ):
        raise ConfigError(
            f"config key {key}.e_chem must be one number or three (Rounds 1, 2, 3), "
            f"each at least 0 and below 1; got {settings['e_chem']!r}"
        )
    min_posterior = _fraction(settings["min_posterior"], f"{key}.min_posterior")
    junk_rate = _fraction(settings["junk_rate"], f"{key}.junk_rate")
    if min_posterior == 0.0 or junk_rate == 1.0:
        raise ConfigError(
            f"config key {key}: min_posterior must be above 0 and junk_rate below 1"
        )
    if not _is_number(settings["alpha"]) or settings["alpha"] < 0:
        raise ConfigError(
            f"config key {key}.alpha must be a number of at least 0, got {settings['alpha']!r}"
        )
    prior_min_count = settings["prior_min_count"]
    if prior_min_count is not None:
        _integer(prior_min_count, f"{key}.prior_min_count", minimum=0)

    return DecoderProfile(
        arm=arm,
        mode=mode,
        max_distance=settings["max_distance"],
        calibration_first_record=_integer(
            calibration["first_record"], f"{key}.calibration.first_record", minimum=0
        ),
        calibration_n_records=_integer(
            calibration["n_records"], f"{key}.calibration.n_records", minimum=1
        ),
        calibration_fallback_head=_boolean(
            calibration["fallback_head"], f"{key}.calibration.fallback_head"
        ),
        min_cdna_length=_integer(
            settings["min_cdna_length"], f"{key}.min_cdna_length", minimum=0
        ),
        min_barcode_read_length=_integer(
            barcode_read_length, f"{key}.min_barcode_read_length", minimum=0
        ),
        min_posterior=min_posterior,
        e_chem=tuple(float(value) for value in e_chem),
        junk_rate=junk_rate,
        alpha=float(settings["alpha"]),
        prior_min_count=prior_min_count,
    )


def decoder_profile(cfg: Mapping, arm: str) -> DecoderProfile:
    """The resolved ``barcode_decoding.<arm>`` profile (``arm``: gex | grna)."""
    if arm not in ARMS:
        raise ConfigError(f"arm must be one of {', '.join(ARMS)}; got {arm!r}")
    translated = translate_legacy(cfg)
    decoding = _mapping(
        translated.get("barcode_decoding"), "barcode_decoding", optional=True
    )
    _unknown_keys(decoding, ARMS, "barcode_decoding")
    structure_length = None
    layout_block = translated.get("barcode_layout")
    if isinstance(layout_block, Mapping) and "read_structure" in layout_block:
        structure_length = (
            _barcode_layout_module()
            .resolve_read_structure(layout_block["read_structure"])
            .length
        )
    return _resolve_profile(arm, decoding.get(arm), structure_length=structure_length)


def _resolve_auto_detect(block: Any) -> dict[str, Any]:
    block = _mapping(block, "auto_detect", optional=True)
    _unknown_keys(block, tuple(AUTO_DETECT_SPEC), "auto_detect")
    options: dict[str, Any] = {}
    for name, (default, kind) in AUTO_DETECT_SPEC.items():
        key = f"auto_detect.{name}"
        value = block.get(name, default)
        if kind == "bool":
            options[name] = _boolean(value, key)
        elif kind == "choice":
            options[name] = _choice(value, key, ON_PROBLEM_CHOICES)
        elif kind == "fraction":
            options[name] = _fraction(value, key)
        elif kind == "positive":
            if not _is_number(value) or value <= 0:
                raise ConfigError(f"config key {key} must be a positive number, got {value!r}")
            options[name] = float(value)
        elif kind == "count":
            options[name] = _integer(value, key, minimum=0)
        elif kind == "stop_loss":
            if not _is_number(value) or not 0.01 <= value <= 1:
                raise ConfigError(
                    f"config key {key} must be a number from 0.01 to 1 (default {default:g}; "
                    f"1 = the measured loss never stops a run), got {value!r}"
                )
            options[name] = float(value)
        elif kind == "pairing_alpha":
            if not _is_number(value) or not 0 < value <= MAX_PAIRING_ALPHA:
                raise ConfigError(
                    f"config key {key} must be a probability above 0 and at most "
                    f"{MAX_PAIRING_ALPHA:g} (default {default:g}), got {value!r}"
                )
            options[name] = float(value)
        elif kind == "fraction_range":
            if not isinstance(value, (list, tuple)) or len(value) != 2:
                raise ConfigError(
                    f"config key {key} must be a list [low, high] of two numbers between "
                    f"0 and 1, got {value!r}"
                )
            low, high = (_fraction(part, key) for part in value)
            if low > high:
                raise ConfigError(
                    f"config key {key} must be [low, high] with low <= high, got {value!r}"
                )
            options[name] = (low, high)
        else:  # arm_fractions
            per_arm = _mapping(value, key)
            _unknown_keys(per_arm, ARMS, key)
            options[name] = {
                arm: _fraction(per_arm.get(arm, default[arm]), f"{key}.{arm}")
                for arm in ARMS
            }
    # The retired pairing levels decide nothing, so their order is not checked.
    for key in RETIRED_PAIRING_KEYS:
        if key in block:
            _warn_legacy(
                f"auto_detect.{key}",
                "it is accepted and recorded, but no longer decides check A8b or B4; both judge the "
                "pairing on its evidence at auto_detect.pairing_alpha",
            )
    for error_key, warn_key in (
        ("min_contig_fraction", "warn_contig_fraction"),
    ):
        if options[error_key] > options[warn_key]:
            raise ConfigError(
                f"config key auto_detect.{error_key} ({options[error_key]:g}) is above "
                f"auto_detect.{warn_key} ({options[warn_key]:g}); the error level of a "
                f"share must not exceed its warning level: lower auto_detect.{error_key} "
                f"or raise auto_detect.{warn_key}"
            )
    if options["cell_bound_change_warn"] > options["cell_bound_change_error"]:
        raise ConfigError(
            "config key auto_detect.cell_bound_change_warn "
            f"({options['cell_bound_change_warn']:g}) is above "
            "auto_detect.cell_bound_change_error "
            f"({options['cell_bound_change_error']:g}); the warning level must not "
            "exceed the error level"
        )
    return options


def auto_detect_options(cfg: Mapping) -> dict[str, Any]:
    """``auto_detect`` with every key present (defaults of DESIGN.md section 8)."""
    return _resolve_auto_detect(cfg.get("auto_detect"))


def _plain(value: Any) -> Any:
    if isinstance(value, tuple):
        return [_plain(item) for item in value]
    if isinstance(value, Mapping):
        return {str(key): _plain(item) for key, item in value.items()}
    return value


def auto_detect_overrides(cfg: Mapping | None) -> dict[str, Any]:
    """``{key: value}`` for every ``auto_detect`` key whose resolved value
    differs from its default (DESIGN.md 18.2 item 6, "thresholds in force").

    Values are JSON-ready (a range is a list); a per-arm mapping is recorded
    whole when any arm differs. Empty when every key is at its default.
    """
    options = auto_detect_options(cfg or {})
    defaults = _resolve_auto_detect(None)
    return {name: _plain(options[name]) for name in AUTO_DETECT_SPEC
            if options[name] != defaults[name]}


def _resolve_cell_calling(block: Any) -> dict[str, Any]:
    block = _mapping(block, "cell_calling", optional=True)
    _unknown_keys(block, tuple(CELL_CALLING_DEFAULTS), "cell_calling")
    options = {**CELL_CALLING_DEFAULTS, **block}
    _integer(options["input_min_tscp"], "cell_calling.input_min_tscp", minimum=1)
    _boolean(options["scale_by_sample_wells"], "cell_calling.scale_by_sample_wells")
    expected = options["expected_cells_per_sublibrary"]
    maximum = options["max_cells_per_sublibrary"]
    if expected is not None and maximum is not None:
        raise ConfigError(
            "config keys cell_calling.expected_cells_per_sublibrary and "
            "cell_calling.max_cells_per_sublibrary are both set; keep one "
            "(expected_cells gives max_cells = 3 x expected)"
        )
    if expected is not None and (not _is_number(expected) or expected <= 0):
        raise ConfigError(
            "config key cell_calling.expected_cells_per_sublibrary must be a positive "
            f"number, got {expected!r}"
        )
    if maximum is not None:
        _integer(maximum, "cell_calling.max_cells_per_sublibrary", minimum=1)
    loaded = options["loaded_cells_per_sublibrary"]
    key = "cell_calling.loaded_cells_per_sublibrary"
    if isinstance(loaded, Mapping):
        if not loaded:
            raise ConfigError(
                f"config key {key} is an empty mapping; give one number for every "
                "sublibrary or a mapping {sublibrary_name: number}"
            )
        for name, value in loaded.items():
            if not isinstance(name, str):
                raise ConfigError(
                    f"config key {key} has a non-string key {name!r}; keys are "
                    "sublibrary names (quote them in the YAML)"
                )
            _integer(value, f"{key}.{name}", minimum=1)
    elif loaded is not None:
        _integer(loaded, key, minimum=1)
    if options["cell_umi_threshold"] is not None:
        _integer(options["cell_umi_threshold"], "cell_calling.cell_umi_threshold", minimum=1)
    return options


def _check_loaded_cells_names(loaded: Any, cfg: Mapping) -> None:
    """Every key of a ``loaded_cells_per_sublibrary`` mapping names a library."""
    if not isinstance(loaded, Mapping):
        return
    names = library_names(cfg)
    for name in loaded:
        if name not in names:
            raise ConfigError(
                f"config key cell_calling.loaded_cells_per_sublibrary.{name} names no "
                f"library (sublibrary_name values: {', '.join(names)})"
            )


def cell_calling_options(cfg: Mapping) -> dict[str, Any]:
    """``cell_calling`` with every key present, legacy values translated.

    Keys: ``input_min_tscp``, ``expected_cells_per_sublibrary``,
    ``max_cells_per_sublibrary``, ``loaded_cells_per_sublibrary``,
    ``scale_by_sample_wells``, ``cell_umi_threshold``. No bound is ever filled
    in from the kit. The loaded cells of one library are read with
    :func:`loaded_cells`. Whether a missing rank bound is an error is decided
    by the caller together with ``auto_detect.on_missing_cell_bound``.
    """
    return _resolve_cell_calling(translate_legacy(cfg).get("cell_calling"))


def loaded_cells(cfg: Mapping, library: str) -> int | None:
    """Cells physically loaded into the sample wells of ``library``, or ``None``.

    ``libraries[].loaded_cells`` wins; otherwise
    ``cell_calling.loaded_cells_per_sublibrary`` (one number for every
    sublibrary, or a mapping ``{sublibrary_name: number}`` in which a library
    may be absent). This is the planner's ``loadedCellsPerSublibrary``
    (DESIGN.md section 15.2); cells put into excluded Round-1 wells are not
    part of it (B2C section 3.2).
    """
    translated = translate_legacy(cfg)
    entry = library_entry(translated, library)
    own = entry.get("loaded_cells")
    if own is not None:
        return _integer(own, f"libraries[{library}].loaded_cells", minimum=1)
    options = _resolve_cell_calling(translated.get("cell_calling"))
    shared = options["loaded_cells_per_sublibrary"]
    if isinstance(shared, Mapping):
        _check_loaded_cells_names(shared, translated)
        return shared.get(library)
    return shared


def guide_options(cfg: Mapping) -> dict[str, Any]:
    """Validated guide-step keys (DESIGN.md section 18, item 6).

    ``min_reads_per_umi``: ``guide_assignment.min_reads_per_umi``, 1 (default)
    or 2 -- the read support a UMI needs to count towards guide detection
    (B2C section 4.3). ``grna_matching_compat``: ``grna_matching.compat``,
    ``None`` (default) or ``"v2_1"``, which restores the two Step 3 matcher
    rules of v2.1 for comparison (B2C section 4.2); it cannot be combined with
    a guide design (``guide_design.enabled`` or
    ``grna_structure.ibar_lengths_by_position``, the rule of
    ``guide_design.enabled``).
    """
    assignment = _mapping(cfg.get("guide_assignment"), "guide_assignment", optional=True)
    reads = assignment.get("min_reads_per_umi", 1)
    if reads is None:
        reads = 1
    if not _is_integer(reads) or reads not in MIN_READS_PER_UMI_CHOICES:
        raise ConfigError(
            "config key guide_assignment.min_reads_per_umi must be 1 or 2, got "
            f"{reads!r}; detection uses UMIs with at least this many reads"
        )
    matching = _mapping(cfg.get("grna_matching"), "grna_matching", optional=True)
    compat = matching.get("compat")
    if compat is not None and compat not in GRNA_MATCHING_COMPAT_CHOICES:
        raise ConfigError(
            "config key grna_matching.compat must be absent or v2_1, got "
            f"{compat!r}; v2_1 restores the v2.1 Step 3 matcher rules for comparison"
        )
    if compat is not None and _guide_design_enabled(cfg):
        raise ConfigError(
            f"config key grna_matching.compat is {compat} while a guide design is "
            "enabled (guide_design.enabled or grna_structure.ibar_lengths_by_position); "
            "the v2.1 matcher rules do not apply to design-aware matching. Remove "
            "grna_matching.compat or disable the guide design"
        )
    return {"min_reads_per_umi": reads, "grna_matching_compat": compat}


def _guide_design_enabled(cfg: Mapping) -> bool:
    """The rule of ``guide_design.enabled`` (kept equal to it by a test)."""
    design = cfg.get("guide_design")
    if design is not None and not isinstance(design, Mapping):
        raise ConfigError(f"config key guide_design must be a mapping, got {type(design).__name__}")
    value = (design or {}).get("enabled", False)
    if not isinstance(value, bool):
        raise ConfigError(f"config key guide_design.enabled must be true or false, got {value!r}")
    structure = cfg.get("grna_structure")
    return value or (isinstance(structure, Mapping) and "ibar_lengths_by_position" in structure)


def _resolve_gex_output(block: Any) -> dict[str, Any]:
    block = _mapping(block, "gex_output", optional=True)
    _unknown_keys(block, tuple(GEX_OUTPUT_DEFAULTS), "gex_output")
    options = {**GEX_OUTPUT_DEFAULTS, **block}
    _choice(options["gene_names"], "gex_output.gene_names", GENE_NAME_STYLES)
    return options


def gex_output_options(cfg: Mapping) -> dict[str, Any]:
    """``gex_output`` with every key present (``gene_names``: symbol | symbol_genome)."""
    return _resolve_gex_output(cfg.get("gex_output"))


def kallisto_gene_cap(cfg: Mapping) -> int:
    """``gex_alignment.kallisto.max_genes_per_molecule``; 0 means the cap is off.

    Kallisto fractional route only (DESIGN.md D22, ruling of 2026-12-26): a
    molecule with more than this many candidate genes is written to no gene
    (exactly this many is kept) but still counts in ``tscp_count``. A whole
    number of at least 1, or 0 for off. Absent: 1000
    (``MAX_GENES_PER_MOLECULE_DEFAULT``), except under ``grna_matching.compat:
    v2_1`` (the parity/compat form), where it is 0. An explicit value is always
    used. The key is read from the kallisto block only.
    """
    alignment = _mapping(cfg.get("gex_alignment"), "gex_alignment", optional=True)
    key = f"gex_alignment.kallisto.{MAX_GENES_PER_MOLECULE_KEY}"
    if MAX_GENES_PER_MOLECULE_KEY in alignment:
        raise ConfigError(
            f"config key gex_alignment.{MAX_GENES_PER_MOLECULE_KEY} is not read: the cap applies "
            f"to the kallisto fractional route only; move it to {key}"
        )
    kallisto = _mapping(alignment.get("kallisto"), "gex_alignment.kallisto", optional=True)
    if MAX_GENES_PER_MOLECULE_KEY not in kallisto:
        matching = _mapping(cfg.get("grna_matching"), "grna_matching", optional=True)
        if matching.get("compat") == "v2_1":
            return MAX_GENES_PER_MOLECULE_OFF
        return MAX_GENES_PER_MOLECULE_DEFAULT
    value = kallisto[MAX_GENES_PER_MOLECULE_KEY]
    if not _is_integer(value) or value < 0:
        raise ConfigError(
            f"config key {key} must be a whole number of at least 1, or 0 to turn the cap "
            f"off; got {value!r} (default {MAX_GENES_PER_MOLECULE_DEFAULT})"
        )
    return value


def library_samples(cfg: Mapping, library: str) -> list[str]:
    """Sample names of ``library`` in config order.

    A library's own ``samples`` mapping replaces ``barcode_layout.samples``; a
    legacy config yields the library's ``sample_name``.
    """
    translated = translate_legacy(cfg)
    entry = library_entry(translated, library)
    samples = entry.get("samples")
    if samples is None:
        layout = translated.get("barcode_layout")
        samples = layout.get("samples") if isinstance(layout, Mapping) else None
    if not isinstance(samples, Mapping) or not samples:
        raise ConfigError(
            f"library {library!r} has no samples: set barcode_layout.samples or "
            "libraries[].samples (sample -> Round-1 wells)"
        )
    for name in samples:
        if not isinstance(name, str):
            raise ConfigError(
                f"sample name {name!r} of library {library!r} is not a string; "
                "quote it in the YAML"
            )
    return list(samples)


def _configured_set_dirs(cfg: Mapping) -> list[str] | None:
    paths = cfg.get("paths")
    configured = paths.get("barcode_set_dirs") if isinstance(paths, Mapping) else None
    if configured is None:
        return None
    if (
        not isinstance(configured, list)
        or not configured
        or not all(isinstance(entry, str) and entry for entry in configured)
    ):
        raise ConfigError(
            "config key paths.barcode_set_dirs must be a non-empty list of directory paths"
        )
    return configured


def barcode_set_dirs(cfg: Mapping, config_path: str | os.PathLike | None) -> list[str]:
    """Directories searched for barcode set files, in order.

    Default: ``references/barcode_sets/custom`` then
    ``references/barcode_sets/stock`` of this repository. Relative entries of
    ``paths.barcode_set_dirs`` are resolved against the config file's folder.
    """
    configured = _configured_set_dirs(cfg)
    if configured is None:
        return [str(repository_root() / relative) for relative in DEFAULT_SET_DIRS_RELATIVE]
    base = Path(config_path).resolve().parent if config_path is not None else Path.cwd()
    return [str(entry if os.path.isabs(entry) else base / entry) for entry in configured]
