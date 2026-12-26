#!/usr/bin/env python3
"""Run layout: read structure, per-round whitelists, samples and identities.

Implements DESIGN.md sections 4.2-4.5 of the native GEX arm (v3.0), plus the
run-definition contract of sections 6.8 and 10.1:

* the read-structure presets (``v3``, ``v2`` = ``v1``) and explicit structures;
* the well-spec grammar (:func:`parse_wells`) and Parse's legacy grammar
  (:func:`parse_legacy_wells`);
* the well index, zero-pad width, cell key and well labels (section 4.3) --
  no other module formats or parses a well index, a cell key or a well range;
* :func:`load_layout`, which turns a config (``barcode_layout`` block, or the
  legacy ``splitpipe`` keys through ``pipeline_config.translate_legacy``) into
  a frozen :class:`BarcodeLayout` after every round-level check of section 4.1;
* ``process/run_definition.json`` and ``process/barcode_data.csv`` I/O and
  :func:`layout_from_run_definition` for native and Parse-made (legacy)
  process directories;
* the tracked legacy ``(kit, chemistry) -> set ids`` table (names only);
* excluded Round-1 wells (``libraries[].excluded_round1_wells``, B2C section
  3.5): loaded wells that belong to no sample, whose reads are kept; the
  three-valued well state; the barcode space of DESIGN.md section 15.6; and
  :func:`split_prefixed_key` for keys carrying the sublibrary position.

The whitelist of a round is the ordered concatenation of barcode sets
(``scripts/barcode_sets.py``). Decoders build their index from
``RoundWhitelist.by_sequence``, which is the final whitelist of the round.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import os
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping, NamedTuple, Sequence

import numpy as np
import pandas as pd

# Fall back to the bare name only when the sibling itself is what is missing; a
# sibling whose own import fails (say, PyYAML) keeps its real error.
try:
    import scripts.barcode_sets as barcode_sets
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_sets"):
        raise
    import barcode_sets
try:
    import scripts.pipeline_config as pipeline_config
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.pipeline_config"):
        raise
    import pipeline_config

LAYOUT_SCHEMA = 1
RUN_DEFINITION_SCHEMA = 1
RUN_DEFINITION_NAME = "run_definition.json"
LEGACY_RUN_DEFINITION_NAME = "run_proc_def.json"
BARCODE_DATA_NAME = "barcode_data.csv"
ROUNDS = (1, 2, 3)
DEFAULT_MIN_HAMMING = 2
MAX_PACKED_LENGTH = 32  # BUS limit for the concatenated barcodes and for the UMI

DENOMINATOR_WHITELIST_WELLS = "whitelist_wells"
DENOMINATOR_SAMPLE_WELLS = "sample_wells"

# State of a Round-1 well of the whitelist (B2C section 3.5).
WELL_STATE_SAMPLE = "sample"  # in a sample of this library
WELL_STATE_EXCLUDED = "excluded"  # loaded, declared excluded: kept, in no sample
WELL_STATE_UNDECLARED = "undeclared"  # in neither
WELL_STATES = (WELL_STATE_SAMPLE, WELL_STATE_EXCLUDED, WELL_STATE_UNDECLARED)

RESERVED_NAMES = (
    "process",
    "gex_combined",
    "all-sample",
    "all-well",
    "DGE_filtered",
    "DGE_unfiltered",
)
_NAME_PATTERN = re.compile(r"[A-Za-z][A-Za-z0-9_.-]{0,63}")

# Legacy (kit, chemistry number) -> stock set ids for Rounds 1, 2, 3. Names only.
LEGACY_KIT_SETS: dict[tuple[str, int], tuple[str, str, str]] = {
    ("WT_mini", 1): ("parse-n24_v4", "parse-v1", "parse-v1"),
    ("WT", 1): ("parse-v2", "parse-v1", "parse-v1"),
    ("WT_mega", 1): ("parse-n198_v5", "parse-v1", "parse-v1"),
    ("WT_mini", 2): ("parse-n24_v4", "parse-v1", "parse-v1"),
    ("WT", 2): ("parse-n99_v5", "parse-v1", "parse-v1"),
    ("WT_mega", 2): ("parse-n198_v5", "parse-v1", "parse-v1"),
    ("WT_mini", 3): ("parse-n38_R1_v3_8", "parse-v1", "parse-R3_v3"),
    ("WT", 3): ("parse-n141_R1_v3_8", "parse-v1", "parse-R3_v3"),
    ("WT_mega", 3): ("parse-n302_R1_v3_8", "parse-v1", "parse-R3_v3"),
    ("WT_penta", 3): ("parse-n302_R1_v3_8", "parse-r2_megaPlus", "parse-r3_megaPlus"),
}
# Kits whose samples are defined by two barcode rounds: not translated.
LEGACY_TWO_ROUND_KITS = ("WT_mega_384", "WT_penta_384")

TABLE_COLUMNS = (
    "sequence",
    "bci",
    "wind",
    "windzp",
    "well",
    "plate",
    "well_label",
    "set_id",
    "set_plate",
    "set_bci",
    "stype",
    "uid",
    "declared",
)
BARCODE_DATA_COLUMNS = ("bc_round",) + TABLE_COLUMNS

RUN_DEFINITION_KEYS = (
    "schema",
    "pipeline_version",
    "library",
    "arm",
    "legacy",
    "layout",
    "whitelist_identity",
    "layout_identity",
    "samples",
    "decoder",
    "preprocess",
    "genome",
    "inputs",
    "detection",
    "settings_identity",
)
# Written after the keys above; optional on reading, so a run definition made
# before it existed still reads (DESIGN.md 18.2 item 7: code identity,
# recorded only, never compared).
# DESIGN.md 18.4 item 11: peak memory of the writing process, recorded only.
RUN_DEFINITION_OPTIONAL_KEYS = ("code_sha256", "peak_rss_bytes")
CALIBRATION_RECORD_KEYS = (
    "n_sampled",
    "n_perfect",
    "threshold",
    "window_used",
    "first_record",
    "short_input",
)
DETECTION_RECORD_KEYS = ("verdict", "enabled", "on_mismatch", "overrides", "report")
# Optional beside them (DESIGN.md 18.2 item 6): {auto_detect key: value} for
# every key whose value differs from its default.
DETECTION_OPTIONAL_KEYS = ("auto_detect_overrides",)


class LayoutError(pipeline_config.ConfigError):
    """The run layout, a well specification or a run definition is invalid."""


# --------------------------------------------------------------------------
# Read structure
# --------------------------------------------------------------------------


class Linker(NamedTuple):
    """A constant sequence of the barcode read: 0-based half-open span."""

    span: tuple[int, int]
    sequence: str


@dataclass(frozen=True)
class ReadStructure:
    """Positions of UMI, barcodes and linkers on the barcode read (R2)."""

    name: str
    length: int
    umi: tuple[int, int]
    rounds: dict[int, tuple[int, int]]
    linkers: tuple[Linker, ...]
    star_clip3p: str

    def to_canonical(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "length": self.length,
            "umi": list(self.umi),
            "bc1": list(self.rounds[1]),
            "bc2": list(self.rounds[2]),
            "bc3": list(self.rounds[3]),
            "linkers": [
                {"span": list(linker.span), "sequence": linker.sequence}
                for linker in self.linkers
            ],
            "star_clip3p": self.star_clip3p,
        }


def _reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _span(value: Any, key: str) -> tuple[int, int]:
    if (
        not isinstance(value, (list, tuple))
        or len(value) != 2
        or not all(isinstance(v, int) and not isinstance(v, bool) for v in value)
        or not 0 <= value[0] < value[1]
    ):
        raise LayoutError(
            f"config key {key} must be [start, end] with 0 <= start < end "
            f"(0-based, end exclusive); got {value!r}"
        )
    return int(value[0]), int(value[1])


def _make_read_structure(
    name: str,
    umi: tuple[int, int],
    rounds: dict[int, tuple[int, int]],
    linkers: Sequence[Linker],
    *,
    star_clip3p: str | None = None,
    length: int | None = None,
    key: str = "barcode_layout.read_structure",
) -> ReadStructure:
    for linker in linkers:
        if (
            not isinstance(linker.sequence, str)
            or not re.fullmatch(r"[ACGT]+", linker.sequence)
            or len(linker.sequence) != linker.span[1] - linker.span[0]
        ):
            raise LayoutError(
                f"config key {key}.linkers: sequence {linker.sequence!r} must be "
                f"upper-case ACGT and as long as its span {list(linker.span)}"
            )
    segments = sorted(
        [("umi", umi)]
        + [(f"bc{rnd}", rounds[rnd]) for rnd in ROUNDS]
        + [(f"linker {linker.sequence}", linker.span) for linker in linkers],
        key=lambda item: item[1],
    )
    for (first, first_span), (second, second_span) in zip(segments, segments[1:]):
        if second_span[0] < first_span[1]:
            raise LayoutError(
                f"config key {key}: {first} {list(first_span)} overlaps "
                f"{second} {list(second_span)}"
            )
    if umi[1] - umi[0] > MAX_PACKED_LENGTH:
        raise LayoutError(f"config key {key}.umi is longer than {MAX_PACKED_LENGTH} nt")
    barcode_total = sum(rounds[rnd][1] - rounds[rnd][0] for rnd in ROUNDS)
    if barcode_total > MAX_PACKED_LENGTH:
        raise LayoutError(
            f"config key {key}: the three barcodes total {barcode_total} nt; at most "
            f"{MAX_PACKED_LENGTH} nt are supported"
        )
    low = min(rounds[1][1], rounds[2][1])
    high = max(rounds[1][0], rounds[2][0])
    between = [l for l in linkers if l.span[0] >= low and l.span[1] <= high]
    if len(between) != 1:
        raise LayoutError(
            f"config key {key}.linkers must hold exactly one linker between BC2 and "
            f"BC1 (its reverse complement is the STAR 3' clip sequence); found "
            f"{len(between)}"
        )
    clip = _reverse_complement(between[0].sequence)
    if star_clip3p is not None and star_clip3p != clip:
        raise LayoutError(
            f"config key {key}.star_clip3p {star_clip3p!r} is not the reverse "
            f"complement of the BC2-BC1 linker ({clip}); remove the key or correct it"
        )
    end = max(span[1] for _, span in segments)
    if length is not None and length != end:
        raise LayoutError(f"{key}: length {length} does not equal the last span end {end}")
    return ReadStructure(
        name=name,
        length=end,
        umi=umi,
        rounds={rnd: rounds[rnd] for rnd in ROUNDS},
        linkers=tuple(sorted(linkers, key=lambda linker: linker.span)),
        star_clip3p=clip,
    )


READ_STRUCTURE_PRESETS: dict[str, ReadStructure] = {
    "v3": _make_read_structure(
        "v3",
        (0, 10),
        {3: (10, 18), 2: (30, 38), 1: (50, 58)},
        [Linker((18, 30), "ATGAGGGGTCAG"), Linker((38, 50), "TCCAACCACCTC")],
        star_clip3p="GAGGTGGTTGGA",
        length=58,
    ),
    "v2": _make_read_structure(
        "v2",
        (0, 10),
        {3: (10, 18), 2: (48, 56), 1: (78, 86)},
        [
            Linker((18, 48), "GTGGCCGATGTTTCGCATCGGCGTACGACT"),
            Linker((56, 78), "ATCCACGTGCTTGAGACTGTGG"),
        ],
        star_clip3p="CCACAGTCTCAAGCACGTGGAT",
        length=86,
    ),
}
READ_STRUCTURE_ALIASES = {"v1": "v2"}


def _read_structure_from_mapping(spec: Mapping, key: str) -> ReadStructure:
    for required in ("umi", "bc1", "bc2", "bc3", "linkers"):
        if required not in spec:
            raise LayoutError(
                f"config key {key}.{required} is missing; an explicit read structure "
                "needs umi, bc1, bc2, bc3 and linkers (three barcode rounds)"
            )
    linkers = spec["linkers"]
    if not isinstance(linkers, list):
        raise LayoutError(f"config key {key}.linkers must be a list of {{span, sequence}}")
    parsed = []
    for index, linker in enumerate(linkers):
        if not isinstance(linker, Mapping) or set(linker) != {"span", "sequence"}:
            raise LayoutError(
                f"config key {key}.linkers[{index}] must be a mapping with span and sequence"
            )
        parsed.append(
            Linker(_span(linker["span"], f"{key}.linkers[{index}].span"), linker["sequence"])
        )
    return _make_read_structure(
        str(spec.get("name", "custom")),
        _span(spec["umi"], f"{key}.umi"),
        {rnd: _span(spec[f"bc{rnd}"], f"{key}.bc{rnd}") for rnd in ROUNDS},
        parsed,
        star_clip3p=spec.get("star_clip3p"),
        length=spec.get("length"),
        key=key,
    )


def resolve_read_structure(spec: Any) -> ReadStructure:
    """Read structure of ``barcode_layout.read_structure``.

    ``spec`` is a preset name (``v3``, ``v2``, ``v1`` = ``v2``) or an explicit
    mapping ``{umi, bc1, bc2, bc3, linkers: [{span, sequence}]}`` with 0-based
    half-open spans on the barcode read.
    """
    key = "barcode_layout.read_structure"
    if isinstance(spec, str):
        name = READ_STRUCTURE_ALIASES.get(spec, spec)
        if name not in READ_STRUCTURE_PRESETS:
            raise LayoutError(
                f"config key {key} {spec!r} is not a preset (v3, v2, v1); give a "
                "preset name or an explicit mapping {umi, bc1, bc2, bc3, linkers}"
            )
        return READ_STRUCTURE_PRESETS[name]
    if isinstance(spec, Mapping):
        allowed = set(pipeline_config.READ_STRUCTURE_KEYS)
        unknown = sorted(str(name) for name in spec if name not in allowed)
        if unknown:
            raise LayoutError(
                f"config key {key}.{unknown[0]} is not recognised "
                f"(allowed: {', '.join(pipeline_config.READ_STRUCTURE_KEYS)})"
            )
        return _read_structure_from_mapping(spec, key)
    raise LayoutError(
        f"config key {key} is missing or not a preset name / mapping (got {spec!r})"
    )


# --------------------------------------------------------------------------
# Well specifications
# --------------------------------------------------------------------------

_WELL = r"[A-H](?:1[0-2]|[1-9])"
_ITEM_PATTERN = re.compile(rf"(?:P([1-9][0-9]*)\.)?(?:(ALL)|({_WELL})(?:([:-])({_WELL}))?)")
_LEGACY_WELL_PATTERN = re.compile(r"(?:[Pp]([1-9][0-9]*)\.?)?([A-Ha-h])(1[0-2]|[1-9])")


def _row_column(well: str) -> tuple[int, int]:
    position = barcode_sets.well_position(well)
    return (position - 1) // barcode_sets.WELL_COLUMNS, (position - 1) % barcode_sets.WELL_COLUMNS + 1


def _name(row: int, column: int) -> str:
    return f"{barcode_sets.WELL_ROWS[row]}{column}"


def _rectangle(first: str, second: str) -> list[str] | None:
    (row1, column1), (row2, column2) = _row_column(first), _row_column(second)
    if row2 < row1 or column2 < column1:
        return None
    return [
        _name(row, column)
        for row in range(row1, row2 + 1)
        for column in range(column1, column2 + 1)
    ]


def _row_major_run(first: str, second: str) -> list[str] | None:
    start, end = barcode_sets.well_position(first), barcode_sets.well_position(second)
    if end < start:
        return None
    return [barcode_sets.well_name(position) for position in range(start, end + 1)]


def _run_as_rectangles(first: str, second: str) -> str:
    (row1, column1), (row2, column2) = _row_column(first), _row_column(second)
    if row1 == row2:
        return f"{first}:{second}"
    parts = [f"{first}:{_name(row1, barcode_sets.WELL_COLUMNS)}"]
    if row2 - row1 > 1:
        parts.append(f"{_name(row1 + 1, 1)}:{_name(row2 - 1, barcode_sets.WELL_COLUMNS)}")
    parts.append(f"{_name(row2, 1)}:{second}")
    return ",".join(parts)


def _dash_problem(item: str, first: str, second: str) -> str:
    rectangle = _rectangle(first, second)
    run = _row_major_run(first, second)
    lines = [
        f"well item {item!r} uses '-', which is accepted only for whole rows "
        "(from column 1 to column 12), because it can mean two things here:"
    ]
    if rectangle is None:
        lines.append("  as a rectangle: not valid (the corners are reversed)")
    else:
        lines.append(
            f"  as a rectangle, written {first}:{second}: {len(rectangle)} wells "
            f"({' '.join(rectangle)})"
        )
    if run is None:
        lines.append("  as a row-major run: not valid (the end is before the start)")
    else:
        lines.append(
            f"  as a row-major run, written {_run_as_rectangles(first, second)}: "
            f"{len(run)} wells ({' '.join(run)})"
        )
    lines.append("Write the ':' form of the one you mean.")
    return "\n".join(lines)


def _item_problem(item: str) -> str:
    text = item.upper()
    padded = re.search(r"[A-H]0+[0-9]+", text)
    if padded:
        well = padded.group(0)
        return (
            f"well {well!r} in item {item!r} is zero-padded; write "
            f"{well[0]}{int(well[1:])} (wells are A1..H12)"
        )
    if re.fullmatch(r"P[0-9]+\..*[:-]P[0-9]+\..*", text):
        return (
            f"well item {item!r} repeats the plate prefix; both corners are on one "
            "plate and the prefix is written once, as in p2.A1:H6"
        )
    if re.fullmatch(r"P[0-9]+[A-H].*", text):
        return f"well item {item!r}: write the plate prefix with a dot, as in p2.A1"
    return (
        f"cannot read well item {item!r}; expected 'all', a well (A1), a rectangle "
        "(A1:H6) or whole rows (A1-B12), optionally with a plate prefix (p2.A1:H6). "
        "Wells are A1..H12"
    )


def parse_wells(spec: Any, set_table: barcode_sets.BarcodeSet) -> list[tuple[int, str]]:
    """Expand a well specification against one barcode set.

    Returns the sorted, de-duplicated ``(set plate, well)`` pairs. Grammar
    (DESIGN.md section 4.2)::

        spec  := item ("," item)*        whitespace around commas ignored; case folded
        item  := [plate] ( "all" | well | well ":" well | well "-" well )
        plate := "p" n "."               plate inside the addressed set; default 1
        well  := A1 .. H12               no zero padding

    ``A1:H6`` is a rectangle (top-left:bottom-right). ``X-Y`` is accepted only
    when it starts in column 1 and ends in column 12. A bare ``all`` is every
    well of the set; ``p2.all`` is every well of plate 2. A well the set has no
    barcode for is an error.
    """
    if not isinstance(spec, str):
        raise LayoutError(
            f"a well specification must be a string such as 'A1:H6'; got {spec!r}"
        )
    available = set_table.wells
    chosen: set[tuple[int, str]] = set()
    for raw in spec.split(","):
        item = raw.strip()
        match = _ITEM_PATTERN.fullmatch(item.upper())
        if match is None:
            raise LayoutError(_item_problem(item) if item else f"empty item in {spec!r}")
        plate_text, everything, first, operator, second = match.groups()
        plate = int(plate_text) if plate_text else None
        if plate is not None and plate > set_table.plates:
            raise LayoutError(
                f"well item {item!r} addresses plate {plate}, but set "
                f"{set_table.set_id} has {set_table.plates} plate(s)"
            )
        if everything:
            chosen.update(w for w in available if plate is None or w[0] == plate)
            continue
        if operator is None:
            wells: list[str] | None = [first]
        elif operator == ":":
            wells = _rectangle(first, second)
            if wells is None:
                raise LayoutError(
                    f"well item {item!r} has reversed corners; a rectangle is written "
                    "top-left:bottom-right"
                )
        else:
            whole_rows = (
                _row_column(first)[1] == 1
                and _row_column(second)[1] == barcode_sets.WELL_COLUMNS
            )
            wells = _row_major_run(first, second) if whole_rows else None
            if wells is None:
                raise LayoutError(_dash_problem(item, first, second))
        chosen.update((plate or 1, well) for well in wells)
    missing = sorted(chosen - available, key=_plate_well_order)
    if missing:
        listed = ", ".join(f"p{plate}.{well}" for plate, well in missing)
        raise LayoutError(
            f"well specification {spec!r} names wells that set {set_table.set_id} "
            f"has no barcode for: {listed}"
        )
    return sorted(chosen, key=_plate_well_order)


class _WellGrid(NamedTuple):
    """Stand-in for a barcode set with every well of ``plates`` full plates."""

    set_id: str
    plates: int
    wells: frozenset


def parse_wells_on_grid(spec: Any, plates: int) -> list[tuple[int, str]]:
    """Expand a well specification on ``plates`` full 96-well plates.

    The grammar of :func:`parse_wells`, without a barcode set: every well of
    the grid exists. Used where the set is not loaded yet (the legacy
    translation in ``pipeline_config``); ``load_layout`` still checks the same
    specification against the real set.
    """
    grid = _WellGrid(
        set_id=f"(grid of {plates} plate(s))",
        plates=plates,
        wells=frozenset(
            (plate, barcode_sets.well_name(position))
            for plate in range(1, plates + 1)
            for position in range(1, barcode_sets.WELLS_PER_PLATE + 1)
        ),
    )
    return parse_wells(spec, grid)  # type: ignore[arg-type]


def _plate_well_order(item: tuple[int, str]) -> tuple[int, int]:
    return item[0], barcode_sets.well_position(item[1])


def _legacy_corner(token: str, spec: str) -> tuple[int, int]:
    """``(global row, column)`` of a legacy well token on the stacked plates."""
    match = _LEGACY_WELL_PATTERN.fullmatch(token)
    if match is None:
        raise LayoutError(
            f"cannot read well {token!r} in legacy sample wells {spec!r}; "
            "expected wells such as A1 or p2.C11"
        )
    plate = int(match.group(1)) if match.group(1) else 1
    row = barcode_sets.WELL_ROWS.index(match.group(2).upper())
    return (plate - 1) * len(barcode_sets.WELL_ROWS) + row, int(match.group(3))


def parse_legacy_wells(spec: str) -> list[tuple[int, str]]:
    """Expand a ``splitpipe.sample_wells`` value with Parse's own grammar.

    ``X-Y`` is a row-major run (``A1-B6`` is 18 wells), ``X:Y`` a rectangle on
    the 12-column grid of stacked plates, a well may carry a ``pN.`` prefix,
    and items are separated by commas without spaces. Returns sorted,
    de-duplicated ``(plate, well)`` pairs.
    """
    if not isinstance(spec, str) or not spec.strip():
        raise LayoutError(f"legacy sample wells must be a non-empty string; got {spec!r}")
    text = spec.strip()
    if re.search(r"\s", text):
        raise LayoutError(
            f"legacy sample wells {spec!r} contain whitespace; Parse's grammar is a "
            "comma-separated list without spaces"
        )
    columns = barcode_sets.WELL_COLUMNS
    indices: set[int] = set()
    for item in text.split(","):
        if ":" in item and "-" not in item and item.count(":") == 1:
            (row1, column1), (row2, column2) = (
                _legacy_corner(token, spec) for token in item.split(":")
            )
            if row2 < row1 or column2 < column1:
                raise LayoutError(f"legacy well block {item!r} has reversed corners")
            indices.update(
                row * columns + column
                for row in range(row1, row2 + 1)
                for column in range(column1, column2 + 1)
            )
        elif "-" in item and ":" not in item and item.count("-") == 1:
            (row1, column1), (row2, column2) = (
                _legacy_corner(token, spec) for token in item.split("-")
            )
            start, end = row1 * columns + column1, row2 * columns + column2
            if end < start:
                raise LayoutError(f"legacy well range {item!r} ends before it starts")
            indices.update(range(start, end + 1))
        else:
            row, column = _legacy_corner(item, spec)
            indices.add(row * columns + column)
    per_plate = barcode_sets.WELLS_PER_PLATE
    return [
        ((index - 1) // per_plate + 1, barcode_sets.well_name((index - 1) % per_plate + 1))
        for index in sorted(indices)
    ]


# --------------------------------------------------------------------------
# Names
# --------------------------------------------------------------------------


def check_name(kind: str, name: Any, *, well_like_allowed: bool = False) -> None:
    """Raise unless ``name`` is a valid sample, set or sublibrary name.

    Names are never sanitised: they become directory names and cell-key
    suffixes, so a violation is an error. Sample names and set ids must not
    read as a well or a plate prefix, because they are written next to well
    specifications. Sublibrary names never are, and the pilot libraries are
    called ``C1`` and ``C2``, so they are checked with ``well_like_allowed``.
    """
    reserved = {value.lower() for value in RESERVED_NAMES}
    if not isinstance(name, str):
        problem = "is not a string (quote it in the YAML)"
    elif not _NAME_PATTERN.fullmatch(name):
        problem = (
            "must start with a letter, contain only letters, digits, '_', '.', '-' "
            "and be at most 64 characters long"
        )
    elif "__" in name:
        problem = "contains '__', which separates fields in read names and cell ids"
    elif not well_like_allowed and barcode_sets.parses_as_well_or_plate(name):
        problem = "reads as a well or a plate prefix"
    elif name.lower() in reserved:
        problem = f"is reserved ({', '.join(RESERVED_NAMES)})"
    else:
        return
    raise LayoutError(f"{kind} name {name!r} {problem}; rename it")


def _check_unique(kind: str, names: Iterable[str]) -> None:
    seen: dict[str, str] = {}
    for name in names:
        folded = name.lower()
        if folded in seen and seen[folded] != name:
            raise LayoutError(
                f"{kind} names {seen[folded]!r} and {name!r} differ only by case; "
                "names must be unique case-insensitively"
            )
        seen[folded] = name


# --------------------------------------------------------------------------
# Round whitelists
# --------------------------------------------------------------------------


class BarcodeRow(NamedTuple):
    """One barcode of a round (a row of ``RoundWhitelist.table``)."""

    sequence: str
    bci: int  # effective: set bci + largest bci of the preceding sets
    wind: int  # 1-based well index over the round's stacked plates
    windzp: str  # zero-padded to the round width
    well: str  # plate-local name, A1..H12
    plate: int  # round-level plate number P
    well_label: str  # A1, or pP.A1 when the round has several plates
    set_id: str
    set_plate: int
    set_bci: int
    stype: str
    uid: str
    declared: bool  # R1: in a sample; R2/R3: in the round's declared wells


@dataclass(frozen=True, eq=False)
class RoundWhitelist:
    """The whitelist of one barcode round.

    ``table`` (and ``barcode_rows``, the same rows as tuples, in set order then
    file order) holds every barcode of the declared sets. ``by_sequence`` is
    the final whitelist used for decoding: the same rows, minus the undeclared
    wells of Rounds 2/3 when ``restrict_to_declared_wells`` is on. ``width`` is
    the zero-pad width of the well index and never depends on declared wells.
    """

    rnd: int
    sets: tuple[barcode_sets.BarcodeSet, ...]
    barcode_rows: tuple[BarcodeRow, ...]
    table: pd.DataFrame
    by_sequence: dict[str, BarcodeRow]
    n_wells: int
    n_plates: int
    width: int
    min_hamming: int
    sequence_length: int
    label_by_wind: dict[int, str]

    @property
    def set_ids(self) -> tuple[str, ...]:
        return tuple(barcode_set.set_id for barcode_set in self.sets)

    @property
    def declared_winds(self) -> frozenset[int]:
        return frozenset(row.wind for row in self.barcode_rows if row.declared)


def set_plate_offsets(sets: Sequence[barcode_sets.BarcodeSet]) -> list[int]:
    """Plate offset of each set in a round: the plates of the sets before it."""
    offsets, total = [], 0
    for barcode_set in sets:
        offsets.append(total)
        total += barcode_set.plates
    return offsets


def well_index(round_plate: int, well: str) -> int:
    """``wind = (P - 1) * 96 + row-major position`` (A1 = 1, H12 = 96)."""
    return (round_plate - 1) * barcode_sets.WELLS_PER_PLATE + barcode_sets.well_position(well)


def _hamming_to_rest(codes: np.ndarray, index: int) -> np.ndarray:
    return (codes[index + 1 :] != codes[index]).sum(axis=1)


def minimum_hamming(sequences: Sequence[str]) -> int:
    """Smallest pairwise Hamming distance of equal-length sequences."""
    length = len(sequences[0])
    if len(sequences) < 2:
        return length
    codes = np.frombuffer("".join(sequences).encode("ascii"), dtype=np.uint8).reshape(
        len(sequences), length
    )
    return int(min(_hamming_to_rest(codes, i).min() for i in range(len(sequences) - 1)))


def _closest_pairs(rows: Sequence[BarcodeRow], distance: int, limit: int = 5) -> list[str]:
    sequences = [row.sequence for row in rows]
    codes = np.frombuffer("".join(sequences).encode("ascii"), dtype=np.uint8).reshape(
        len(sequences), len(sequences[0])
    )
    found = []
    for first in range(len(rows) - 1):
        for offset in np.flatnonzero(_hamming_to_rest(codes, first) == distance):
            second = rows[first + 1 + int(offset)]
            found.append(
                f"{rows[first].sequence} ({rows[first].set_id} {rows[first].well_label}) / "
                f"{second.sequence} ({second.set_id} {second.well_label})"
            )
            if len(found) == limit:
                return found
    return found


def _build_round(
    rnd: int,
    sets: Sequence[barcode_sets.BarcodeSet],
    *,
    declared_winds: frozenset[int] | None,
    restrict: bool,
    min_hamming_required: int,
) -> RoundWhitelist:
    """Concatenate ``sets`` into the whitelist of round ``rnd`` and check it."""
    where = f"Round {rnd}"
    expected_stypes = barcode_sets.ROUND1_STYPES if rnd == 1 else barcode_sets.LIGATION_STYPES
    for barcode_set in sets:
        if rnd not in barcode_set.allowed_rounds:
            allowed = ",".join(str(r) for r in barcode_set.allowed_rounds)
            raise LayoutError(
                f"{where}: barcode set {barcode_set.set_id} is allowed in round(s) "
                f"{allowed} only (its allowed_rounds header); it cannot be used here"
            )
        if not barcode_set.stypes <= expected_stypes:
            raise LayoutError(
                f"{where}: barcode set {barcode_set.set_id} has stype "
                f"{sorted(barcode_set.stypes)}; Round 1 accepts only T/R rows and "
                "Rounds 2/3 only L rows"
            )
    lengths = sorted({barcode_set.sequence_length for barcode_set in sets})
    if len(lengths) != 1:
        raise LayoutError(
            f"{where}: sets {', '.join(s.set_id for s in sets)} have barcode lengths "
            f"{lengths}; one round uses one length"
        )

    n_plates = sum(barcode_set.plates for barcode_set in sets)
    entries = []
    bci_offset = 0
    for barcode_set, plate_offset in zip(sets, set_plate_offsets(sets)):
        for row in barcode_set.rows:
            plate = plate_offset + row.plate
            entries.append(
                (barcode_set, row, plate, well_index(plate, row.well), bci_offset + row.bci)
            )
        bci_offset += barcode_set.max_bci
    width = max(2, len(str(max(entry[3] for entry in entries))))

    rows = []
    for barcode_set, row, plate, wind, bci in entries:
        rows.append(
            BarcodeRow(
                sequence=row.sequence,
                bci=bci,
                wind=wind,
                windzp=f"{wind:0{width}d}",
                well=row.well,
                plate=plate,
                well_label=row.well if n_plates == 1 else f"p{plate}.{row.well}",
                set_id=barcode_set.set_id,
                set_plate=row.plate,
                set_bci=row.bci,
                stype=row.stype,
                uid=row.uid,
                declared=declared_winds is None or wind in declared_winds,
            )
        )

    first_seen: dict[str, BarcodeRow] = {}
    for row in rows:
        other = first_seen.setdefault(row.sequence, row)
        if other is not row:
            raise LayoutError(
                f"{where}: sequence {row.sequence} is in the whitelist twice "
                f"({other.set_id} {other.well_label} and {row.set_id} {row.well_label}). "
                "Sets that share barcodes cannot be combined in one round"
            )
    observed = minimum_hamming([row.sequence for row in rows])
    if observed < min_hamming_required:
        pairs = "; ".join(_closest_pairs(rows, observed))
        raise LayoutError(
            f"{where}: the minimum pairwise Hamming distance of the whitelist is "
            f"{observed}, below barcode_layout.min_hamming = {min_hamming_required} "
            f"(closest pairs: {pairs}). Use sets designed to be combined, or lower "
            "barcode_layout.min_hamming knowingly"
        )

    filtered = restrict and rnd != 1
    return RoundWhitelist(
        rnd=rnd,
        sets=tuple(sets),
        barcode_rows=tuple(rows),
        table=pd.DataFrame(rows, columns=list(TABLE_COLUMNS)),
        by_sequence={row.sequence: row for row in rows if row.declared or not filtered},
        n_wells=len({row.wind for row in rows}),
        n_plates=n_plates,
        width=width,
        min_hamming=observed,
        sequence_length=lengths[0],
        label_by_wind={row.wind: row.well_label for row in rows},
    )


# --------------------------------------------------------------------------
# Layout
# --------------------------------------------------------------------------


def _canonical_sha256(payload: Any) -> str:
    text = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def _whitelist_identity(
    structure: ReadStructure, rounds: Mapping[int, RoundWhitelist], restrict: bool
) -> str:
    payload: dict[str, Any] = {
        "read_structure": {
            "umi": list(structure.umi),
            "rounds": {str(rnd): list(structure.rounds[rnd]) for rnd in ROUNDS},
            "linkers": [[l.span[0], l.span[1], l.sequence] for l in structure.linkers],
        },
        "rounds": {
            str(rnd): sorted(
                [row.sequence, row.wind, row.stype, row.bci]
                for row in rounds[rnd].barcode_rows
            )
            for rnd in ROUNDS
        },
        "restrict_to_declared_wells": bool(restrict),
    }
    if restrict:
        payload["declared_winds"] = {
            str(rnd): sorted(rounds[rnd].declared_winds) for rnd in (2, 3)
        }
    return _canonical_sha256(payload)


def _layout_identity(
    whitelist_identity: str,
    samples: Mapping[str, frozenset[int]],
    excluded: frozenset[int] = frozenset(),
) -> str:
    payload: dict[str, Any] = {
        "whitelist_identity": whitelist_identity,
        "samples": {name: sorted(winds) for name, winds in samples.items()},
    }
    if excluded:
        # Only when present, so layouts without excluded wells keep their identity.
        # The free-text reason does not enter.
        payload["excluded_round1_winds"] = sorted(excluded)
    return _canonical_sha256(payload)


@dataclass(frozen=True, eq=False)
class BarcodeLayout:
    """The barcode layout of one library (DESIGN.md section 4.5). Immutable."""

    library: str
    legacy: bool  # built from a Parse-made process directory
    read_structure: ReadStructure
    rounds: dict[int, RoundWhitelist]
    samples: dict[str, frozenset[int]]  # sample -> Round-1 winds, insertion-ordered
    restrict_to_declared_wells: bool
    whitelist_identity: str
    layout_identity: str | None  # None when legacy
    min_hamming: int  # the threshold the whitelists were checked against
    round1_denominator_rule: str  # "whitelist_wells" | "sample_wells"
    # Round-1 wells loaded but in no sample of this run (B2C section 3.5).
    excluded_round1: frozenset[int] = frozenset()
    excluded_round1_reason: str | None = None
    _sample_by_wind: dict[int, str] = field(init=False, repr=False)

    def __post_init__(self) -> None:
        by_wind: dict[int, str] = {}
        for sample, winds in self.samples.items():
            for wind in winds:
                by_wind[wind] = sample
        object.__setattr__(self, "_sample_by_wind", by_wind)

    def _round(self, rnd: int) -> RoundWhitelist:
        if rnd not in self.rounds:
            raise LayoutError(f"barcode round must be 1, 2 or 3; got {rnd!r}")
        return self.rounds[rnd]

    def windzp(self, rnd: int, wind: int) -> str:
        """Zero-padded well index of round ``rnd``."""
        whitelist = self._round(rnd)
        if wind not in whitelist.label_by_wind:
            raise LayoutError(
                f"library {self.library}: well index {wind!r} is not in the Round "
                f"{rnd} whitelist"
            )
        return f"{wind:0{whitelist.width}d}"

    def cell_key(self, w1: int, w2: int, w3: int) -> str:
        """``w1_w2_w3`` with each well index zero-padded to its round width."""
        return "_".join(self.windzp(rnd, wind) for rnd, wind in zip(ROUNDS, (w1, w2, w3)))

    def parse_cell_key(self, key: str) -> tuple[int, int, int]:
        """Inverse of :meth:`cell_key`; rejects keys of another width or layout."""
        parts = key.split("_") if isinstance(key, str) else []
        if len(parts) != 3:
            raise LayoutError(
                f"library {self.library}: cell key {key!r} is not of the form w1_w2_w3"
            )
        winds = []
        for rnd, part in zip(ROUNDS, parts):
            whitelist = self.rounds[rnd]
            if (
                len(part) != whitelist.width
                or not (part.isascii() and part.isdigit())
                or int(part) not in whitelist.label_by_wind
            ):
                raise LayoutError(
                    f"library {self.library}: cell key {key!r} does not fit this "
                    f"layout (Round {rnd} uses {whitelist.width}-digit well indices "
                    f"of {whitelist.n_wells} wells); it was made with another layout"
                )
            winds.append(int(part))
        return winds[0], winds[1], winds[2]

    def well_label(self, rnd: int, wind: int) -> str:
        """``A1`` when the round has one plate, ``p<P>.A1`` otherwise."""
        whitelist = self._round(rnd)
        if wind not in whitelist.label_by_wind:
            raise LayoutError(
                f"library {self.library}: well index {wind!r} is not in the Round "
                f"{rnd} whitelist"
            )
        return whitelist.label_by_wind[wind]

    def sample_for_round1_wind(self, w1: int) -> str | None:
        """Sample of a Round-1 well, or ``None`` for a whitelist well in no sample.

        An excluded well (B2C section 3.5) is in no sample, so it gives ``None``.
        """
        if w1 not in self.rounds[1].label_by_wind:
            raise LayoutError(
                f"library {self.library}: well index {w1!r} is not in the Round 1 whitelist"
            )
        return self._sample_by_wind.get(w1)

    def round1_well_state(self, w1: int) -> str:
        """``sample``, ``excluded`` or ``undeclared`` for a Round-1 whitelist well."""
        if self.sample_for_round1_wind(w1) is not None:
            return WELL_STATE_SAMPLE
        if w1 in self.excluded_round1:
            return WELL_STATE_EXCLUDED
        return WELL_STATE_UNDECLARED

    def allowed_round1_winds(self) -> frozenset[int]:
        """Union of the Round-1 well indices of all samples."""
        return frozenset(self._sample_by_wind)

    def excluded_round1_winds(self) -> frozenset[int]:
        """Round-1 well indices declared excluded for this library (may be empty)."""
        return self.excluded_round1

    def kept_round1_winds(self) -> frozenset[int]:
        """Round-1 well indices whose reads are kept: sample wells and excluded wells."""
        return frozenset(self._sample_by_wind) | self.excluded_round1

    def round1_denominator(self) -> int:
        """Wells that a sample's well count is scaled against in cell calling.

        The number of distinct Round-1 wells of the whitelist for legacy kits
        (Parse's rule), and the number of wells in the union of the library's
        samples for ``barcode_layout`` configs (DESIGN.md section 7.5).
        Excluded wells are never counted (DESIGN.md section 18, item 2).
        """
        if self.round1_denominator_rule == DENOMINATOR_WHITELIST_WELLS:
            return self.rounds[1].n_wells - len(self.excluded_round1)
        return len(self._sample_by_wind)

    def barcode_space(self) -> int:
        """Barcode combinations cells of this library can occupy (DESIGN.md 15.6).

        Round-1 wells of all samples times the wells of the decoding whitelist
        of Round 2 and of Round 3 (``RoundWhitelist.by_sequence``, so the
        undeclared wells are left out under ``restrict_to_declared_wells``).
        Excluded and undeclared Round-1 wells do not count.
        """
        space = len(self._sample_by_wind)
        for rnd in (2, 3):
            space *= len({row.wind for row in self.rounds[rnd].by_sequence.values()})
        return space

    def to_canonical(self) -> dict[str, Any]:
        """A JSON-ready description from which the layout can be rebuilt."""
        rounds = {}
        for rnd in ROUNDS:
            whitelist = self.rounds[rnd]
            rounds[str(rnd)] = {
                "sets": [
                    {
                        "set_id": barcode_set.set_id,
                        "plates": barcode_set.plates,
                        "allowed_rounds": list(barcode_set.allowed_rounds),
                        "table_sha256": barcode_set.table_sha256,
                        "rows": ["\t".join(str(v) for v in row) for row in barcode_set.rows],
                    }
                    for barcode_set in whitelist.sets
                ],
                "n_plates": whitelist.n_plates,
                "n_wells": whitelist.n_wells,
                "n_barcodes": len(whitelist.table),
                "width": whitelist.width,
                "min_hamming": whitelist.min_hamming,
                "declared_winds": sorted(whitelist.declared_winds),
            }
        canonical = {
            "schema": LAYOUT_SCHEMA,
            "read_structure": self.read_structure.to_canonical(),
            "set_row_columns": list(barcode_sets.COLUMNS),
            "rounds": rounds,
            "samples": {name: sorted(winds) for name, winds in self.samples.items()},
            "restrict_to_declared_wells": self.restrict_to_declared_wells,
            "min_hamming": self.min_hamming,
            "round1_denominator_rule": self.round1_denominator_rule,
        }
        if self.excluded_round1:
            # Written only when present: layouts without excluded wells keep
            # their canonical form (and run definitions) unchanged.
            canonical["excluded_round1_wells"] = {
                "winds": sorted(self.excluded_round1),
                "wells": [
                    self.rounds[1].label_by_wind[wind] for wind in sorted(self.excluded_round1)
                ],
                "reason": self.excluded_round1_reason,
            }
        return canonical


def _assemble_layout(
    *,
    library: str,
    legacy: bool,
    structure: ReadStructure,
    round_sets: Mapping[int, Sequence[barcode_sets.BarcodeSet]],
    samples: Mapping[str, frozenset[int]],
    declared: Mapping[int, frozenset[int] | None],
    restrict: bool,
    min_hamming: int,
    denominator_rule: str,
    excluded: frozenset[int] = frozenset(),
    excluded_reason: str | None = None,
    excluded_key: str = "excluded_round1_wells",
) -> BarcodeLayout:
    """Build the rounds, run the cross-round checks and compute the identities."""
    if not samples:
        raise LayoutError(f"library {library}: no sample is defined")
    owners: dict[int, str] = {}
    for sample, winds in samples.items():
        if not winds:
            raise LayoutError(f"library {library}: sample {sample} has no Round-1 wells")
        for wind in sorted(winds):
            if wind in owners:
                raise LayoutError(
                    f"library {library}: samples {owners[wind]} and {sample} share "
                    "Round-1 wells; samples must be disjoint"
                )
            owners[wind] = sample

    rounds = {}
    for rnd in ROUNDS:
        rounds[rnd] = _build_round(
            rnd,
            round_sets[rnd],
            declared_winds=frozenset(owners) if rnd == 1 else declared[rnd],
            restrict=restrict,
            min_hamming_required=min_hamming,
        )
        window = structure.rounds[rnd][1] - structure.rounds[rnd][0]
        if window != rounds[rnd].sequence_length:
            raise LayoutError(
                f"Round {rnd}: the read structure {structure.name} reads a "
                f"{window}-nt barcode but the sets hold "
                f"{rounds[rnd].sequence_length}-nt sequences"
            )
        if not rounds[rnd].by_sequence:
            raise LayoutError(f"Round {rnd}: no barcode is left after restricting to declared wells")
    unknown = sorted(set(owners) - set(rounds[1].label_by_wind))
    if unknown:
        raise LayoutError(
            f"library {library}: sample wells with index {unknown} are not in the "
            "Round 1 whitelist"
        )
    excluded = frozenset(excluded)
    unknown = sorted(excluded - set(rounds[1].label_by_wind))
    if unknown:
        raise LayoutError(
            f"library {library}: excluded wells with index {unknown} are not in the "
            f"Round 1 whitelist ({excluded_key})"
        )
    both = sorted(excluded & set(owners))
    if both:
        listed = ", ".join(
            f"{rounds[1].label_by_wind[wind]} (sample {owners[wind]})" for wind in both
        )
        raise LayoutError(
            f"library {library}: Round-1 wells {listed} are both in a sample and in "
            f"{excluded_key}; a well may not be both. Remove them from one of the two"
        )
    if excluded and (not isinstance(excluded_reason, str) or not excluded_reason.strip()):
        raise LayoutError(
            f"library {library}: {excluded_key}.reason must say why the wells are excluded"
        )

    whitelist_identity = _whitelist_identity(structure, rounds, restrict)
    return BarcodeLayout(
        library=library,
        legacy=legacy,
        read_structure=structure,
        rounds=rounds,
        samples={name: frozenset(winds) for name, winds in samples.items()},
        restrict_to_declared_wells=restrict,
        whitelist_identity=whitelist_identity,
        layout_identity=(
            None if legacy else _layout_identity(whitelist_identity, samples, excluded)
        ),
        min_hamming=min_hamming,
        round1_denominator_rule=denominator_rule,
        excluded_round1=excluded,
        excluded_round1_reason=excluded_reason if excluded else None,
    )


def split_prefixed_key(key: str) -> tuple[int, str]:
    """Split ``<position>_<w1>_<w2>_<w3>`` into ``(position, "w1_w2_w3")``.

    Keys of Step 4 and Step 5 carry the positional sublibrary prefix: the
    0-based position of the library in ``libraries[]`` (B2C section 9f). This
    is the one place that removes it; parse the returned three-well key with
    :meth:`BarcodeLayout.parse_cell_key` of that library's layout, which also
    checks the widths. The position is digits without leading zeros.
    """
    parts = key.split("_") if isinstance(key, str) else []
    if len(parts) != 4 or not all(part.isascii() and part.isdigit() for part in parts):
        raise LayoutError(
            f"key {key!r} is not of the form <sublibrary position>_<w1>_<w2>_<w3> "
            "(for example 0_01_87_12)"
        )
    prefix = parts[0]
    if prefix != str(int(prefix)):
        raise LayoutError(
            f"key {key!r}: the sublibrary position {prefix!r} has a leading zero; "
            "positions are written as plain numbers (0, 1, ...)"
        )
    return int(prefix), "_".join(parts[1:])


# --------------------------------------------------------------------------
# Layout from a config
# --------------------------------------------------------------------------


def _round_winds(value: Any, sets: Sequence[barcode_sets.BarcodeSet], key: str) -> frozenset[int]:
    """Well indices named by a spec (one set) or a ``{set_id: spec}`` mapping."""
    offsets = dict(zip((s.set_id for s in sets), set_plate_offsets(sets)))
    by_id = {s.set_id: s for s in sets}
    if isinstance(value, Mapping):
        specs = dict(value)
        for set_id in specs:
            if not isinstance(set_id, str) or set_id not in by_id:
                raise LayoutError(
                    f"config key {key}: {set_id!r} is not a set of this round "
                    f"(sets: {', '.join(by_id)}); keys of the mapping are set ids"
                )
    elif len(sets) == 1:
        specs = {sets[0].set_id: value}
    else:
        raise LayoutError(
            f"config key {key}: the round has several sets ({', '.join(by_id)}), so "
            f"wells are written as a mapping {{set_id: spec}}; got {value!r}"
        )
    winds: set[int] = set()
    for set_id, spec in specs.items():
        try:
            wells = parse_wells(spec, by_id[set_id])
        except LayoutError as error:
            raise LayoutError(f"config key {key} (set {set_id}): {error}") from None
        winds.update(well_index(offsets[set_id] + plate, well) for plate, well in wells)
    return frozenset(winds)


def _legacy_samples_hint(cfg: Mapping, round1_sets: Sequence[barcode_sets.BarcodeSet]) -> str:
    """Leading clause naming the kit-style keys a translated sample came from (it comes
    first: the translated well list in the detail can be long)."""
    splitpipe = cfg.get("splitpipe") if isinstance(cfg.get("splitpipe"), Mapping) else {}
    sets = ", ".join(f"{s.set_id} ({len(s.wells)} wells)" for s in round1_sets)
    return (
        "kit-style config: check splitpipe.kit and splitpipe.sample_wells against the run "
        f"sheet. The samples are splitpipe.sample_wells {splitpipe.get('sample_wells')!r} and "
        f"Round 1 is {sets}, the set of splitpipe.kit {splitpipe.get('kit')!r} with "
        f"splitpipe.chemistry {splitpipe.get('chemistry')!r}. Detail"
    )


def _all_sample_names(cfg: Mapping) -> list[str]:
    names = []
    block_samples = cfg["barcode_layout"].get("samples")
    if isinstance(block_samples, Mapping):
        names.extend(block_samples)
    for entry in cfg["libraries"]:
        if isinstance(entry.get("samples"), Mapping):
            names.extend(entry["samples"])
    return names


def load_layout(
    cfg: Mapping, config_path: str | os.PathLike | None, library: str, *, quiet: bool = False
) -> BarcodeLayout:
    """Build the layout of ``library`` from a config (v3 block or legacy keys).

    Runs every load-time check of DESIGN.md sections 4.1-4.4 and, unless
    ``quiet``, prints the expanded well count per sample and an 8 x 12 map of
    each Round-1 plate. ``config_path`` locates relative
    ``paths.barcode_set_dirs`` entries and is named in messages.
    """
    translated = pipeline_config.translate_legacy(cfg, config_path)
    pipeline_config.validate_blocks(translated)
    block = translated.get("barcode_layout")
    if block is None:
        raise LayoutError(
            f"{config_path or 'config'}: no barcode layout. Add a barcode_layout block "
            "(README.md, section 'Configure a run'), or the legacy keys splitpipe.kit, "
            "splitpipe.chemistry, splitpipe.sample_wells and libraries[].sample_name"
        )
    entry = pipeline_config.library_entry(translated, library)

    if block.get("schema") != LAYOUT_SCHEMA or isinstance(block.get("schema"), bool):
        raise LayoutError(
            f"config key barcode_layout.schema must be {LAYOUT_SCHEMA}; "
            f"got {block.get('schema')!r}"
        )
    structure = resolve_read_structure(block.get("read_structure"))
    min_hamming = block.get("min_hamming", DEFAULT_MIN_HAMMING)
    if isinstance(min_hamming, bool) or not isinstance(min_hamming, int) or min_hamming < 1:
        raise LayoutError(
            f"config key barcode_layout.min_hamming must be a positive integer; "
            f"got {min_hamming!r}"
        )
    flags = {}
    for flag in ("restrict_to_declared_wells", "accept_unpinned_stock"):
        flags[flag] = block.get(flag, False)
        if not isinstance(flags[flag], bool):
            raise LayoutError(f"config key barcode_layout.{flag} must be true or false")

    names = pipeline_config.library_names(translated)
    for name in names:
        check_name("sublibrary", name, well_like_allowed=True)
    _check_unique("sublibrary", names)
    sample_names = _all_sample_names(translated)
    for name in sample_names:
        check_name("sample", name)
    _check_unique("sample", sample_names)

    try:
        set_library = barcode_sets.load_set_library(
            pipeline_config.barcode_set_dirs(translated, config_path),
            accept_unpinned_stock=flags["accept_unpinned_stock"],
        )
    except barcode_sets.BarcodeSetError as error:
        raise LayoutError(str(error)) from None

    round_sets: dict[int, list[barcode_sets.BarcodeSet]] = {}
    for rnd in ROUNDS:
        key = f"barcode_layout.round{rnd}"
        round_block = block.get(f"round{rnd}")
        set_ids = round_block.get("sets") if isinstance(round_block, Mapping) else None
        if (
            not isinstance(set_ids, list)
            or not set_ids
            or not all(isinstance(set_id, str) for set_id in set_ids)
        ):
            raise LayoutError(
                f"config key {key}.sets must be a non-empty list of barcode set ids "
                "(the order defines the plate order of the round)"
            )
        if len(set(set_ids)) != len(set_ids):
            raise LayoutError(f"config key {key}.sets names a set twice: {set_ids}")
        for set_id in set_ids:
            check_name("barcode set", set_id)
        try:
            round_sets[rnd] = [set_library.get(set_id) for set_id in set_ids]
        except barcode_sets.BarcodeSetError as error:
            raise LayoutError(f"config key {key}.sets: {error}") from None
    _check_unique("barcode set", [s.set_id for rnd in ROUNDS for s in round_sets[rnd]])

    declared: dict[int, frozenset[int] | None] = {1: None}
    for rnd in (2, 3):
        wells = block[f"round{rnd}"].get("wells")
        if wells is None:
            declared[rnd] = None
            continue
        key = f"barcode_layout.round{rnd}.wells"
        named = _round_winds(wells, round_sets[rnd], key)
        if isinstance(wells, Mapping):
            # Sets that the mapping does not mention keep all their wells.
            offsets = set_plate_offsets(round_sets[rnd])
            for barcode_set, offset in zip(round_sets[rnd], offsets):
                if barcode_set.set_id not in wells:
                    named |= {
                        well_index(offset + plate, well) for plate, well in barcode_set.wells
                    }
        declared[rnd] = named

    own_samples = entry.get("samples")
    if own_samples is not None:
        sample_specs, sample_key = own_samples, f"libraries[{library}].samples"
    else:
        sample_specs, sample_key = block.get("samples"), "barcode_layout.samples"
    if not isinstance(sample_specs, Mapping) or not sample_specs:
        raise LayoutError(
            f"library {library} has no samples: set barcode_layout.samples (sample -> "
            "Round-1 wells, applied to every library) or libraries[].samples"
        )
    try:
        samples = {
            name: _round_winds(spec, round_sets[1], f"{sample_key}.{name}")
            for name, spec in sample_specs.items()
        }
    except LayoutError as error:
        if not pipeline_config.is_legacy_layout(translated):
            raise
        # The sample keys above exist only in the translation of a kit-style
        # config: name the keys the user wrote (a wrong kit shows up here).
        raise LayoutError(f"{_legacy_samples_hint(translated, round_sets[1])}: {error}") from None
    excluded_key = f"libraries[{library}].excluded_round1_wells"
    excluded: frozenset[int] = frozenset()
    excluded_reason = None
    excluded_block = entry.get("excluded_round1_wells")
    if excluded_block is not None:
        excluded = _round_winds(excluded_block["wells"], round_sets[1], f"{excluded_key}.wells")
        excluded_reason = excluded_block["reason"].strip()

    legacy_config = pipeline_config.is_legacy_layout(translated)
    layout = _assemble_layout(
        library=library,
        legacy=False,
        structure=structure,
        round_sets=round_sets,
        samples=samples,
        declared=declared,
        restrict=flags["restrict_to_declared_wells"],
        min_hamming=min_hamming,
        denominator_rule=(
            DENOMINATOR_WHITELIST_WELLS if legacy_config else DENOMINATOR_SAMPLE_WELLS
        ),
        excluded=excluded,
        excluded_reason=excluded_reason,
        excluded_key=excluded_key,
    )
    if not quiet:
        print(format_layout_report(layout))
        declared_ids = {s.set_id for rnd in ROUNDS for s in round_sets[rnd]}
        for first, second in set_library.same_sequences_different_wells():
            if {first.split(":")[0], second.split(":")[0]} & declared_ids:
                print(
                    f"[barcode_layout] info: {first} and {second} hold the same "
                    "sequences in different wells; reads cannot tell them apart, so "
                    "check the declared set against the plate that was used"
                )
        sys.stdout.flush()
    return layout


def format_layout_report(layout: BarcodeLayout) -> str:
    """Well count per sample and an 8 x 12 map of every Round-1 plate.

    Map cells: the sample number, ``x`` for an excluded well, ``.`` for any
    other whitelist well in no sample, and a blank for a well the sets have no
    barcode for.
    """
    round1 = layout.rounds[1]
    numbers = {name: index for index, name in enumerate(layout.samples, start=1)}
    cell = max(2, len(str(len(numbers))))
    excluded = layout.excluded_round1_winds()
    lines = [
        f"[barcode_layout] library {layout.library}: read structure "
        f"{layout.read_structure.name}; "
        + "; ".join(
            f"Round {rnd} {'+'.join(layout.rounds[rnd].set_ids)} "
            f"({len(layout.rounds[rnd].table)} barcodes, {layout.rounds[rnd].n_wells} wells)"
            for rnd in ROUNDS
        ),
        f"[barcode_layout] cell key widths {'_'.join(str(layout.rounds[r].width) for r in ROUNDS)}; "
        f"whitelist_identity {layout.whitelist_identity}",
        "[barcode_layout] Round-1 wells per sample:",
    ]
    for name, winds in layout.samples.items():
        lines.append(f"  {numbers[name]:>{cell}} = {name}: {len(winds)} wells")
    if excluded:
        lines.append(
            f"  {'x':>{cell}} = excluded ({layout.excluded_round1_reason}): "
            f"{len(excluded)} wells"
        )
    unassigned = round1.n_wells - len(layout.allowed_round1_winds()) - len(excluded)
    lines.append(f"  {'.':>{cell}} = in no sample: {unassigned} wells")
    per_plate = barcode_sets.WELLS_PER_PLATE
    offsets = set_plate_offsets(round1.sets)
    for plate in range(1, round1.n_plates + 1):
        owner = [s.set_id for s, offset in zip(round1.sets, offsets) if offset < plate][-1]
        lines.append(f"[barcode_layout] Round-1 plate {plate} (set {owner}):")
        lines.append(
            "    " + " ".join(f"{column:>{cell}}" for column in range(1, barcode_sets.WELL_COLUMNS + 1))
        )
        for row_index, letter in enumerate(barcode_sets.WELL_ROWS):
            cells = []
            for column in range(1, barcode_sets.WELL_COLUMNS + 1):
                wind = (plate - 1) * per_plate + row_index * barcode_sets.WELL_COLUMNS + column
                if wind not in round1.label_by_wind:
                    cells.append(" " * cell)
                elif wind in excluded:
                    cells.append(f"{'x':>{cell}}")
                else:
                    sample = layout.sample_for_round1_wind(wind)
                    cells.append(f"{numbers[sample] if sample else '.':>{cell}}")
            lines.append(f"  {letter} " + " ".join(cells).rstrip())
    return "\n".join(lines)


# --------------------------------------------------------------------------
# Run definition and barcode table files
# --------------------------------------------------------------------------


def process_vintage(process_dir: str | os.PathLike) -> str:
    """``"native"`` or ``"legacy"`` for a library's ``process`` directory.

    Native: ``run_definition.json`` exists. Legacy (Parse-made):
    ``run_proc_def.json`` exists. Both or neither is an error.
    """
    folder = Path(process_dir)
    native = (folder / RUN_DEFINITION_NAME).exists()
    legacy = (folder / LEGACY_RUN_DEFINITION_NAME).exists()
    if native and legacy:
        raise LayoutError(
            f"{folder} holds both {RUN_DEFINITION_NAME} and {LEGACY_RUN_DEFINITION_NAME}: "
            "a native and a Parse-made run were written into one directory. Use a new "
            "output directory for native runs (docs/MIGRATING_TO_V3.md)"
        )
    if not native and not legacy:
        raise LayoutError(
            f"{folder} holds neither {RUN_DEFINITION_NAME} nor "
            f"{LEGACY_RUN_DEFINITION_NAME}; Step 1a has not written this directory"
        )
    return "native" if native else "legacy"


def _record(value: Any, keys: Sequence[str], label: str) -> dict[str, Any]:
    """Read ``keys`` from a mapping or from attributes of an object."""
    record = {}
    for key in keys:
        if isinstance(value, Mapping):
            if key not in value:
                raise LayoutError(f"write_run_definition: {label} lacks {key!r}")
            record[key] = value[key]
        elif hasattr(value, key):
            record[key] = getattr(value, key)
        else:
            raise LayoutError(f"write_run_definition: {label} lacks attribute {key!r}")
    return record


def _pair_record(pair: Any) -> dict[str, str]:
    if isinstance(pair, (tuple, list)) and len(pair) == 2:
        return {"r1": str(pair[0]), "r2": str(pair[1])}
    return {key: str(value) for key, value in _record(pair, ("r1", "r2"), "a FASTQ pair").items()}


def _code_sha256() -> str:
    """``grna_io.code_sha256`` (DESIGN.md 18.2 item 7), imported on first use."""
    try:
        import scripts.grna_io as grna_io
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.grna_io"):
            raise
        import grna_io
    return grna_io.code_sha256()


def _peak_rss_bytes():
    """``grna_io.peak_rss_bytes`` (DESIGN.md 18.4 item 11), imported on first use."""
    try:
        import scripts.grna_io as grna_io
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.grna_io"):
            raise
        import grna_io
    return grna_io.peak_rss_bytes()


def write_run_definition(
    process_dir: str | os.PathLike,
    layout: BarcodeLayout,
    *,
    pipeline_version: str,
    arm: str,
    decoder_profile: Any,
    calibration: Any,
    genome_dir: str,
    reference_identity: str,
    fastq_pairs: Sequence[Any],
    fastq_identity: str,
    chunk_pairs: int,
    detection: Mapping[str, Any],
    settings_identity: str,
) -> str:
    """Write ``process/run_definition.json`` (schema 1) atomically; return its path.

    ``decoder_profile`` is a ``pipeline_config.DecoderProfile`` (or a mapping of
    its fields); ``calibration`` a mapping or object carrying ``n_sampled``,
    ``n_perfect``, ``threshold``, ``window_used``, ``first_record`` and
    ``short_input``; ``fastq_pairs`` the resolved pairs in order (objects or
    mappings with ``r1`` and ``r2``, pair 0 being the calibration pair);
    ``detection`` a mapping with exactly ``verdict``, ``enabled``,
    ``on_mismatch``, ``overrides`` and ``report``, plus optionally
    ``auto_detect_overrides``. The definition also records ``code_sha256``
    (``grna_io.code_sha256``; informational, never compared) and
    ``peak_rss_bytes`` (``grna_io.peak_rss_bytes``; the same).
    """
    if layout.legacy:
        raise LayoutError(
            "write_run_definition: a layout read from a Parse-made process directory "
            "cannot be written as a native run definition"
        )
    if arm not in pipeline_config.ARMS:
        raise LayoutError(f"write_run_definition: arm must be gex or grna; got {arm!r}")
    if isinstance(decoder_profile, Mapping):
        profile = dict(decoder_profile)
    elif callable(getattr(decoder_profile, "to_dict", None)):
        # Not an isinstance test: a script that imports pipeline_config under its
        # bare name holds a DecoderProfile class distinct from the one this
        # module sees as scripts.pipeline_config.DecoderProfile.
        profile = dict(decoder_profile.to_dict())
    else:
        raise LayoutError(
            "write_run_definition: decoder_profile must be a DecoderProfile or a mapping"
        )
    if (not isinstance(detection, Mapping)
            or not set(DETECTION_RECORD_KEYS) <= set(detection)
            or not set(detection) <= set(DETECTION_RECORD_KEYS) | set(DETECTION_OPTIONAL_KEYS)):
        raise LayoutError(
            "write_run_definition: detection must be a mapping with exactly the keys "
            f"{', '.join(DETECTION_RECORD_KEYS)} (and optionally "
            f"{', '.join(DETECTION_OPTIONAL_KEYS)})"
        )

    round1 = layout.rounds[1]
    definition = {
        "schema": RUN_DEFINITION_SCHEMA,
        "pipeline_version": str(pipeline_version),
        "library": layout.library,
        "arm": arm,
        "legacy": False,
        "layout": layout.to_canonical(),
        "whitelist_identity": layout.whitelist_identity,
        "layout_identity": layout.layout_identity,
        "samples": {
            name: {
                "wells": [round1.label_by_wind[wind] for wind in sorted(winds)],
                "winds": sorted(winds),
            }
            for name, winds in layout.samples.items()
        },
        "decoder": {
            "profile": profile,
            "calibration": _record(calibration, CALIBRATION_RECORD_KEYS, "calibration"),
        },
        "preprocess": {"chunk_pairs": int(chunk_pairs)},
        "genome": {
            "genome_dir": str(genome_dir),
            "reference_identity": str(reference_identity),
        },
        "inputs": {
            "pairs": [_pair_record(pair) for pair in fastq_pairs],
            "calibration_pair": 0,
            "identity_sha256": str(fastq_identity),
        },
        "detection": {key: detection[key] for key in DETECTION_RECORD_KEYS + DETECTION_OPTIONAL_KEYS
                      if key in detection},
        "settings_identity": str(settings_identity),
        "code_sha256": _code_sha256(),
        "peak_rss_bytes": _peak_rss_bytes(),
    }
    text = json.dumps(definition, indent=2, ensure_ascii=True) + "\n"
    return barcode_sets.write_text_atomic(Path(process_dir) / RUN_DEFINITION_NAME, text)


def read_run_definition(process_dir: str | os.PathLike) -> dict:
    """Read and structurally check ``process/run_definition.json``."""
    path = Path(process_dir) / RUN_DEFINITION_NAME
    if not path.exists():
        raise LayoutError(f"{path} does not exist; Step 1a has not completed preprocess")
    try:
        definition = json.loads(path.read_text(encoding="ascii"))
    except ValueError as error:  # not JSON, or not ASCII
        raise LayoutError(
            f"{path}: not a readable run definition ({error}); the file is damaged, "
            "re-run the preprocess stage"
        ) from None
    if not isinstance(definition, dict) or definition.get("schema") != RUN_DEFINITION_SCHEMA:
        raise LayoutError(
            f"{path}: unsupported run definition schema "
            f"{definition.get('schema') if isinstance(definition, dict) else None!r}; "
            f"this pipeline reads schema {RUN_DEFINITION_SCHEMA}"
        )
    missing = [key for key in RUN_DEFINITION_KEYS if key not in definition]
    if missing:
        raise LayoutError(f"{path}: run definition lacks {', '.join(missing)}")
    return definition


def write_barcode_data_csv(process_dir: str | os.PathLike, layout: BarcodeLayout) -> str:
    """Write ``process/barcode_data.csv`` atomically; return its path.

    ``#`` comment lines, then ``bc_round`` plus the ``RoundWhitelist.table``
    columns for Rounds 1, 2, 3. ``windzp`` is text: read it with a string dtype.
    """
    buffer = io.StringIO()
    buffer.write(f"# csm barcode data v1; library {layout.library}\n")
    buffer.write(
        f"# read_structure {layout.read_structure.name}; "
        f"whitelist_identity {layout.whitelist_identity}\n"
    )
    for rnd in ROUNDS:
        buffer.write(f"# round {rnd} sets: {', '.join(layout.rounds[rnd].set_ids)}\n")
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(BARCODE_DATA_COLUMNS)
    for rnd in ROUNDS:
        for row in layout.rounds[rnd].barcode_rows:
            writer.writerow((rnd,) + tuple(row))
    return barcode_sets.write_text_atomic(
        Path(process_dir) / BARCODE_DATA_NAME, buffer.getvalue()
    )


# --------------------------------------------------------------------------
# Layout from a process directory
# --------------------------------------------------------------------------


def _layout_from_native(definition: Mapping, path: Path) -> BarcodeLayout:
    canonical = definition["layout"]
    try:
        structure = _read_structure_from_mapping(canonical["read_structure"], "layout.read_structure")
        round_sets = {}
        declared: dict[int, frozenset[int] | None] = {1: None}
        for rnd in ROUNDS:
            recorded = canonical["rounds"][str(rnd)]
            round_sets[rnd] = []
            for entry in recorded["sets"]:
                barcode_set = barcode_sets.make_barcode_set(
                    entry["set_id"],
                    [row.split("\t") for row in entry["rows"]],
                    allowed_rounds=entry["allowed_rounds"],
                    plates=entry["plates"],
                    source="run definition",
                )
                if barcode_set.table_sha256 != entry["table_sha256"]:
                    raise LayoutError(
                        f"set {entry['set_id']} does not match its recorded table_sha256"
                    )
                round_sets[rnd].append(barcode_set)
            if rnd != 1:
                declared[rnd] = frozenset(recorded["declared_winds"])
        excluded_record = canonical.get("excluded_round1_wells")
        excluded: frozenset[int] = frozenset()
        excluded_reason = None
        if excluded_record is not None:
            excluded = frozenset(excluded_record["winds"])
            excluded_reason = excluded_record["reason"]
        layout = _assemble_layout(
            library=definition["library"],
            legacy=False,
            structure=structure,
            round_sets=round_sets,
            samples={name: frozenset(winds) for name, winds in canonical["samples"].items()},
            declared=declared,
            restrict=canonical["restrict_to_declared_wells"],
            min_hamming=canonical["min_hamming"],
            denominator_rule=canonical["round1_denominator_rule"],
            excluded=excluded,
            excluded_reason=excluded_reason,
            excluded_key="layout.excluded_round1_wells",
        )
    except (KeyError, TypeError, AttributeError, barcode_sets.BarcodeSetError, LayoutError) as error:
        raise LayoutError(
            f"{path}: the recorded layout cannot be rebuilt "
            f"({type(error).__name__}: {error}); the file is "
            "damaged or was edited. Rerun Step 1a preprocess for this library"
        ) from None
    if (
        layout.whitelist_identity != definition["whitelist_identity"]
        or layout.layout_identity != definition["layout_identity"]
    ):
        raise LayoutError(
            f"{path}: the recorded identities do not match the recorded layout; the "
            "file is damaged or was edited. Rerun Step 1a preprocess for this library"
        )
    return layout


def _legacy_integer(text: str, column: str, path: Path) -> int:
    """Integer value of a Parse table cell (Parse prints counts through floats)."""
    try:
        number = float(text)
        if number != int(number):
            raise ValueError(text)
    except (ValueError, OverflowError):
        raise LayoutError(
            f"{path}: column {column} holds {text!r}, expected an integer"
        ) from None
    return int(number)


def _read_legacy_barcode_data(path: Path) -> tuple[dict[int, str], dict[int, list[dict]]]:
    """Round names and kept rows of a Parse-made ``barcode_data.csv``."""
    names: dict[int, str] = {}
    data_lines = []
    try:
        text = path.read_text(encoding="ascii")
    except UnicodeDecodeError as error:
        raise LayoutError(
            f"{path}: not ASCII ({error}); not a Parse-made barcode table"
        ) from None
    for line in text.splitlines():
        line = line.rstrip("\r")
        if line.startswith("#"):
            match = re.match(r"# Round ([123]) (\S+)", line)
            if match:
                names[int(match.group(1))] = match.group(2)
        elif line:
            data_lines.append(line)
    rows: dict[int, list[dict]] = {rnd: [] for rnd in ROUNDS}
    reader = csv.DictReader(data_lines)
    required = {"bci", "sequence", "uid", "well", "stype", "wind", "bc_round"}
    if not required <= set(reader.fieldnames or ()):
        raise LayoutError(
            f"{path}: expected the columns {', '.join(sorted(required))} of a "
            "Parse-made barcode table"
        )
    for row in reader:
        if any(row[column] is None for column in required):
            raise LayoutError(
                f"{path}: table row {reader.line_num - 1} has fewer fields than the "
                "header; the file is truncated or damaged"
            )
        rnd = _legacy_integer(row["bc_round"], "bc_round", path)
        if rnd not in ROUNDS:
            raise LayoutError(f"{path}: bc_round {row['bc_round']!r} is not 1, 2 or 3")
        if row["stype"] in barcode_sets.STYPES:  # capture-variant rows are not matched
            rows[rnd].append(row)
    return names, rows


def _layout_from_legacy(folder: Path, cfg: Mapping | None) -> BarcodeLayout:
    table_path = folder / BARCODE_DATA_NAME
    run_path = folder / LEGACY_RUN_DEFINITION_NAME
    if not table_path.exists():
        raise LayoutError(f"{table_path} does not exist next to {run_path.name}")
    names, rows = _read_legacy_barcode_data(table_path)
    try:
        run = json.loads(run_path.read_text(encoding="utf-8"))
    except ValueError as error:
        raise LayoutError(f"{run_path}: not readable as JSON ({error})") from None

    round_sets = {}
    for rnd in ROUNDS:
        if not rows[rnd]:
            raise LayoutError(f"{table_path}: no T/R/L barcode rows for round {rnd}")
        try:
            round_sets[rnd] = [
                barcode_sets.make_barcode_set(
                    f"legacy:{names.get(rnd, f'round{rnd}')}",
                    [
                        (
                            _legacy_integer(row.get("plate") or "1", "plate", table_path),
                            row["well"],
                            row["stype"],
                            row["sequence"],
                            row["uid"],
                            _legacy_integer(row["bci"], "bci", table_path),
                        )
                        for row in rows[rnd]
                    ],
                    allowed_rounds=(rnd,),
                    source="Parse-made process directory",
                    path=str(table_path),
                    validate_set_id=False,
                )
            ]
        except barcode_sets.BarcodeSetError as error:
            raise LayoutError(str(error)) from None
        for row in rows[rnd]:
            plate = _legacy_integer(row.get("plate") or "1", "plate", table_path)
            if well_index(plate, row["well"]) != _legacy_integer(row["wind"], "wind", table_path):
                raise LayoutError(
                    f"{table_path}: round {rnd} well {row['well']} plate {plate} has "
                    f"wind {row['wind']}, which is not its row-major index"
                )

    try:
        chemistry = pipeline_config.chemistry_number(run["chemistry"]["name"])
        recorded = [s for s in run["sample"]["samples"] if not s.get("meta")]
        if not recorded:
            raise KeyError("sample.samples")
        legacy_samples = {
            str(sample["name"]): parse_legacy_wells(",".join(sample["well_list"][0]))
            for sample in recorded
        }
        run_name = str(run.get("run", {}).get("run_name") or folder.parent.name)
    except (
        KeyError, IndexError, TypeError, AttributeError, pipeline_config.ConfigError
    ) as error:
        raise LayoutError(
            f"{run_path}: cannot read chemistry.name and sample.samples[].well_list[0] "
            f"({error!r})"
        ) from None
    library = run_name[4:] if run_name.startswith("gex_") else run_name

    if cfg is not None and len(legacy_samples) == 1:
        configured = [
            entry
            for entry in cfg.get("libraries") or []
            if isinstance(entry, Mapping) and entry.get("sublibrary_name") == library
        ]
        if configured:
            names_in_config = pipeline_config.library_samples(cfg, library)
            if len(names_in_config) == 1:
                legacy_samples = {names_in_config[0]: next(iter(legacy_samples.values()))}

    samples = {
        name: frozenset(well_index(plate, well) for plate, well in wells)
        for name, wells in legacy_samples.items()
    }
    return _assemble_layout(
        library=library,
        legacy=True,
        structure=READ_STRUCTURE_PRESETS["v3" if chemistry == 3 else "v2"],
        round_sets=round_sets,
        samples=samples,
        declared={1: None, 2: None, 3: None},
        restrict=False,
        min_hamming=1,
        denominator_rule=DENOMINATOR_WHITELIST_WELLS,
    )


def layout_from_run_definition(
    process_dir: str | os.PathLike, cfg: Mapping | None = None
) -> BarcodeLayout:
    """The layout a library's ``process`` directory was made with.

    Native directory: rebuilt from ``run_definition.json`` and checked against
    its recorded identities. Legacy (Parse-made) directory: built from
    ``barcode_data.csv`` (set ids ``legacy:<name>``) and the Round-1 sample
    wells ``well_list[0]`` of ``run_proc_def.json``; ``layout_identity`` is
    ``None``. ``cfg`` only supplies the sample name of a legacy library whose
    one sample Parse may have renamed.
    """
    folder = Path(process_dir)
    if process_vintage(folder) == "native":
        return _layout_from_native(read_run_definition(folder), folder / RUN_DEFINITION_NAME)
    return _layout_from_legacy(folder, cfg)
