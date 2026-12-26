#!/usr/bin/env python3
"""Reader and writer of `process/pre_align_stats.csv`.

Implements the statistics helper of DESIGN.md section 6 item 7
(`.agents/dev/native_gex_v3/DESIGN.md`). The file is a two-column CSV with the
header ``statistic,value`` and one row per key. Three stages add rows to it
(preprocess, the STAR driver, the counter); all of them go through
`update_pre_align_stats`, which

* replaces the file atomically (temporary file in the same directory, then
  rename), so a reader never sees a half-written table;
* keeps the order of the rows already present and appends new keys in the
  order given;
* writes integers as integers and never re-formats a row it does not update.

The helper does not lock the file: the stages of one library run one after
another, never at the same time.
"""

from __future__ import annotations

import math
import numbers
import os
import re
from typing import Mapping

PRE_ALIGN_STATS_NAME = "pre_align_stats.csv"
HEADER = "statistic,value"

_KEY_PATTERN = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.\-]*\Z")
_INTEGER_PATTERN = re.compile(r"[+-]?[0-9]+\Z")


class StatsError(ValueError):
    """`pre_align_stats.csv` is malformed or a value cannot be written."""


def pre_align_stats_path(process_dir: str) -> str:
    """Path of the statistics table inside a `process/` directory."""
    return os.path.join(os.fspath(process_dir), PRE_ALIGN_STATS_NAME)


def _format_value(key: str, value) -> str:
    if isinstance(value, bool) or not isinstance(value, numbers.Real):
        raise StatsError(
            f"statistic {key!r}: value {value!r} ({type(value).__name__}) is not a "
            "number; pass an int for counts and a float for fractions"
        )
    if isinstance(value, numbers.Integral):
        return str(int(value))
    number = float(value)
    if not math.isfinite(number):
        raise StatsError(
            f"statistic {key!r}: value {value!r} is not finite; readers parse every "
            "value as a number"
        )
    return repr(number)


def _parse_value(path: str, key: str, text: str) -> int | float:
    if _INTEGER_PATTERN.match(text):
        return int(text)
    try:
        return float(text)
    except ValueError:
        raise StatsError(
            f"{path}: value {text!r} of statistic {key!r} is not a number"
        ) from None


def _read_rows(path: str) -> dict[str, str]:
    """Return the rows of an existing table as ``{statistic: value text}``."""
    with open(path, "r", encoding="utf-8", newline="") as handle:
        lines = handle.read().splitlines()
    if not lines or lines[0].strip() != HEADER:
        raise StatsError(
            f"{path}: first line must be {HEADER!r}; the file is not a "
            "pre-alignment statistics table"
        )
    rows: dict[str, str] = {}
    for number, line in enumerate(lines[1:], start=2):
        if not line.strip():
            continue
        key, separator, text = line.partition(",")
        key, text = key.strip(), text.strip()
        if not separator or not key or not text or "," in text:
            raise StatsError(
                f"{path}: line {number} is not a 'statistic,value' row: {line!r}"
            )
        if key in rows:
            raise StatsError(f"{path}: statistic {key!r} appears more than once")
        rows[key] = text
    return rows


def read_pre_align_stats(process_dir: str) -> dict[str, int | float]:
    """Read `process_dir/pre_align_stats.csv` as ``{statistic: value}``.

    Values written as integers are returned as `int`, all others as `float`;
    row order is kept. A table written by a pre-v3 run may lack rows whose
    count was zero, so callers use ``.get(key, 0)`` for those.
    """
    path = pre_align_stats_path(process_dir)
    if not os.path.isfile(path):
        raise FileNotFoundError(
            f"{path} does not exist; the preprocess stage of this library has not "
            "written its statistics"
        )
    return {key: _parse_value(path, key, text) for key, text in _read_rows(path).items()}


def update_pre_align_stats(process_dir: str, rows: Mapping[str, int | float]) -> str:
    """Set the given statistics in `process_dir/pre_align_stats.csv`.

    Creates the table when it is missing. Rows already present keep their
    position (and, when not named in `rows`, their exact text); new keys are
    appended in the order of `rows`. Returns the path written.
    """
    process_dir = os.fspath(process_dir)
    if not os.path.isdir(process_dir):
        raise FileNotFoundError(f"process directory {process_dir} does not exist")
    formatted: dict[str, str] = {}
    for key, value in rows.items():
        if not isinstance(key, str) or not _KEY_PATTERN.match(key):
            raise StatsError(
                f"statistic name {key!r} is not valid; use letters, digits, '_', '.' "
                "and '-' only"
            )
        formatted[key] = _format_value(key, value)
    path = pre_align_stats_path(process_dir)
    table = _read_rows(path) if os.path.isfile(path) else {}
    table.update(formatted)
    temporary = os.path.join(
        process_dir, f".{PRE_ALIGN_STATS_NAME}.tmp.{os.getpid()}"
    )
    try:
        with open(temporary, "w", encoding="utf-8", newline="") as handle:
            handle.write(HEADER + "\n")
            for key, text in table.items():
                handle.write(f"{key},{text}\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
    return path
