#!/usr/bin/env python3
"""Import Parse stock barcode tables as ``csm-barcode-set`` files.

Implements the "Stock sets" part of DESIGN.md section 4.1 (decision D5): the
repository ships only custom barcode sets and hashes; the stock tables are
copied once, at setup, from a Parse split-pipe install the user already has.

    python scripts/import_stock_barcode_sets.py --parse-dir <paths.splitpipe_dir>

For every ``bc_data_<name>.csv`` of the install this reads the table as data,
keeps the rows whose ``stype`` is exactly ``T``, ``R`` or ``L`` (the
capture-variant rows ``X``, ``X_*`` and ``RTX_*`` are dropped), preserves
``bci``, ``uid`` and ``plate`` (default 1), and writes
``references/barcode_sets/stock/parse-<name>.tsv`` (a gitignored folder).

Checks, all recorded in ``references/barcode_sets/stock/import_report.json``:

* each set against ``references/barcode_sets/stock_expected.json`` (row count
  and ``table_sha256`` of Parse 1.6.4); a difference is an error unless
  ``--accept-different-version`` is given;
* each ``bc_dict_<name>.json`` against the native neighbourhood index
  (``barcode_decoder.RoundIndex``, DESIGN.md section 5.1): after the same
  T/R/L filter, every key of layers 0-2 must get the same minimum distance and
  the same sequences from the native index, and the native index must match
  nothing else. The check is skipped, and reported as skipped, while the
  decoder module does not exist.

No Parse code is imported or executed; only CSV and JSON files are read.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Any, Mapping, Sequence

# Fall back to the bare name only when the sibling itself is what is missing; a
# sibling whose own import fails keeps its real error.
try:
    import scripts.barcode_sets as barcode_sets
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_sets"):
        raise
    import barcode_sets

REPORT_NAME = "import_report.json"
STOCK_DIR_RELATIVE = "references/barcode_sets/stock"
MAX_DISTANCE = 2
REQUIRED_COLUMNS = ("bci", "sequence", "uid", "well", "stype")
DECODER_ABSENT = "skipped (decoder module absent)"
_DATA_NAME = re.compile(r"bc_data_(\w+)\.csv")


class StockImportError(Exception):
    """The Parse barcode directory cannot be imported as given."""


def find_barcode_dir(parse_dir: str | Path) -> Path:
    """The folder holding ``bc_data_*.csv``: ``parse_dir`` or its ``splitpipe/barcodes``."""
    root = Path(parse_dir)
    for candidate in (root, root / "splitpipe" / "barcodes"):
        if candidate.is_dir() and any(candidate.glob("bc_data_*.csv")):
            return candidate
    raise StockImportError(
        f"no bc_data_*.csv under {root} or {root / 'splitpipe' / 'barcodes'}; "
        "--parse-dir is the Parse split-pipe install (config key paths.splitpipe_dir) "
        "or its barcodes folder"
    )


def read_stock_table(path: Path) -> tuple[list[tuple], Counter]:
    """Kept rows ``(plate, well, stype, sequence, uid, bci)`` and all stype counts."""
    try:
        text = path.read_bytes().decode("ascii").replace("\r", "")
    except UnicodeDecodeError:
        raise StockImportError(f"{path}: not ASCII text") from None
    reader = csv.DictReader(text.splitlines())
    missing = [column for column in REQUIRED_COLUMNS if column not in (reader.fieldnames or ())]
    if missing:
        raise StockImportError(f"{path}: missing column(s) {', '.join(missing)}")
    kept, stypes = [], Counter()
    for row in reader:
        stype = row["stype"].strip()
        stypes[stype] += 1
        if stype not in barcode_sets.STYPES:
            continue
        kept.append(
            (
                (row.get("plate") or "1").strip(),
                row["well"].strip(),
                stype,
                row["sequence"].strip(),
                row["uid"].strip(),
                row["bci"].strip(),
            )
        )
    return kept, stypes


def filter_dictionary(
    dictionary: Mapping[str, Mapping[str, Sequence[str]]], kept: frozenset[str]
) -> dict[str, tuple[int, frozenset[str]]]:
    """Per key: the lowest layer (0-2) with a kept target, and those targets.

    This is the T/R/L target filter of the shipped tables: targets that are not
    kept sequences are dropped, and so are keys left without a target.
    """
    lowest: dict[str, tuple[int, frozenset[str]]] = {}
    for distance in range(MAX_DISTANCE + 1):
        for key, targets in dictionary.get(str(distance), {}).items():
            remaining = kept.intersection(targets)
            if remaining and key not in lowest:
                lowest[key] = (distance, frozenset(remaining))
    return lowest


def neighbourhood_check(
    sequences: Sequence[str],
    dictionary: Mapping[str, Mapping[str, Sequence[str]]],
    index_class: Any,
) -> dict[str, Any]:
    """Compare the shipped dictionary with the native index for one stock set.

    Every string over ``ACGT`` of the barcode length is queried, so the result
    covers both directions: each dictionary key resolves identically, and the
    native index matches no string the dictionary lacks.
    """
    expected = filter_dictionary(dictionary, frozenset(sequences))
    length = len(sequences[0])
    index = index_class.build(list(sequences), MAX_DISTANCE)
    mismatches = 0
    examples = []
    outside = [key for key in expected if len(key) != length or set(key) - set("ACGT")]
    for key in outside:
        mismatches += 1
        if len(examples) < 5:
            examples.append({"key": key, "problem": "dictionary key is not ACGT of the barcode length"})
    for letters in itertools.product("ACGT", repeat=length):
        key = "".join(letters)
        wanted = expected.get(key)
        got = index.candidates(key)
        native = None if got is None else (got[0], frozenset(got[1]))
        if native != wanted:
            mismatches += 1
            if len(examples) < 5:
                examples.append(
                    {
                        "key": key,
                        "dictionary": None if wanted is None else [wanted[0], sorted(wanted[1])],
                        "native": None if native is None else [native[0], sorted(native[1])],
                    }
                )
    return {
        "status": "equal" if mismatches == 0 else "different",
        "keys_in_dictionary": len(expected),
        "strings_queried": 4**length,
        "mismatches": mismatches,
        "examples": examples,
    }


def round_index_class() -> Any | None:
    """``barcode_decoder.RoundIndex``, or ``None`` while that module is absent."""
    try:
        try:
            import scripts.barcode_decoder as decoder
        except ModuleNotFoundError as error:
            if error.name not in ("scripts", "scripts.barcode_decoder"):
                raise
            import barcode_decoder as decoder
    except ModuleNotFoundError as error:
        if error.name != "barcode_decoder":
            raise
        return None
    return decoder.RoundIndex


def import_stock_sets(
    parse_dir: str | Path,
    out_dir: str | Path,
    *,
    accept_different_version: bool = False,
    expected_path: str | Path | None = None,
    write_expected_version: str | None = None,
    index_class: Any | None = None,
) -> dict[str, Any]:
    """Import every stock set; return the report (also written to ``out_dir``).

    Set files are written only when every check passes. ``index_class``
    defaults to ``barcode_decoder.RoundIndex`` when that module exists.
    """
    barcode_dir = find_barcode_dir(parse_dir)
    expected = barcode_sets.load_stock_expected(expected_path)
    if index_class is None:
        index_class = round_index_class()

    sets: dict[str, barcode_sets.BarcodeSet] = {}
    report: dict[str, Any] = {
        "schema": 1,
        "parse_dir": str(parse_dir),
        "max_distance": MAX_DISTANCE,
        "status": "ok",
        "neighbourhood_check": DECODER_ABSENT if index_class is None else "passed",
        "problems": [],
        "warnings": [],
        "sets": {},
    }
    for path in sorted(barcode_dir.glob("bc_data_*.csv")):
        match = _DATA_NAME.fullmatch(path.name)
        if match is None:
            continue
        name = match.group(1)
        set_id = f"{barcode_sets.STOCK_PREFIX}{name}"
        rows, stypes = read_stock_table(path)
        if not rows:
            report["warnings"].append(f"{path.name}: no T/R/L rows; not imported")
            continue
        rounds, warning = barcode_sets.stock_allowed_rounds(name, {row[2] for row in rows})
        if warning:
            report["warnings"].append(warning)
        barcode_set = barcode_sets.make_barcode_set(
            set_id,
            rows,
            allowed_rounds=rounds,
            description=f"Parse stock barcode set {name} (rows of stype T, R or L)",
            source=f"Parse split-pipe barcode data, {path.name}",
            path=str(path),
        )
        entry: dict[str, Any] = {
            "source_file": path.name,
            "rows_in_source": sum(stypes.values()),
            "rows_kept": len(rows),
            "rows_dropped_by_stype": {
                stype: count
                for stype, count in sorted(stypes.items())
                if stype not in barcode_sets.STYPES
            },
            "plates": barcode_set.plates,
            "allowed_rounds": list(rounds),
            "table_sha256": barcode_set.table_sha256,
        }

        problem = barcode_sets.stock_pin_problem(barcode_set, expected)
        entry["pin"] = "match" if problem is None else f"differs: {problem}"
        if problem is not None and write_expected_version is None:
            message = f"{set_id}: {problem}"
            if accept_different_version:
                report["warnings"].append(f"accepted different version: {message}")
            else:
                report["problems"].append(message)

        dictionary_path = barcode_dir / f"bc_dict_{name}.json"
        if index_class is None:
            entry["neighbourhood"] = {"status": DECODER_ABSENT}
        elif not dictionary_path.exists():
            entry["neighbourhood"] = {"status": f"skipped ({dictionary_path.name} absent)"}
            report["warnings"].append(f"{set_id}: {dictionary_path.name} absent; index not compared")
        else:
            dictionary = json.loads(dictionary_path.read_text(encoding="ascii"))
            entry["neighbourhood"] = neighbourhood_check(
                barcode_set.sequences, dictionary, index_class
            )
            if entry["neighbourhood"]["status"] != "equal":
                report["neighbourhood_check"] = "failed"
                report["problems"].append(
                    f"{set_id}: native neighbourhood index differs from {dictionary_path.name} "
                    f"({entry['neighbourhood']['mismatches']} strings)"
                )
        report["sets"][set_id] = entry
        sets[set_id] = barcode_set

    target = Path(out_dir)
    report["written"] = []
    if report["problems"]:
        report["status"] = "failed"
    else:
        for set_id, barcode_set in sets.items():
            barcode_sets.write_barcode_set(barcode_set, target / f"{set_id}.tsv")
            report["written"].append(f"{set_id}.tsv")
        if write_expected_version is not None:
            pins = {
                "schema": 1,
                "parse_version": write_expected_version,
                "description": (
                    "Row count and table_sha256 of the Parse split-pipe stock barcode "
                    "sets after the T/R/L stype filter. Hashes only, no sequences."
                ),
                "sets": {
                    set_id: {"rows": len(s.rows), "table_sha256": s.table_sha256}
                    for set_id, s in sorted(sets.items())
                },
            }
            pin_path = (
                Path(expected_path)
                if expected_path is not None
                else barcode_sets.repository_root() / barcode_sets.STOCK_EXPECTED_RELATIVE
            )
            barcode_sets.write_text_atomic(pin_path, json.dumps(pins, indent=2) + "\n")
            report["expected_written"] = pin_path.name
    barcode_sets.write_text_atomic(target / REPORT_NAME, json.dumps(report, indent=2) + "\n")
    return report


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Import Parse stock barcode tables as csm-barcode-set files."
    )
    parser.add_argument(
        "--parse-dir",
        required=True,
        help="Parse split-pipe install (config key paths.splitpipe_dir) or its barcodes folder",
    )
    parser.add_argument(
        "--out-dir",
        default=str(barcode_sets.repository_root() / STOCK_DIR_RELATIVE),
        help=f"output folder (default: {STOCK_DIR_RELATIVE} of this repository)",
    )
    parser.add_argument(
        "--accept-different-version",
        action="store_true",
        help="import tables that differ from references/barcode_sets/stock_expected.json "
        "(then set barcode_layout.accept_unpinned_stock: true in the config)",
    )
    parser.add_argument(
        "--write-expected",
        metavar="PARSE_VERSION",
        help="maintainers only: rewrite references/barcode_sets/stock_expected.json "
        "from this install, labelled with the given Parse version",
    )
    args = parser.parse_args(argv)
    try:
        report = import_stock_sets(
            args.parse_dir,
            args.out_dir,
            accept_different_version=args.accept_different_version,
            write_expected_version=args.write_expected,
        )
    except (StockImportError, barcode_sets.BarcodeSetError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1

    for set_id, entry in report["sets"].items():
        print(
            f"{set_id}: {entry['rows_kept']} of {entry['rows_in_source']} rows, "
            f"rounds {','.join(map(str, entry['allowed_rounds']))}, pin {entry['pin'].split(':')[0]}, "
            f"neighbourhood {entry['neighbourhood']['status']}"
        )
    for warning in report["warnings"]:
        print(f"WARNING: {warning}", file=sys.stderr)
    print(f"neighbourhood check: {report['neighbourhood_check']}")
    print(f"report: {Path(args.out_dir) / REPORT_NAME}")
    if report["problems"]:
        for problem in report["problems"]:
            print(f"ERROR: {problem}", file=sys.stderr)
        print(
            "ERROR: nothing was imported. If this Parse install is a version other than "
            "1.6.4, rerun with --accept-different-version.",
            file=sys.stderr,
        )
        return 1
    print(f"wrote {len(report['written'])} set file(s) to {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
