#!/usr/bin/env python3
"""Barcode set files (``csm-barcode-set`` v1) and the barcode-set library.

Implements DESIGN.md section 4.1 of the native GEX arm (v3.0):

* the reader and writer of one barcode set file, with every per-set load-time
  check (header and hash consistency, duplicate sequence, duplicate
  ``(plate, well, stype)``, field grammar);
* ``table_sha256``, the content hash pinned for the tracked custom sets;
* discovery of the set library over ``paths.barcode_set_dirs`` (default
  ``references/barcode_sets/custom`` and ``references/barcode_sets/stock``),
  including the "same set id, different content" check;
* the tracked ``allowed_rounds`` table for stock set names and the check of
  imported stock sets against ``references/barcode_sets/stock_expected.json``.

A barcode set is a reusable physical design of one or more 96-well plates. It
is not tied to a run: which sets a round uses, and in which order, is the run
layout (``scripts/barcode_layout.py``). Round-level checks (allowed rounds,
combined duplicates, minimum Hamming distance) live there.

This module has no dependency on the rest of the pipeline.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, NamedTuple, Sequence

FORMAT_LINE = "# csm-barcode-set v1"
COLUMNS = ("plate", "well", "stype", "sequence", "uid", "bci")
HEADER_KEYS = (
    "set_id",
    "description",
    "source",
    "plates",
    "allowed_rounds",
    "table_sha256",
)
STYPES = ("T", "R", "L")
ROUND1_STYPES = frozenset({"T", "R"})
LIGATION_STYPES = frozenset({"L"})
ROUNDS = (1, 2, 3)

WELL_ROWS = "ABCDEFGH"
WELL_COLUMNS = 12
WELLS_PER_PLATE = len(WELL_ROWS) * WELL_COLUMNS

SET_ID_MAX_LENGTH = 64
_SET_ID_PATTERN = re.compile(r"[A-Za-z][A-Za-z0-9_-]*")
_WELL_PATTERN = re.compile(r"([A-H])(1[0-2]|[1-9])")
_WELL_LIKE_PATTERN = re.compile(r"(?:p\d+\.?)?[a-h](?:1[0-2]|[1-9])", re.IGNORECASE)
_PLATE_LIKE_PATTERN = re.compile(r"p\d+", re.IGNORECASE)
_PLATE_PATTERN = re.compile(r"[1-9][0-9]*")
_SEQUENCE_PATTERN = re.compile(r"[ACGT]+")
_SHA256_PATTERN = re.compile(r"[0-9a-f]{64}")

STOCK_PREFIX = "parse-"
STOCK_EXPECTED_RELATIVE = "references/barcode_sets/stock_expected.json"
DEFAULT_SET_DIRS_RELATIVE = (
    "references/barcode_sets/custom",
    "references/barcode_sets/stock",
)
IMPORTER_COMMAND = (
    "python scripts/import_stock_barcode_sets.py --parse-dir <paths.splitpipe_dir>"
)

# Rounds in which each Parse stock set may be used (DESIGN.md section 4.1).
# Names are those of the vendor's bc_data_<name>.csv files; no sequences here.
STOCK_ALLOWED_ROUNDS: dict[str, tuple[int, ...]] = {
    "v2": (1,),
    "n24_v4": (1,),
    "n99_v5": (1,),
    "n198_v5": (1,),
    "n38_R1_v3_8": (1,),
    "n141_R1_v3_8": (1,),
    "n302_R1_v3_8": (1,),
    "v1": (2, 3),
    "R3_v3": (3,),
    "r2_megaPlus": (2,),
    "r3_megaPlus": (3,),
}


class BarcodeSetError(ValueError):
    """A barcode set file or the set library is invalid."""


class BarcodeSetRow(NamedTuple):
    """One barcode of a set, in the canonical field order of the file."""

    plate: int
    well: str
    stype: str
    sequence: str
    uid: str
    bci: int


def repository_root() -> Path:
    """Repository root, derived from this file's location (``scripts/..``)."""
    return Path(__file__).resolve().parent.parent


def well_position(well: str) -> int:
    """Row-major position of a plate-local well name: ``A1`` = 1, ``H12`` = 96."""
    match = _WELL_PATTERN.fullmatch(well)
    if match is None:
        raise BarcodeSetError(
            f"{well!r} is not a well name; expected A1..H12 without zero padding"
        )
    return WELL_ROWS.index(match.group(1)) * WELL_COLUMNS + int(match.group(2))


def well_name(position: int) -> str:
    """Inverse of :func:`well_position` for positions 1..96."""
    if not 1 <= position <= WELLS_PER_PLATE:
        raise BarcodeSetError(f"well position {position} is outside 1..{WELLS_PER_PLATE}")
    row, column = divmod(position - 1, WELL_COLUMNS)
    return f"{WELL_ROWS[row]}{column + 1}"


def parses_as_well_or_plate(text: str) -> bool:
    """True when ``text`` reads as a well (``A1``, ``p2.A1``) or a plate (``p2``)."""
    return bool(
        _WELL_LIKE_PATTERN.fullmatch(text) or _PLATE_LIKE_PATTERN.fullmatch(text)
    )


def check_set_id(set_id: str) -> None:
    """Raise unless ``set_id`` satisfies the rules of DESIGN.md section 4.1."""
    if not isinstance(set_id, str) or not _SET_ID_PATTERN.fullmatch(set_id):
        raise BarcodeSetError(
            f"set_id {set_id!r} is not valid: it must start with a letter and "
            "contain only letters, digits, '_' and '-'"
        )
    if len(set_id) > SET_ID_MAX_LENGTH:
        raise BarcodeSetError(
            f"set_id {set_id!r} is longer than {SET_ID_MAX_LENGTH} characters"
        )
    if parses_as_well_or_plate(set_id):
        raise BarcodeSetError(
            f"set_id {set_id!r} reads as a well or a plate prefix; choose another name"
        )


def table_sha256(rows: Iterable[BarcodeSetRow]) -> str:
    """Content hash of a set: SHA-256 over ``plate, well, stype, sequence, bci``.

    The hashed bytes are the ASCII encoding of the rows in file order, fields
    joined by a tab, rows joined by a line feed, with no trailing newline. The
    ``uid`` column and the header do not enter the hash.
    """
    text = "\n".join(
        f"{row.plate}\t{row.well}\t{row.stype}\t{row.sequence}\t{row.bci}"
        for row in rows
    )
    return hashlib.sha256(text.encode("ascii")).hexdigest()


@dataclass(frozen=True)
class BarcodeSet:
    """A validated barcode set. Build one with :func:`make_barcode_set`."""

    set_id: str
    description: str
    source: str
    plates: int
    allowed_rounds: tuple[int, ...]
    table_sha256: str
    rows: tuple[BarcodeSetRow, ...]
    path: str | None = None

    @property
    def sequence_length(self) -> int:
        return len(self.rows[0].sequence)

    @property
    def sequences(self) -> tuple[str, ...]:
        return tuple(row.sequence for row in self.rows)

    @property
    def stypes(self) -> frozenset[str]:
        return frozenset(row.stype for row in self.rows)

    @property
    def wells(self) -> frozenset[tuple[int, str]]:
        """The ``(set plate, well)`` pairs that carry at least one barcode."""
        return frozenset((row.plate, row.well) for row in self.rows)

    @property
    def max_bci(self) -> int:
        return max(row.bci for row in self.rows)


def _check_single_line(label: str, value: str, where: str) -> None:
    if not isinstance(value, str) or not value.isascii() or re.search(r"[\r\n\t]", value):
        raise BarcodeSetError(
            f"{where}: header value {label} must be one line of ASCII text without tabs"
        )


def make_barcode_set(
    set_id: str,
    rows: Iterable[Sequence],
    *,
    allowed_rounds: Sequence[int],
    description: str = "",
    source: str = "",
    plates: int | None = None,
    path: str | None = None,
    validate_set_id: bool = True,
) -> BarcodeSet:
    """Validate rows and return a :class:`BarcodeSet` with its content hash.

    ``rows`` are ``(plate, well, stype, sequence, uid, bci)`` in file order.
    ``plates`` defaults to the largest plate number used. ``validate_set_id``
    is switched off only for the pseudo-sets ``legacy:<name>`` that describe a
    Parse-made process directory (``barcode_layout.layout_from_run_definition``).
    """
    where = path or f"barcode set {set_id!r}"
    if validate_set_id:
        try:
            check_set_id(set_id)
        except BarcodeSetError as error:
            raise BarcodeSetError(f"{where}: {error}") from None
    _check_single_line("description", description, where)
    _check_single_line("source", source, where)

    parsed = tuple(_check_row(index, row, where) for index, row in enumerate(rows, start=1))
    if not parsed:
        raise BarcodeSetError(f"{where}: the set has no barcode rows")

    lengths = sorted({len(row.sequence) for row in parsed})
    if len(lengths) != 1:
        raise BarcodeSetError(
            f"{where}: sequences have several lengths {lengths}; a set has one length"
        )
    _reject_duplicates(parsed, where)

    used_plates = sorted({row.plate for row in parsed})
    n_plates = used_plates[-1] if plates is None else plates
    if isinstance(n_plates, bool) or not isinstance(n_plates, int) or n_plates < 1:
        raise BarcodeSetError(f"{where}: plates must be a positive integer, got {plates!r}")
    if used_plates != list(range(1, n_plates + 1)):
        raise BarcodeSetError(
            f"{where}: header says plates={n_plates} but the rows use plates "
            f"{used_plates}; plates are numbered 1..plates and each carries a barcode"
        )

    rounds = tuple(allowed_rounds)
    if (
        not rounds
        or any(isinstance(r, bool) or r not in ROUNDS for r in rounds)
        or list(rounds) != sorted(set(rounds))
    ):
        raise BarcodeSetError(
            f"{where}: allowed_rounds must be an ascending list drawn from 1, 2, 3; "
            f"got {list(allowed_rounds)!r}"
        )
    stypes = {row.stype for row in parsed}
    expected = ROUND1_STYPES if 1 in rounds else LIGATION_STYPES
    if (1 in rounds and len(rounds) > 1) or not stypes <= expected:
        raise BarcodeSetError(
            f"{where}: allowed_rounds={','.join(map(str, rounds))} does not fit stype "
            f"{sorted(stypes)}; Round 1 sets hold only T/R rows and Round 2/3 sets only L rows"
        )

    return BarcodeSet(
        set_id=set_id,
        description=description,
        source=source,
        plates=n_plates,
        allowed_rounds=rounds,
        table_sha256=table_sha256(parsed),
        rows=parsed,
        path=path,
    )


def _check_row(index: int, row: Sequence, where: str) -> BarcodeSetRow:
    if len(row) != len(COLUMNS):
        raise BarcodeSetError(
            f"{where}: row {index} has {len(row)} fields, expected {len(COLUMNS)} "
            f"({', '.join(COLUMNS)})"
        )
    plate, well, stype, sequence, uid, bci = row
    plate_number = _positive_integer(plate, "plate", index, where)
    bci_number = _positive_integer(bci, "bci", index, where)
    if not isinstance(well, str) or not _WELL_PATTERN.fullmatch(well):
        hint = ""
        if isinstance(well, str) and re.fullmatch(r"[A-Ha-h]0+[0-9]+", well):
            hint = f" (write {well[0].upper()}{int(well[1:])}, without zero padding)"
        raise BarcodeSetError(
            f"{where}: row {index} well {well!r} is not one of A1..H12{hint}"
        )
    if stype not in STYPES:
        raise BarcodeSetError(
            f"{where}: row {index} stype {stype!r} is not one of {', '.join(STYPES)}"
        )
    if not isinstance(sequence, str) or not _SEQUENCE_PATTERN.fullmatch(sequence):
        raise BarcodeSetError(
            f"{where}: row {index} sequence {sequence!r} must be upper-case A, C, G, T only"
        )
    if (
        not isinstance(uid, str)
        or not uid
        or not uid.isascii()
        or re.search(r"\s", uid)
    ):
        raise BarcodeSetError(
            f"{where}: row {index} uid {uid!r} must be non-empty ASCII without whitespace"
        )
    return BarcodeSetRow(plate_number, well, stype, sequence, uid, bci_number)


def _positive_integer(value, label: str, index: int, where: str) -> int:
    if isinstance(value, int) and not isinstance(value, bool):
        number = value
    elif isinstance(value, str) and _PLATE_PATTERN.fullmatch(value):
        number = int(value)
    else:
        raise BarcodeSetError(
            f"{where}: row {index} {label} {value!r} must be a positive decimal "
            "integer without leading zeros"
        )
    if number < 1:
        raise BarcodeSetError(f"{where}: row {index} {label} must be at least 1")
    return number


def _reject_duplicates(rows: Sequence[BarcodeSetRow], where: str) -> None:
    def describe(row: BarcodeSetRow) -> str:
        return f"p{row.plate}.{row.well} {row.stype}"

    checks = (
        ("sequence", lambda row: row.sequence),
        ("(plate, well, stype)", lambda row: (row.plate, row.well, row.stype)),
        ("bci", lambda row: row.bci),
        ("uid", lambda row: row.uid),
    )
    for label, key in checks:
        seen: dict = {}
        for row in rows:
            value = key(row)
            if value in seen:
                raise BarcodeSetError(
                    f"{where}: duplicate {label} {value!r} "
                    f"(rows {describe(seen[value])} and {describe(row)})"
                )
            seen[value] = row


def format_barcode_set(barcode_set: BarcodeSet) -> str:
    """The file text of a set: ASCII, LF line ends, one trailing LF."""
    header = {
        "set_id": barcode_set.set_id,
        "description": barcode_set.description,
        "source": barcode_set.source,
        "plates": str(barcode_set.plates),
        "allowed_rounds": ",".join(str(r) for r in barcode_set.allowed_rounds),
        "table_sha256": barcode_set.table_sha256,
    }
    lines = [FORMAT_LINE]
    lines.extend(f"# {key}={header[key]}" for key in HEADER_KEYS)
    lines.append("\t".join(COLUMNS))
    lines.extend("\t".join(str(field) for field in row) for row in barcode_set.rows)
    return "\n".join(lines) + "\n"


def write_text_atomic(path: str | os.PathLike, text: str) -> str:
    """Write ASCII text with LF line ends through a temporary file and a rename."""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    handle, temporary = tempfile.mkstemp(dir=str(target.parent), prefix=f".{target.name}.")
    try:
        with os.fdopen(handle, "w", encoding="ascii", newline="\n") as stream:
            stream.write(text)
        os.replace(temporary, target)
    except BaseException:
        if os.path.exists(temporary):
            os.unlink(temporary)
        raise
    return str(target)


def write_barcode_set(barcode_set: BarcodeSet, path: str | os.PathLike) -> str:
    """Write ``barcode_set`` to ``path`` (which must be ``<set_id>.tsv``)."""
    if Path(path).name != f"{barcode_set.set_id}.tsv":
        raise BarcodeSetError(
            f"{path}: a barcode set file is named <set_id>.tsv "
            f"({barcode_set.set_id}.tsv for this set)"
        )
    return write_text_atomic(path, format_barcode_set(barcode_set))


def read_barcode_set(path: str | os.PathLike) -> BarcodeSet:
    """Read and fully validate one ``csm-barcode-set`` v1 file."""
    where = str(path)
    try:
        text = Path(path).read_bytes().decode("ascii")
    except UnicodeDecodeError:
        raise BarcodeSetError(f"{where}: barcode set files are ASCII text") from None
    lines = [line.rstrip("\r") for line in text.split("\n")]
    while lines and lines[-1] == "":
        lines.pop()
    if not lines or lines[0] != FORMAT_LINE:
        raise BarcodeSetError(
            f"{where}: first line must be {FORMAT_LINE!r}; this is not a barcode set file"
        )

    header: dict[str, str] = {}
    position = 1
    while position < len(lines) and lines[position].startswith("#"):
        match = re.fullmatch(r"# ([a-z0-9_]+)=(.*)", lines[position])
        if match is None:
            raise BarcodeSetError(
                f"{where}: line {position + 1} is not a '# key=value' header line"
            )
        key, value = match.groups()
        if key not in HEADER_KEYS:
            raise BarcodeSetError(
                f"{where}: unknown header key {key!r} (allowed: {', '.join(HEADER_KEYS)})"
            )
        if key in header:
            raise BarcodeSetError(f"{where}: header key {key!r} appears twice")
        header[key] = value
        position += 1
    missing = [key for key in HEADER_KEYS if key not in header]
    if missing:
        raise BarcodeSetError(f"{where}: header is missing {', '.join(missing)}")
    if position >= len(lines) or lines[position].split("\t") != list(COLUMNS):
        raise BarcodeSetError(
            f"{where}: the line after the header must be the tab-separated column "
            f"names {', '.join(COLUMNS)}"
        )

    if not _PLATE_PATTERN.fullmatch(header["plates"]):
        raise BarcodeSetError(
            f"{where}: header plates={header['plates']!r} must be a positive integer"
        )
    if not re.fullmatch(r"[1-3](,[1-3])*", header["allowed_rounds"]):
        raise BarcodeSetError(
            f"{where}: header allowed_rounds={header['allowed_rounds']!r} must be a "
            "comma-separated list drawn from 1, 2, 3"
        )
    if not _SHA256_PATTERN.fullmatch(header["table_sha256"]):
        raise BarcodeSetError(
            f"{where}: header table_sha256 must be 64 lower-case hexadecimal digits"
        )
    if Path(path).name != f"{header['set_id']}.tsv":
        raise BarcodeSetError(
            f"{where}: file name does not match set_id={header['set_id']!r}; "
            f"a barcode set file is named <set_id>.tsv"
        )

    rows = []
    for number, line in enumerate(lines[position + 1 :], start=position + 2):
        if line == "":
            raise BarcodeSetError(f"{where}: line {number} is empty")
        rows.append(line.split("\t"))
    barcode_set = make_barcode_set(
        header["set_id"],
        rows,
        allowed_rounds=[int(value) for value in header["allowed_rounds"].split(",")],
        description=header["description"],
        source=header["source"],
        plates=int(header["plates"]),
        path=where,
    )
    if barcode_set.table_sha256 != header["table_sha256"]:
        raise BarcodeSetError(
            f"{where}: header table_sha256={header['table_sha256']} does not match "
            f"the rows ({barcode_set.table_sha256}); the file was edited or is "
            "truncated. Regenerate it from its source instead of editing the hash"
        )
    return barcode_set


# --------------------------------------------------------------------------
# Stock sets
# --------------------------------------------------------------------------


def stock_allowed_rounds(name: str, stypes: Iterable[str]) -> tuple[tuple[int, ...], str | None]:
    """Allowed rounds of the stock set ``name`` and a warning for unknown names."""
    if name in STOCK_ALLOWED_ROUNDS:
        return STOCK_ALLOWED_ROUNDS[name], None
    kinds = set(stypes)
    if kinds <= ROUND1_STYPES:
        rounds: tuple[int, ...] = (1,)
    elif kinds <= LIGATION_STYPES:
        rounds = (2, 3)
    else:
        raise BarcodeSetError(
            f"stock set {name!r} mixes Round 1 (T/R) and ligation (L) rows; "
            "it cannot be assigned to a round"
        )
    warning = (
        f"stock set {name!r} is not in the tracked allowed_rounds table; "
        f"using {','.join(map(str, rounds))} from its stype"
    )
    return rounds, warning


def load_stock_expected(path: str | os.PathLike | None = None) -> dict[str, dict]:
    """Read ``stock_expected.json``: ``{set_id: {"rows": n, "table_sha256": h}}``.

    A missing file yields an empty mapping, so every stock set then counts as
    unpinned.
    """
    target = Path(path) if path is not None else repository_root() / STOCK_EXPECTED_RELATIVE
    if not target.exists():
        return {}
    payload = json.loads(target.read_text(encoding="ascii"))
    if (
        not isinstance(payload, Mapping)
        or payload.get("schema") != 1
        or not isinstance(payload.get("sets"), Mapping)
    ):
        raise BarcodeSetError(
            f"{target}: expected a JSON object with schema 1 and a 'sets' mapping"
        )
    return {str(set_id): dict(entry) for set_id, entry in payload["sets"].items()}


def stock_pin_problem(barcode_set: BarcodeSet, expected: Mapping[str, Mapping]) -> str | None:
    """Why a stock set differs from its pin, or ``None`` when it matches.

    Applies to set ids that start with ``parse-``. The header ``allowed_rounds``
    of a known stock name must also equal the tracked table, because the content
    hash does not cover the header.
    """
    if not barcode_set.set_id.startswith(STOCK_PREFIX):
        return None
    name = barcode_set.set_id[len(STOCK_PREFIX) :]
    tracked = STOCK_ALLOWED_ROUNDS.get(name)
    if tracked is not None and barcode_set.allowed_rounds != tracked:
        return (
            f"allowed_rounds={','.join(map(str, barcode_set.allowed_rounds))} differs "
            f"from the tracked value {','.join(map(str, tracked))}"
        )
    pin = expected.get(barcode_set.set_id)
    if pin is None:
        return "it is not listed in references/barcode_sets/stock_expected.json"
    if pin.get("table_sha256") != barcode_set.table_sha256 or pin.get("rows") != len(
        barcode_set.rows
    ):
        return (
            f"it has {len(barcode_set.rows)} rows and table_sha256 "
            f"{barcode_set.table_sha256}, but the pinned Parse 1.6.4 table has "
            f"{pin.get('rows')} rows and {pin.get('table_sha256')}"
        )
    return None


# --------------------------------------------------------------------------
# Set library
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class SetLibrary:
    """Every barcode set found in the configured directories, by set id."""

    sets: dict[str, BarcodeSet]
    directories: tuple[str, ...]

    def get(self, set_id: str) -> BarcodeSet:
        """Return a set or raise an error that says how to obtain it."""
        if set_id in self.sets:
            return self.sets[set_id]
        searched = ", ".join(self.directories) or "(no directory)"
        if isinstance(set_id, str) and set_id.startswith(STOCK_PREFIX):
            raise BarcodeSetError(
                f"stock barcode set {set_id!r} is not in {searched}. Stock sets are "
                f"imported once from a Parse install: {IMPORTER_COMMAND}"
            )
        available = ", ".join(sorted(self.sets)) or "none"
        raise BarcodeSetError(
            f"barcode set {set_id!r} is not in {searched} (available: {available}). "
            "Add <set_id>.tsv to one of the directories of paths.barcode_set_dirs"
        )

    def same_sequences_different_wells(self) -> list[tuple[str, str]]:
        """Pairs of plates that sequence alone cannot tell apart.

        Each element names two units, ``<set_id>`` for a one-plate set or
        ``<set_id>:p<n>`` for one plate of a larger set, that hold the same
        sequences in different wells (for example planner list A rank 2 and
        plate 2 of a megaPlus set). Reads decode equally well with either; only
        the well labels differ.
        """
        units: dict[frozenset[str], list[tuple[str, dict[tuple[str, str], str]]]] = {}
        for set_id in sorted(self.sets):
            barcode_set = self.sets[set_id]
            for plate in range(1, barcode_set.plates + 1):
                rows = [row for row in barcode_set.rows if row.plate == plate]
                label = set_id if barcode_set.plates == 1 else f"{set_id}:p{plate}"
                well_map = {(row.well, row.stype): row.sequence for row in rows}
                units.setdefault(frozenset(row.sequence for row in rows), []).append(
                    (label, well_map)
                )
        pairs = []
        for members in units.values():
            for first in range(len(members)):
                for second in range(first + 1, len(members)):
                    if members[first][1] != members[second][1]:
                        pairs.append((members[first][0], members[second][0]))
        return sorted(pairs)


def load_set_library(
    directories: Sequence[str | os.PathLike],
    *,
    accept_unpinned_stock: bool = False,
    stock_expected_path: str | os.PathLike | None = None,
) -> SetLibrary:
    """Read every ``*.tsv`` barcode set in ``directories`` (in the given order).

    A directory that does not exist is skipped: the stock folder is absent
    until the importer has run. A set id present in two directories is accepted
    when both files have the same ``table_sha256`` (the first directory wins)
    and is an error otherwise. Stock sets (``parse-*``) must match
    ``stock_expected.json`` unless ``accept_unpinned_stock`` is set
    (config ``barcode_layout.accept_unpinned_stock: true``).
    """
    sets: dict[str, BarcodeSet] = {}
    for directory in directories:
        folder = Path(directory)
        if not folder.is_dir():
            continue
        for path in sorted(folder.glob("*.tsv")):
            if path.name.startswith("."):  # e.g. AppleDouble files on network mounts
                continue
            barcode_set = read_barcode_set(path)
            previous = sets.get(barcode_set.set_id)
            if previous is None:
                sets[barcode_set.set_id] = barcode_set
            elif previous.table_sha256 != barcode_set.table_sha256:
                raise BarcodeSetError(
                    f"barcode set {barcode_set.set_id!r} exists twice with different "
                    f"content: {previous.path} ({previous.table_sha256}) and {path} "
                    f"({barcode_set.table_sha256}). Remove or rename one of them"
                )

    if not accept_unpinned_stock:
        expected = load_stock_expected(stock_expected_path)
        for set_id in sorted(sets):
            problem = stock_pin_problem(sets[set_id], expected)
            if problem is not None:
                raise BarcodeSetError(
                    f"stock barcode set {set_id!r} ({sets[set_id].path}) is not the "
                    f"pinned Parse 1.6.4 table: {problem}. Re-import with "
                    f"{IMPORTER_COMMAND}, or set barcode_layout.accept_unpinned_stock: "
                    "true to use tables from another Parse version"
                )
    return SetLibrary(sets=sets, directories=tuple(str(d) for d in directories))
