#!/usr/bin/env python3
"""FASTQ input resolution and streaming shared by both arms.

Implements DESIGN.md section 4.6 (`.agents/dev/native_gex_v3/DESIGN.md`): one
resolver for Step 1a, Step 2, Step 3, detection and QC.

* `resolve_fastq_pairs` finds the ordered FASTQ pairs of one library and arm.
  Discovery and order are frozen to what the pipeline did before v3, because
  pair 0 decides the calibration sample:
  GEX  = recursive match of ``*<gex_prefix>*_R1_*fastq.gz`` ordered as GNU
         ``sort -V`` orders the full paths;
  gRNA = non-recursive ``*<grna_prefix>*_R1_*.fastq.gz`` in plain
         lexicographic order.
  On top of that the prefix must match as a token, so ``S1`` can never pick up
  ``S10``; explicit ``libraries[].gex_fastqs`` / ``grna_fastqs`` lists bypass
  discovery.
* `check_fastq_inputs` applies the config-load checks (unique names and
  prefixes, FASTQ sets disjoint across libraries and arms).
* `open_fastq_records`, `open_fastq_pair_records` and `FastqStream` read FASTQ
  through ``pigz -dc`` (else ``gzip -dc``, else Python's gzip) and check the
  decompressor's exit status once the end of the file is reached.
* `input_identity` describes the resolved inputs (path, size, mtime) with the
  same schema as `scripts/write_fastq_input_identity.py`.
"""

from __future__ import annotations

import functools
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import zlib
from typing import BinaryIO, Iterable, Iterator, Mapping, NamedTuple, Sequence

ARMS = ("gex", "grna")

ORDERING_GEX = "numeric_version_sort_then_pair_index"
ORDERING_GRNA = "lexicographic_sort_then_pair_index"
ORDERING_EXPLICIT = "explicit_list_order"

_PIPE_BUFFER_BYTES = 1 << 20
_GZIP_MAGIC = b"\x1f\x8b"


class FastqInputError(ValueError):
    """A FASTQ input cannot be resolved, paired or read."""


class FastqPair(NamedTuple):
    """One resolved FASTQ pair; `lane_index` is its position in the resolved list."""

    r1: str
    r2: str
    lane_index: int


class _ArmRule(NamedTuple):
    prefix_key: str
    explicit_key: str
    recursive: bool
    name_tail: str  # literal tail of the R1 file name required by the glob
    ordering: str


_ARM_RULES = {
    "gex": _ArmRule("gex_prefix", "gex_fastqs", True, "fastq.gz", ORDERING_GEX),
    "grna": _ArmRule("grna_prefix", "grna_fastqs", False, ".fastq.gz", ORDERING_GRNA),
}


# ---------------------------------------------------------------------------
# GNU "sort -V" order
# ---------------------------------------------------------------------------

def _is_digit(byte: int) -> bool:
    return 48 <= byte <= 57


def _is_alpha(byte: int) -> bool:
    return 65 <= byte <= 90 or 97 <= byte <= 122


def _version_order(text: bytes, position: int, length: int) -> int:
    """Rank of one byte: end < digits < letters < everything else; ``~`` first."""
    if position == length:
        return -1
    byte = text[position]
    if _is_digit(byte):
        return 0
    if _is_alpha(byte):
        return byte
    if byte == 126:  # "~"
        return -2
    return byte + 256


def _version_compare_span(a: bytes, a_length: int, b: bytes, b_length: int) -> int:
    """Compare alternating non-digit and digit runs of two byte strings."""
    i = j = 0
    while i < a_length or j < b_length:
        first_difference = 0
        while (i < a_length and not _is_digit(a[i])) or (
            j < b_length and not _is_digit(b[j])
        ):
            order_a = _version_order(a, i, a_length)
            order_b = _version_order(b, j, b_length)
            if order_a != order_b:
                return order_a - order_b
            i += 1
            j += 1
        while i < a_length and a[i] == 48:
            i += 1
        while j < b_length and b[j] == 48:
            j += 1
        while i < a_length and j < b_length and _is_digit(a[i]) and _is_digit(b[j]):
            if not first_difference:
                first_difference = a[i] - b[j]
            i += 1
            j += 1
        if i < a_length and _is_digit(a[i]):
            return 1
        if j < b_length and _is_digit(b[j]):
            return -1
        if first_difference:
            return first_difference
    return 0


def _version_prefix_length(text: bytes) -> int:
    """Length of `text` without a trailing ``(\\.[A-Za-z~][A-Za-z0-9~]*)*`` suffix."""
    length = len(text)
    prefix = 0
    i = 0
    while i < length:
        i += 1
        prefix = i
        while (
            i + 1 < length
            and text[i] == 46  # "."
            and (_is_alpha(text[i + 1]) or text[i + 1] == 126)
        ):
            i += 2
            while i < length and (
                _is_alpha(text[i]) or _is_digit(text[i]) or text[i] == 126
            ):
                i += 1
    return prefix


def version_compare(a: str, b: str) -> int:
    """Three-way comparison of two names in GNU version-sort order.

    Follows the documented rules of GNU ``sort -V`` / ``ls -v``: the strings
    are split into non-digit and digit runs; digit runs compare numerically,
    non-digit runs byte by byte with letters before other characters and ``~``
    before everything; a trailing run of ``.<letters>`` suffixes is ignored
    unless the remaining parts are equal. Names that are still equal are
    ordered by their bytes (the C-locale last resort of ``sort``).
    """
    left, right = os.fsencode(a), os.fsencode(b)
    if left == right:
        return 0
    result = _version_compare_distinct(left, right)
    if result:
        return result
    return -1 if left < right else 1


def _version_compare_distinct(a: bytes, b: bytes) -> int:
    if not a:
        return -1 if b else 0
    if not b:
        return 1
    if a[0] == 46:
        if b[0] != 46:
            return -1
        for special in (b".", b".."):
            if a == special:
                return -1
            if b == special:
                return 1
    elif b[0] == 46:
        return 1
    a_prefix = _version_prefix_length(a)
    b_prefix = _version_prefix_length(b)
    result = _version_compare_span(a, a_prefix, b, b_prefix)
    if result or (a_prefix == len(a) and b_prefix == len(b)):
        return result
    return _version_compare_span(a, len(a), b, len(b))


def version_sort(names: Iterable[str]) -> list[str]:
    """Return `names` in the order GNU ``sort -V`` gives them."""
    return sorted(names, key=functools.cmp_to_key(version_compare))


# ---------------------------------------------------------------------------
# Resolution
# ---------------------------------------------------------------------------

def _arm_rule(arm: str) -> _ArmRule:
    try:
        return _ARM_RULES[arm]
    except KeyError:
        raise FastqInputError(
            f"arm must be one of {', '.join(ARMS)}; got {arm!r}"
        ) from None


def _libraries(cfg: Mapping) -> list[Mapping]:
    libraries = cfg.get("libraries")
    if not isinstance(libraries, list) or not libraries:
        raise FastqInputError("config key 'libraries' must be a non-empty list")
    for index, entry in enumerate(libraries):
        if not isinstance(entry, Mapping) or not entry.get("sublibrary_name"):
            raise FastqInputError(
                f"libraries[{index}] needs a non-empty 'sublibrary_name'"
            )
    return libraries


def _library_entry(cfg: Mapping, library: str) -> Mapping:
    matches = [
        entry for entry in _libraries(cfg) if str(entry["sublibrary_name"]) == library
    ]
    if not matches:
        raise FastqInputError(
            f"library {library!r} is not listed under config key 'libraries'"
        )
    if len(matches) > 1:
        raise FastqInputError(
            f"libraries[].sublibrary_name {library!r} is listed {len(matches)} times; "
            "sublibrary names must be unique"
        )
    return matches[0]


def _base_directory(config_path: str | None) -> str:
    if config_path is None:
        return os.getcwd()
    return os.path.dirname(os.path.abspath(config_path))


def _absolute(value: str, base: str) -> str:
    expanded = os.path.expandvars(os.path.expanduser(str(value)))
    return os.path.abspath(os.path.join(base, expanded))


def prefix_is_token(name: str, prefix: str) -> bool:
    """True when `prefix` occurs in `name` bounded by non-alphanumeric characters.

    An alphanumeric edge of the prefix must touch a non-alphanumeric character
    or the end of the name, so ``S1`` matches ``x_S1_L001`` but not ``x_S10_``.
    An edge of the prefix that is itself non-alphanumeric is already a bound.
    """
    return re.search(_token_pattern(prefix), name) is not None


def _token_pattern(prefix: str) -> str:
    left = r"(?<![A-Za-z0-9])" if prefix[:1].isalnum() else ""
    right = r"(?![A-Za-z0-9])" if prefix[-1:].isalnum() else ""
    return f"{left}{re.escape(prefix)}{right}"


_PREFIX_NOTICES: set[tuple[str, str]] = set()


def discovery_prefix(prefix: str, key: str = "prefix") -> str:
    """The prefix used for FASTQ discovery: leading and trailing ``*`` removed.

    Configs written for the pipeline before v3 carry them (it searched
    ``*{prefix}*``); one notice line per value says so. The config value
    itself is never changed, so every identity keeps the value as written.
    """
    stripped = prefix.strip("*")
    if stripped != prefix and (key, prefix) not in _PREFIX_NOTICES:
        _PREFIX_NOTICES.add((key, prefix))
        print(f"NOTICE: libraries[].{key} = {prefix!r}: leading/trailing '*' ignored for FASTQ "
              f"discovery (searched as {stripped!r}); the value as written is kept in identities",
              file=sys.stderr)
    return stripped


def _checked_prefix(entry: Mapping, rule: _ArmRule, library: str) -> str:
    prefix = entry.get(rule.prefix_key)
    if not isinstance(prefix, str) or not prefix:
        raise FastqInputError(
            f"library {library!r}: set libraries[].{rule.prefix_key} to the FASTQ "
            f"name prefix, or list the files under libraries[].{rule.explicit_key}"
        )
    written = prefix
    prefix = discovery_prefix(prefix, rule.prefix_key)
    if not prefix:
        raise FastqInputError(
            f"library {library!r}: libraries[].{rule.prefix_key} = {written!r} holds only "
            "'*'; use a literal name prefix or list the files under "
            f"libraries[].{rule.explicit_key}"
        )
    if re.search(r"[*?\[\]\\/\s]", prefix):
        raise FastqInputError(
            f"library {library!r}: libraries[].{rule.prefix_key} = {written!r} contains "
            "a wildcard, slash or whitespace character (only a leading or trailing '*' is "
            "ignored); use a literal name prefix or "
            f"list the files under libraries[].{rule.explicit_key}"
        )
    return prefix


def _candidate_files(fastq_dir: str, recursive: bool) -> Iterator[tuple[str, str]]:
    """Yield (directory, file name) of regular, non-hidden files under `fastq_dir`.

    Sub-directories are searched only when `recursive`; symbolic links to
    directories are not followed. Hidden files (for example the ``._*`` side
    files some file servers create) are never FASTQ inputs.
    """
    if recursive:
        listing: Iterable[tuple[str, list[str]]] = (
            (directory, names)
            for directory, _subdirectories, names in os.walk(fastq_dir, followlinks=False)
        )
    else:
        listing = [(fastq_dir, os.listdir(fastq_dir))]
    for directory, names in listing:
        for name in names:
            if not name.startswith(".") and os.path.isfile(os.path.join(directory, name)):
                yield directory, name


def _discover_r1(fastq_dir: str, prefix: str, rule: _ArmRule, library: str) -> list[str]:
    tail = re.escape(rule.name_tail)
    literal = re.escape(prefix)
    loose = re.compile(rf"\A.*{literal}.*_R1_.*{tail}\Z", re.DOTALL)
    token = re.compile(rf"\A.*{_token_pattern(prefix)}.*_R1_.*{tail}\Z", re.DOTALL)
    loose_matches: list[str] = []
    token_matches: list[str] = []
    for directory, name in _candidate_files(fastq_dir, rule.recursive):
        if loose.match(name):
            path = os.path.join(directory, name)
            loose_matches.append(path)
            if token.match(name):
                token_matches.append(path)
    pattern = f"*{prefix}*_R1_*{rule.name_tail}"
    if not token_matches and not loose_matches:
        scope = "under" if rule.recursive else "directly in"
        # DESIGN 18.5 item 5: a named guide arm without FASTQs stays a stop (it is
        # the early detection of a wrong prefix); the message names the remedy for
        # a GEX-only sublibrary.
        gex_only = ("; for a GEX-only sublibrary (no guide library), drop "
                    "libraries[].grna_prefix") if rule.prefix_key == "grna_prefix" else ""
        raise FastqInputError(
            f"library {library!r}: no R1 FASTQ matching {pattern} {scope} {fastq_dir}; "
            f"check libraries[].{rule.prefix_key} and paths.fastq_dir{gex_only}"
        )
    if len(loose_matches) != len(token_matches):
        extra = sorted(set(loose_matches) - set(token_matches))
        raise FastqInputError(
            f"library {library!r}: libraries[].{rule.prefix_key} = {prefix!r} is "
            f"ambiguous. The pattern {pattern} also matches files in which the prefix "
            "is part of a longer name: "
            + ", ".join(os.path.relpath(path, fastq_dir) for path in extra)
            + f". Use a prefix that is unique as a whole token, or list the files "
            f"under libraries[].{rule.explicit_key}."
        )
    if rule.recursive:
        return version_sort(token_matches)
    return sorted(token_matches)


def _mate_of(r1: str, library: str, rule: _ArmRule) -> str:
    directory, name = os.path.split(r1)
    if name.count("_R1_") != 1:
        raise FastqInputError(
            f"library {library!r}: cannot derive the R2 name of {r1}: the file name "
            f"contains '_R1_' {name.count('_R1_')} times. List the pair under "
            f"libraries[].{rule.explicit_key}."
        )
    r2 = os.path.join(directory, name.replace("_R1_", "_R2_"))
    if not os.path.isfile(r2):
        raise FastqInputError(
            f"library {library!r}: R2 FASTQ {r2} does not exist (derived from {r1})"
        )
    return r2


def _explicit_pairs(
    entry: Mapping, rule: _ArmRule, library: str, base: str
) -> list[tuple[str, str]]:
    key = f"libraries[].{rule.explicit_key}"
    values = entry[rule.explicit_key]
    if not isinstance(values, list) or not values:
        raise FastqInputError(
            f"library {library!r}: {key} must be a non-empty list of {{r1, r2}} entries"
        )
    pairs: list[tuple[str, str]] = []
    seen: set[str] = set()
    for index, value in enumerate(values):
        if not isinstance(value, Mapping) or set(value) != {"r1", "r2"}:
            raise FastqInputError(
                f"library {library!r}: {key}[{index}] must be a mapping with exactly "
                "the keys r1 and r2"
            )
        pair = (_absolute(value["r1"], base), _absolute(value["r2"], base))
        for path in pair:
            if not os.path.isfile(path):
                raise FastqInputError(
                    f"library {library!r}: {key}[{index}] names {path}, which does "
                    "not exist"
                )
            real = os.path.realpath(path)
            if real in seen:
                raise FastqInputError(
                    f"library {library!r}: {key} lists {path} more than once"
                )
            seen.add(real)
        pairs.append(pair)
    return pairs


def fastq_ordering(cfg: Mapping, library: str, arm: str) -> str:
    """Name of the rule that orders the pairs of `library` and `arm`."""
    rule = _arm_rule(arm)
    entry = _library_entry(cfg, library)
    return ORDERING_EXPLICIT if entry.get(rule.explicit_key) is not None else rule.ordering


def resolve_fastq_pairs(
    cfg: Mapping, library: str, arm: str, *, config_path: str | None = None
) -> list[FastqPair]:
    """Resolve the ordered FASTQ pairs of one library and arm.

    `arm` is ``"gex"`` or ``"grna"``. Relative paths (``paths.fastq_dir`` and
    explicit list entries) are taken relative to the directory of `config_path`
    when it is given, otherwise relative to the working directory. Returned
    paths are absolute; pair 0 is the calibration pair.
    """
    rule = _arm_rule(arm)
    entry = _library_entry(cfg, library)
    base = _base_directory(config_path)
    if entry.get(rule.explicit_key) is not None:
        named = _explicit_pairs(entry, rule, library, base)
    else:
        prefix = _checked_prefix(entry, rule, library)
        paths = cfg.get("paths") or {}
        if not isinstance(paths, Mapping):
            raise FastqInputError(
                f"config key 'paths' must be a mapping, got {type(paths).__name__}"
            )
        fastq_dir_value = paths.get("fastq_dir")
        if not fastq_dir_value:
            raise FastqInputError("config key 'paths.fastq_dir' is required")
        fastq_dir = _absolute(fastq_dir_value, base)
        if not os.path.isdir(fastq_dir):
            raise FastqInputError(
                f"paths.fastq_dir = {fastq_dir} is not an existing directory"
            )
        named = [
            (r1, _mate_of(r1, library, rule))
            for r1 in _discover_r1(fastq_dir, prefix, rule, library)
        ]
    return [FastqPair(r1, r2, index) for index, (r1, r2) in enumerate(named)]


def check_fastq_inputs(
    cfg: Mapping, *, config_path: str | None = None
) -> dict[tuple[str, str], list[FastqPair]]:
    """Resolve every library and arm and apply the config-load checks.

    Errors when `sublibrary_name`, `gex_prefix` or `grna_prefix` repeats, or
    when one FASTQ file is claimed twice (by two libraries, by both arms, or as
    R1 and R2). An arm for which a library defines neither a prefix nor an
    explicit list is skipped. Returns ``{(library, arm): pairs}``.
    """
    libraries = _libraries(cfg)
    for key in ("sublibrary_name", "gex_prefix", "grna_prefix"):
        values = [str(entry[key]) for entry in libraries if entry.get(key)]
        repeated = sorted({value for value in values if values.count(value) > 1})
        if repeated:
            raise FastqInputError(
                f"libraries[].{key} must be unique; repeated: {', '.join(repeated)}"
            )
    resolved: dict[tuple[str, str], list[FastqPair]] = {}
    owners: dict[str, str] = {}
    for entry in libraries:
        library = str(entry["sublibrary_name"])
        for arm in ARMS:
            rule = _ARM_RULES[arm]
            if entry.get(rule.prefix_key) is None and entry.get(rule.explicit_key) is None:
                continue
            pairs = resolve_fastq_pairs(cfg, library, arm, config_path=config_path)
            for pair in pairs:
                for mate, path in (("R1", pair.r1), ("R2", pair.r2)):
                    owner = f"library {library!r} arm {arm} pair {pair.lane_index} {mate}"
                    previous = owners.setdefault(os.path.realpath(path), owner)
                    if previous != owner:
                        raise FastqInputError(
                            f"FASTQ {path} is used twice: by {previous} and by {owner}. "
                            "FASTQ sets must be disjoint across libraries and arms; "
                            "check the prefixes and explicit lists under 'libraries'."
                        )
            resolved[(library, arm)] = pairs
    return resolved


# ---------------------------------------------------------------------------
# Input identity
# ---------------------------------------------------------------------------

def file_identity(path: str) -> dict:
    """Identity of one input file: resolved path, size and modification time."""
    resolved = os.path.realpath(os.path.expanduser(path))
    if not os.path.isfile(resolved):
        raise FastqInputError(f"FASTQ does not exist: {resolved}")
    status = os.stat(resolved)
    return {
        "path": resolved,
        "size_bytes": int(status.st_size),
        "mtime_ns": int(status.st_mtime_ns),
    }


def input_identity(library: str, pairs: Sequence[FastqPair], *, ordering: str) -> dict:
    """Ordered identity of the resolved inputs of one library and arm.

    The payload has the schema of `scripts/write_fastq_input_identity.py`
    (``schema_version`` 1); `ordering` is the value of `fastq_ordering`.
    ``ordered_identity_sha256`` changes when a file is replaced, resized,
    touched or reordered.
    """
    if not pairs:
        raise FastqInputError(f"library {library!r}: no FASTQ pairs to identify")
    rows = []
    digest = hashlib.sha256()
    for pair_index, pair in enumerate(pairs):
        row = {
            "pair_index": pair_index,
            "r1": file_identity(pair.r1),
            "r2": file_identity(pair.r2),
        }
        rows.append(row)
        digest.update(json.dumps(row, sort_keys=True, separators=(",", ":")).encode())
        digest.update(b"\n")
    return {
        "schema_version": 1,
        "library": library,
        "pair_count": len(rows),
        "ordering": ordering,
        "ordered_identity_sha256": digest.hexdigest(),
        "pairs": rows,
    }


# ---------------------------------------------------------------------------
# Streaming
# ---------------------------------------------------------------------------

def decompressor_command(path: str) -> list[str] | None:
    """Command that writes the decompressed file to stdout, or None without one."""
    for program in ("pigz", "gzip"):
        executable = shutil.which(program)
        if executable:
            return [executable, "-dc", os.path.abspath(path)]
    return None


class FastqStream:
    """Decompressed binary stream of one FASTQ file.

    Use as a context manager and read from `.raw`. A gzip file is read through
    ``pigz -dc`` when available, else ``gzip -dc``, else Python's gzip module;
    a file without the gzip magic bytes is read as plain text. Leaving the
    block after reading to the end of the stream checks the decompressor's
    exit status; leaving it earlier, or with an exception, stops the
    decompressor without a check.
    """

    def __init__(self, path: str):
        self.path = str(path)
        self._process: subprocess.Popen | None = None
        self._stderr: BinaryIO | None = None
        self._command: list[str] | None = None
        try:
            with open(self.path, "rb") as handle:
                compressed = handle.read(2) == _GZIP_MAGIC
        except OSError as error:
            raise FastqInputError(f"cannot open FASTQ {self.path}: {error}") from error
        if not compressed:
            self.raw: BinaryIO = open(self.path, "rb", buffering=_PIPE_BUFFER_BYTES)
            return
        self._command = decompressor_command(self.path)
        if self._command is None:
            self.raw = gzip.open(self.path, "rb")
            return
        self._stderr = tempfile.TemporaryFile()
        self._process = subprocess.Popen(
            self._command,
            stdout=subprocess.PIPE,
            stderr=self._stderr,
            stdin=subprocess.DEVNULL,
            bufsize=_PIPE_BUFFER_BYTES,
        )
        self.raw = self._process.stdout

    def __enter__(self) -> "FastqStream":
        return self

    def __exit__(self, exception_type, exception, traceback) -> None:
        self.close(check=exception_type is None and self._at_end())

    def _at_end(self) -> bool:
        try:
            return not self.raw.peek(1)
        except (OSError, EOFError, zlib.error, ValueError):
            return False

    def close(self, *, check: bool) -> None:
        """Close the stream; with `check`, a failed decompressor is an error."""
        process, self._process = self._process, None
        if process is None:
            self.raw.close()
            return
        if not check:
            process.kill()
        self.raw.close()
        status = process.wait()
        message = ""
        if self._stderr is not None:
            self._stderr.seek(0)
            message = self._stderr.read(2000).decode("utf-8", "replace").strip()
            self._stderr.close()
            self._stderr = None
        if check and status != 0:
            raise FastqInputError(
                f"decompressing {self.path} failed: {' '.join(self._command or [])} "
                f"exited with status {status}"
                + (f": {message}" if message else "")
                + ". The file is truncated or corrupt."
            )


def _records(stream: BinaryIO, path: str) -> Iterator[tuple[bytes, bytes, bytes]]:
    """Yield (header, sequence, quality) of four-line FASTQ records, as bytes."""
    readline = stream.readline
    index = 0
    while True:
        header = readline()
        if not header:
            return
        sequence = readline()
        separator = readline()
        quality = readline()
        if not quality:
            raise FastqInputError(
                f"{path}: record {index} (0-based) is incomplete; the file ends in "
                "the middle of a four-line FASTQ record"
            )
        sequence = sequence.rstrip(b"\r\n")
        quality = quality.rstrip(b"\r\n")
        if header[:1] != b"@" or separator[:1] != b"+" or len(sequence) != len(quality):
            raise FastqInputError(
                f"{path}: record {index} (0-based) is not a four-line FASTQ record "
                "(expected '@' header, sequence, '+' line and a quality line as long "
                "as the sequence)"
            )
        yield header.rstrip(b"\r\n"), sequence, quality
        index += 1


def open_fastq_records(path: str, *, binary: bool = False) -> Iterator[tuple]:
    """Iterate over the records of one FASTQ file as (header, sequence, quality).

    Fields are `str` (decoded as Latin-1, so every byte survives) or, with
    `binary`, `bytes`; the header keeps its leading ``@``. A record with an
    empty sequence line is yielded like any other. Reading to the end checks
    the decompressor's exit status; abandoning the iterator stops it quietly.
    """
    with FastqStream(path) as stream:
        try:
            if binary:
                yield from _records(stream.raw, stream.path)
            else:
                for header, sequence, quality in _records(stream.raw, stream.path):
                    yield (
                        header.decode("latin-1"),
                        sequence.decode("latin-1"),
                        quality.decode("latin-1"),
                    )
        except (EOFError, zlib.error, gzip.BadGzipFile) as error:
            raise FastqInputError(
                f"decompressing {stream.path} failed: {error}. The file is truncated "
                "or corrupt."
            ) from error


def read_name(header):
    """Read name of a FASTQ header: first field without ``@`` and ``/1``/``/2``."""
    fields = header[1:].split(None, 1)
    name = fields[0] if fields else header[:0]
    slash_mates = (b"/1", b"/2") if isinstance(name, bytes) else ("/1", "/2")
    return name[:-2] if name[-2:] in slash_mates else name


def headers_match(header1, header2) -> bool:
    """True when two FASTQ headers carry the same read name."""
    return read_name(header1) == read_name(header2)


def open_fastq_pair_records(
    r1_path: str, r2_path: str, *, binary: bool = False
) -> Iterator[tuple]:
    """Iterate over a FASTQ pair as (header1, seq1, qual1, header2, seq2, qual2).

    Errors when R1 and R2 do not reach the end of file on the same record, when
    a decompressor fails, or when the read names of the first or of the last
    record differ. Callers that cut chunks check `headers_match` on the first
    and last record of every chunk themselves.
    """
    records1 = open_fastq_records(r1_path, binary=binary)
    records2 = open_fastq_records(r2_path, binary=binary)
    count = 0
    last_headers = None
    try:
        for record1 in records1:
            record2 = next(records2, None)
            if record2 is None:
                raise FastqInputError(
                    f"R1 and R2 differ in length: {r2_path} ends after {count} records "
                    f"but {r1_path} has more. The pair is truncated or mismatched."
                )
            if count == 0:
                _require_matching_headers(record1[0], record2[0], 0, r1_path, r2_path)
            last_headers = (record1[0], record2[0])
            count += 1
            yield record1 + record2
        if next(records2, None) is not None:
            raise FastqInputError(
                f"R1 and R2 differ in length: {r1_path} ends after {count} records "
                f"but {r2_path} has more. The pair is truncated or mismatched."
            )
        if count > 1:
            _require_matching_headers(*last_headers, count - 1, r1_path, r2_path)
    finally:
        records1.close()
        records2.close()


def _require_matching_headers(header1, header2, index: int, r1_path: str, r2_path: str) -> None:
    if not headers_match(header1, header2):
        raise FastqInputError(
            f"read names differ at record {index} (0-based): {header1!r} in {r1_path} "
            f"versus {header2!r} in {r2_path}. The files are not a matching R1/R2 pair."
        )
