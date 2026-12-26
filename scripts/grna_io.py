"""Deterministic gzip output and the gRNA-arm step record.

Implements the file rules of
`.agents/dev/native_gex_v3/cell_calling/BARCODE_TO_CELL_DESIGN.md` section 4.2
for the gRNA arm (Steps 3 and 4, and Step 1c's match files):

* Gzip text outputs are written through a file object with no file name,
  modification time 0 and a fixed compression level, to a temporary name in
  the destination directory that is renamed on success. Identical content
  written with the same level and zlib therefore gives identical bytes, and a
  failed write leaves no partial file. `content_sha256` hashes the
  decompressed stream, which does not depend on the level or the zlib build.
* A step writes a completion record: the old record is removed first
  (`remove_step_record`), the outputs are written, and the record is written
  last and atomically (`write_step_record`), listing every output with its
  file and content hash. `verify_step_record` re-hashes the outputs.

The record lives in the gRNA arm only. It is independent of the GEX settings
identity of `.agents/dev/native_gex_v3/DESIGN.md` section 7.7: nothing here
reads or writes that identity.

Record layout (JSON, sorted keys, two-space indent):

    {
      "schema": "csm-grna-step-record",
      "version": 1,
      "record_sha256": "<sha256 of the canonical JSON of body>",
      "created_at": "<UTC time, informational, outside the hash>",
      "code_sha256": "<code identity (`code_sha256`), informational, outside the hash>",
      "peak_rss_bytes": {"process": <bytes>, "children": <bytes>} (informational, outside the hash),
      "body": {
        "complete": true,
        "step": "...", "library": "..." | null,
        "settings": {...}, "inputs": {...}, "extra": {...},
        "outputs": {"<name>": {"path", "bytes", "file_sha256", "content_sha256"}}
      }
    }

Output paths are stored relative to the record's directory when they lie
under it, so a moved output directory still verifies; any other output is
stored as an absolute path, so verification does not depend on the working
directory.

Standard library only; pandas is imported inside `write_dataframe_gz`.
"""
from __future__ import annotations

import contextlib
import datetime
import gzip
import hashlib
import io
import json
import os
import secrets
import sys
import zlib
from pathlib import Path
from typing import Any, Dict, Iterator, List, Mapping, Optional, Sequence

DEFAULT_COMPRESSLEVEL = 6
GZIP_MAGIC = b"\x1f\x8b"
HASH_BLOCK = 1024 * 1024

RECORD_SCHEMA = "csm-grna-step-record"
RECORD_VERSION = 1
# Per-library record of a Step 3 or Step 1c match file, in the match file's
# directory: <LIB>_grna_matches.record.json.
MATCH_RECORD_SUFFIX = "_grna_matches.record.json"


# ---------------------------------------------------------------------------
# Atomic, deterministic writing
# ---------------------------------------------------------------------------

def _check_compresslevel(compresslevel) -> int:
    if isinstance(compresslevel, bool) or not isinstance(compresslevel, int) \
            or not 0 <= compresslevel <= 9:
        raise ValueError(f"compresslevel must be an integer from 0 to 9, got {compresslevel!r}")
    return compresslevel


def _temporary_path(path: Path) -> Path:
    return path.with_name(f".{path.name}.{os.getpid()}.{secrets.token_hex(6)}.tmp")


def _open_new(path: Path):
    """Open a new file for binary writing; permissions follow the umask."""
    descriptor = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o666)
    return os.fdopen(descriptor, "wb")


@contextlib.contextmanager
def _atomic_binary(path) -> Iterator[io.BufferedWriter]:
    """Yield a binary handle on a temporary file; rename it to `path` on success."""
    path = Path(path)
    if path.is_dir():
        raise IsADirectoryError(f"output path is a directory: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = _temporary_path(path)
    raw = _open_new(temporary)
    try:
        yield raw
        raw.flush()
        os.fsync(raw.fileno())
        raw.close()
        os.replace(temporary, path)
    except BaseException:
        # The temporary file is removed even when closing the handle fails;
        # the original exception is the one raised.
        try:
            with contextlib.suppress(Exception):
                raw.close()
        finally:
            with contextlib.suppress(FileNotFoundError):
                os.unlink(temporary)
        raise


class _NoSyncFlushGzipFile(gzip.GzipFile):
    """GzipFile whose plain `flush()` emits no zlib sync-flush block.

    `GzipFile.flush()` writes a `Z_SYNC_FLUSH` block by default, so the bytes
    of a file would depend on when (and how often) a caller flushed. Here a
    plain flush only moves buffered data into the compressor, whose output
    does not depend on how its input was chunked; an explicit other
    `zlib_mode` (for example `Z_FULL_FLUSH`) is still honoured.
    """

    def flush(self, zlib_mode=zlib.Z_SYNC_FLUSH):
        if zlib_mode != zlib.Z_SYNC_FLUSH:
            return super().flush(zlib_mode)
        self._check_not_closed()
        buffer = getattr(self, "_buffer", None)   # Python >= 3.12 write buffer
        if self.mode == gzip.WRITE and buffer is not None:
            buffer.flush()


@contextlib.contextmanager
def deterministic_gzip_text(path, *, compresslevel: int = DEFAULT_COMPRESSLEVEL,
                            encoding: str = "utf-8") -> Iterator[io.TextIOWrapper]:
    """Context manager yielding a text handle that writes `path` as gzip.

    The gzip header carries no file name and modification time 0, and the
    level is fixed, so the bytes depend only on the text written (and the
    zlib build); `flush()` on the handle does not change them. Newlines are written as `\\n` on every platform. The data go
    to a temporary file in the destination directory, renamed to `path` when
    the block exits normally; on an exception the temporary file is removed
    and an existing `path` is left untouched.
    """
    level = _check_compresslevel(compresslevel)
    with _atomic_binary(path) as raw:
        compressed = _NoSyncFlushGzipFile(filename="", mode="wb", fileobj=raw,
                                          compresslevel=level, mtime=0)
        text = io.TextIOWrapper(compressed, encoding=encoding, newline="\n")
        try:
            yield text
        except BaseException:
            # Keep the caller's exception; `_atomic_binary` removes the file.
            with contextlib.suppress(Exception):
                text.close()
            raise
        # Closing the wrapper closes the GzipFile, which writes the trailer
        # but leaves `raw` (a caller-owned file object) open.
        text.close()


@contextlib.contextmanager
def atomic_text(path, *, encoding: str = "utf-8") -> Iterator[io.TextIOWrapper]:
    """Uncompressed counterpart of `deterministic_gzip_text`."""
    with _atomic_binary(path) as raw:
        text = io.TextIOWrapper(raw, encoding=encoding, newline="\n", write_through=True)
        try:
            yield text
        except BaseException:
            with contextlib.suppress(Exception):
                text.detach()
            raise
        text.flush()
        text.detach()


def write_dataframe_gz(path, frame, *, sep: str, columns: Sequence[str],
                       compresslevel: int = DEFAULT_COMPRESSLEVEL,
                       na_rep: str = "", float_format: Optional[str] = None) -> None:
    """Write `frame[columns]` as delimited text through `deterministic_gzip_text`.

    `sep` and `columns` are required so that the file format is stated at the
    call site. The index is never written; the header is the column names.
    """
    import pandas as pd

    if not isinstance(frame, pd.DataFrame):
        raise TypeError(f"frame must be a pandas DataFrame, got {type(frame).__name__}")
    if not isinstance(sep, str) or not sep:
        raise ValueError(f"sep must be a non-empty string, got {sep!r}")
    if isinstance(columns, str):
        raise TypeError("columns must be a sequence of column names, not a string")
    columns = list(columns)
    if len(set(columns)) != len(columns):
        raise ValueError(f"columns contain duplicates: {columns}")
    missing = [column for column in columns if column not in frame.columns]
    if missing:
        raise KeyError(f"columns missing from the frame for {Path(path).name}: {missing}")
    with deterministic_gzip_text(path, compresslevel=compresslevel) as handle:
        frame.to_csv(handle, sep=sep, columns=columns, index=False,
                     lineterminator="\n", na_rep=na_rep, float_format=float_format)


# ---------------------------------------------------------------------------
# Hashes
# ---------------------------------------------------------------------------

def _hash_stream(handle) -> str:
    digest = hashlib.sha256()
    for block in iter(lambda: handle.read(HASH_BLOCK), b""):
        digest.update(block)
    return digest.hexdigest()


def is_gzip(path) -> bool:
    with open(path, "rb") as handle:
        return handle.read(2) == GZIP_MAGIC


def file_sha256(path) -> str:
    """SHA-256 of the bytes on disk."""
    with open(path, "rb") as handle:
        return _hash_stream(handle)


def content_sha256(path) -> str:
    """SHA-256 of the content: the decompressed stream of a gzip file
    (all members), or the bytes themselves for a file that is not gzip."""
    if is_gzip(path):
        with gzip.open(path, "rb") as handle:
            return _hash_stream(handle)
    return file_sha256(path)


# ---------------------------------------------------------------------------
# Step record
# ---------------------------------------------------------------------------

def _canonical(value: Any) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True, allow_nan=False)


def _normalised(name: str, value: Any) -> Any:
    """JSON round trip, so tuples become lists and the stored body hashes alike."""
    try:
        return json.loads(_canonical(value))
    except (TypeError, ValueError) as error:
        raise TypeError(f"step record field {name!r} is not JSON serialisable: {error}") from None


def body_sha256(body: Mapping[str, Any]) -> str:
    return hashlib.sha256(_canonical(body).encode("ascii")).hexdigest()


def _stored_path(path: Path, base: Path) -> str:
    """Relative to `base` when `path` lies under it, else absolute."""
    try:
        return path.resolve().relative_to(base.resolve()).as_posix()
    except ValueError:
        return os.path.abspath(path)


def _resolved_path(stored: str, base: Path) -> Path:
    path = Path(stored)
    return path if path.is_absolute() else base / path


def output_stamp(path, base) -> Dict[str, Any]:
    """`{path, bytes, file_sha256, content_sha256}` of one existing file."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"step output does not exist: {path}")
    return {
        "path": _stored_path(path, Path(base)),
        "bytes": path.stat().st_size,
        "file_sha256": file_sha256(path),
        "content_sha256": content_sha256(path),
    }


def _named_paths(outputs) -> Dict[str, Any]:
    if isinstance(outputs, Mapping):
        return dict(outputs)
    if isinstance(outputs, (str, os.PathLike)):
        raise TypeError("outputs must be a mapping of name to path or a sequence of paths")
    named: Dict[str, Any] = {}
    for path in outputs:
        name = Path(path).name
        if name in named:
            raise ValueError(f"two step outputs share the file name {name!r}; pass a mapping")
        named[name] = path
    return named


def write_step_record(path, *, step: str, library: Optional[str],
                      settings: Mapping[str, Any], inputs: Mapping[str, Any],
                      outputs, extra: Optional[Mapping[str, Any]] = None) -> Dict[str, Any]:
    """Write the completion record of one gRNA-arm step; call it last.

    `settings` holds the settings the outputs depend on (for example the
    `grna_matching` block, `compat`, the reference fingerprint); `inputs`
    describes what the step read (for example the record hash of the Step 2
    input); `extra` holds anything else to be covered by the hash. All three
    must be JSON serialisable and must not hold timestamps. `outputs` is a
    mapping of name to path, or a sequence of paths named by file name; every
    output must exist and is stamped with its size, file hash and content
    hash. The record is written atomically and returned.
    """
    if not isinstance(step, str) or not step:
        raise ValueError(f"step must be a non-empty string, got {step!r}")
    if library is not None and (not isinstance(library, str) or not library):
        raise ValueError(f"library must be a non-empty string or None, got {library!r}")
    for name, value in (("settings", settings), ("inputs", inputs)):
        if not isinstance(value, Mapping):
            raise TypeError(f"step record field {name!r} must be a mapping")
    if extra is not None and not isinstance(extra, Mapping):
        raise TypeError("step record field 'extra' must be a mapping or None")

    path = Path(path)
    base = path.parent
    stamps = {str(name): output_stamp(output, base)
              for name, output in sorted(_named_paths(outputs).items(), key=lambda kv: str(kv[0]))}
    body = {
        "complete": True,
        "step": step,
        "library": library,
        "settings": _normalised("settings", settings),
        "inputs": _normalised("inputs", inputs),
        "extra": _normalised("extra", dict(extra or {})),
        "outputs": stamps,
    }
    record = {
        "schema": RECORD_SCHEMA,
        "version": RECORD_VERSION,
        "record_sha256": body_sha256(body),
        "created_at": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        # Informational, outside the body and its hash (DESIGN.md 18.2 item 7,
        # 18.4 item 11).
        "code_sha256": code_sha256(),
        "peak_rss_bytes": peak_rss_bytes(),
        "body": body,
    }
    with atomic_text(path) as handle:
        handle.write(json.dumps(record, sort_keys=True, indent=2, allow_nan=False) + "\n")
    return record


# ---------------------------------------------------------------------------
# Code identity (DESIGN.md section 18.2 item 7)
# ---------------------------------------------------------------------------

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
CODE_DIRECTORY = "scripts"


def loaded_code_files(modules: Optional[Mapping[str, Any]] = None) -> List[tuple]:
    """``[(relative path, file SHA-256)]`` of the in-repository modules loaded.

    A module counts when its ``__file__`` lies under ``scripts/`` of this
    repository (the entry script, loaded as ``__main__``, included). Sorted by
    the repository-relative POSIX path; each file once.
    """
    root = Path(REPOSITORY_ROOT).resolve()
    code_root = root / CODE_DIRECTORY
    found: Dict[str, Path] = {}
    for module in list((sys.modules if modules is None else modules).values()):
        filename = getattr(module, "__file__", None)
        if not filename:
            continue
        try:
            path = Path(filename).resolve()
        except OSError:
            continue
        if path.suffix != ".py" or not path.is_file():
            continue
        try:
            path.relative_to(code_root)
        except ValueError:
            continue
        found.setdefault(path.relative_to(root).as_posix(), path)
    return [(relative, file_sha256(found[relative])) for relative in sorted(found)]


def code_sha256(modules: Optional[Mapping[str, Any]] = None) -> str:
    """One SHA-256 over the sorted (relative path, file SHA-256) pairs of the
    in-repository modules loaded by the calling step (`loaded_code_files`).

    Recorded only, in ``run_definition.json`` and every step record: it is
    never compared, is not part of any settings identity and never blocks a
    run, so a changed source file does not invalidate a completed step.

    It is computed when the record is written: it covers the modules loaded
    by then (not those a step imports later) and their files as they are on
    disk at that moment (a file edited while a long job runs is hashed as
    edited). Two records written at different moments of one job may
    therefore carry different values.
    """
    digest = hashlib.sha256()
    for relative, file_hash in loaded_code_files(modules):
        digest.update(f"{relative}\t{file_hash}\n".encode("utf-8"))
    return digest.hexdigest()


def _maxrss_bytes(maxrss: int, platform: Optional[str] = None) -> int:
    """``ru_maxrss`` in bytes: Linux reports kilobytes, macOS bytes."""
    platform = sys.platform if platform is None else platform
    return int(maxrss) if platform == "darwin" else int(maxrss) * 1024


def peak_rss_bytes() -> Optional[Dict[str, int]]:
    """Peak resident set size so far, ``{"process": bytes, "children": bytes}``
    (DESIGN.md section 18.4 item 11).

    ``process`` is ``resource.getrusage(RUSAGE_SELF).ru_maxrss`` and
    ``children`` the same for the waited-for child processes (STAR, sort and
    the other tools a step runs; the largest single child, not a sum).
    Recorded only, beside ``code_sha256`` and outside any hashed body: it is
    never compared and never part of a settings identity. Like
    ``code_sha256`` it is taken when the record is written, so it covers the
    step up to that moment. None where ``resource`` is unavailable.
    """
    try:
        import resource
    except ImportError:  # not POSIX
        return None
    return {
        "process": _maxrss_bytes(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
        "children": _maxrss_bytes(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss),
    }


def match_record_path(match_path, library: str) -> Path:
    """The step record of a Step 3 or Step 1c match file (B2C section 4.2).

    `match_path` is the match file (``<dir>/<LIB>_grna_matches.tsv.gz``, or
    any file in that directory); the record is
    ``<dir>/<library>_grna_matches.record.json`` beside it. Step 3 writes it
    for its match file, Step 1c rewrites it for the match files it installs in
    its namespace, and Step 4 reads it.
    """
    if not isinstance(library, str) or not library:
        raise ValueError(f"match_record_path needs a library name, got {library!r}")
    return Path(match_path).parent / f"{library}{MATCH_RECORD_SUFFIX}"


def remove_step_record(path) -> bool:
    """Remove a step record before its step rewrites its outputs.

    Returns True when a record was removed, False when there was none.
    """
    try:
        os.unlink(path)
    except FileNotFoundError:
        return False
    return True


def read_step_record(path) -> Optional[Dict[str, Any]]:
    """Return the record at `path`, or None when there is none.

    Raises `ValueError` when the file is not a step record of this schema or
    its body does not match `record_sha256`.
    """
    path = Path(path)
    if not path.is_file():
        return None
    try:
        record = json.loads(path.read_text(encoding="utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as error:
        raise ValueError(f"step record {path} is not valid JSON: {error}") from None
    if not isinstance(record, dict) or record.get("schema") != RECORD_SCHEMA:
        raise ValueError(f"{path} is not a {RECORD_SCHEMA} file")
    if record.get("version") != RECORD_VERSION:
        raise ValueError(f"step record {path} has version {record.get('version')!r}, "
                         f"expected {RECORD_VERSION}")
    body = record.get("body")
    if not isinstance(body, dict) or body_sha256(body) != record.get("record_sha256"):
        raise ValueError(f"step record {path} does not match its record_sha256 (edited or truncated)")
    return record


def verify_step_record(path) -> List[str]:
    """Re-hash the outputs listed in a step record; return the problems found.

    An empty list means the record exists, is intact, is complete, and every
    output still has its recorded size and hashes.
    """
    path = Path(path)
    try:
        record = read_step_record(path)
    except ValueError as error:
        return [str(error)]
    if record is None:
        return [f"step record missing: {path}"]
    body = record["body"]
    problems: List[str] = []
    if body.get("complete") is not True:
        problems.append(f"step record {path} is not marked complete")
    for name, stamp in sorted(body.get("outputs", {}).items()):
        output = _resolved_path(stamp["path"], path.parent)
        if not output.is_file():
            problems.append(f"output {name!r} missing: {output}")
            continue
        try:
            if (output.stat().st_size == stamp["bytes"]
                    and file_sha256(output) == stamp["file_sha256"]):
                continue
            content = content_sha256(output)
        except (OSError, EOFError, zlib.error) as error:
            # gzip.BadGzipFile is an OSError; a truncated member is an EOFError.
            problems.append(f"output {name!r} is unreadable (truncated or corrupt gzip?): "
                            f"{output}: {type(error).__name__}: {error}")
            continue
        if content == stamp["content_sha256"]:
            problems.append(f"output {name!r} was recompressed (content unchanged): {output}")
        else:
            problems.append(f"output {name!r} changed content: {output}")
    return problems
