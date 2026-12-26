#!/usr/bin/env python3
"""Native GEX preprocess: barcode decoding, decontamination hook, TSO trim.

Implements DESIGN.md section 6 (`.agents/dev/native_gex_v3/DESIGN.md`) with the
amendments of sections 14 and 18 and of the barcode-to-cell design (B2C)
section 3.5. It replaces ``split-pipe --mode pre`` plus the in-memory patch.

Per library, in this order:

1. Config-load checks (`fastq_inputs.check_fastq_inputs`), the layout
   (`barcode_layout.load_layout`), the ``gex`` decoder profile and the resolved
   FASTQ pairs (pair 0 is the calibration pair).
2. Restart check: when ``process/preprocess.complete.json`` matches the current
   settings, layout and input identities and every recorded file still has its
   hash, the outputs are reused (the preprocess rows of
   ``pre_align_stats.csv`` are re-applied) and nothing is recomputed.
3. Otherwise the completion file is removed first, stale outputs are deleted,
   the calibration sample is read once (`barcode_decoder.read_calibration_sample`),
   the A checks of the layout detector run, and the contract files
   ``barcode_data.csv``, ``barcode_calibration.tsv.gz`` and
   ``run_definition.json`` are written.
4. Every FASTQ pair is cut into chunks of `CHUNK_PAIRS` consecutive record
   pairs (a chunk never spans two pairs; the size does not depend on the worker
   count). Workers gate, decode and count each pair through
   `barcode_decoder.BarcodeReadDecoder.decode_read_bytes`, call the
   decontamination hook (`scripts/gex_grna_preprocess_hook.py`) exactly as the
   former split-pipe patch did, trim the TSO of survivors and write their part
   of ``barcode_head.fastq.gz`` as one gzip member. The parent appends the parts
   strictly in chunk order, so the outputs are byte-identical for any worker
   count.
5. ``pre_align_stats.csv`` (through `gex_stats.update_pre_align_stats`),
   ``barcode_decode_stats.json``, the hook manifest, the B assertions of the
   detector, and last ``preprocess.complete.json``.

Read name of a survivor (DESIGN.md section 6 item 4)::

    @{w1}_{w2}_{w3}__{ptype}__{i1}_{i2}_{i3}__{bc1}_{bc2}_{bc3}__{UMI}__{token}[__SI_{index}]__OH_{R1 header}

``{token}`` is six digits and two letters, constant for a run and derived from
the settings and input identities (never from the clock), so a comparison with
a Parse-made ``barcode_head`` masks it with ``__[0-9]{6}[A-Za-z]{2}__``.

Reads of a Round-1 well in no sample are kept; those of a declared excluded
well (B2C section 3.5) are kept and counted as ``reads_excluded_wells``, the
others as ``reads_round1_unassigned_well``.

Usage::

    python scripts/gex_preprocess.py --config config.yaml --library C1 --threads 16
"""

from __future__ import annotations

import argparse
import collections
import concurrent.futures
import gc
import hashlib
import json
import multiprocessing
import os
import re
import sys
import zlib
from pathlib import Path
from typing import Any, Mapping, NamedTuple, Sequence


# Sibling imports (DESIGN.md section 14, item 10): literal statements, so a
# static import trace (the guard test of section 11.12) sees every dependency.
# The bare name is tried only when the sibling itself (or the ``scripts``
# package) is what is missing; a sibling whose own import fails keeps its error.
try:
    import scripts.barcode_decoder as barcode_decoder
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_decoder"):
        raise
    import barcode_decoder
try:
    import scripts.barcode_layout as barcode_layout
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_layout"):
        raise
    import barcode_layout
try:
    import scripts.fastq_inputs as fastq_inputs
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.fastq_inputs"):
        raise
    import fastq_inputs
try:
    import scripts.gex_stats as gex_stats
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_stats"):
        raise
    import gex_stats
try:
    import scripts.pipeline_config as pipeline_config
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.pipeline_config"):
        raise
    import pipeline_config
try:
    import scripts.grna_io as grna_io
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.grna_io"):
        raise
    import grna_io

ARM = "gex"
PIPELINE_VERSION = "3.0"
CHUNK_PAIRS = 1_000_000  # record pairs per chunk; recorded in the run definition
COMPLETE_SCHEMA = 1
DECODE_STATS_SCHEMA = 1

# TSO trim of survivors (DESIGN.md section 6 item 3): leftmost exact match lying
# entirely within cDNA[0:32], i.e. starting at 0..15. Constants of this repository.
TSO_SEQUENCE = b"AACGCAGAGTGAATGGG"
TSO_MAX_START = 15
TSO_SEARCH_END = TSO_MAX_START + len(TSO_SEQUENCE)  # 32

GZIP_LEVEL = 4
_FLUSH_RECORDS = 20_000  # survivors buffered before they are compressed
_CUT_BLOCK_BYTES = 8 << 20
_COPY_BLOCK_BYTES = 4 << 20

PROCESS_DIR_NAME = "process"
BARCODE_HEAD_NAME = "barcode_head.fastq.gz"
CALIBRATION_NAME = "barcode_calibration.tsv.gz"
DECODE_STATS_NAME = "barcode_decode_stats.json"
COMPLETE_NAME = "preprocess.complete.json"
DETECTION_JSON_NAME = "layout_detection.json"
DETECTION_TEXT_NAME = "layout_detection.txt"
_PART_PATTERN = re.compile(r"\.barcode_head\.f\d+\.c\d+\.part\.gz\Z")
_STALE_NAMES = (
    COMPLETE_NAME,
    BARCODE_HEAD_NAME,
    "barcode_head.fastq",
    f".{BARCODE_HEAD_NAME}.tmp",
    gex_stats.PRE_ALIGN_STATS_NAME,
    DECODE_STATS_NAME,
    CALIBRATION_NAME,
    DETECTION_JSON_NAME,
    DETECTION_TEXT_NAME,
)

# Statistics of the decontamination hook, in the hook's own order
# (`gex_grna_preprocess_hook._STAT_KEYS`; a unit test keeps the two equal).
# Every key is always written to pre_align_stats.csv, as 0 when the hook is off.
HOOK_STATISTIC_KEYS = (
    "csm_gex_filter_reads_examined",
    "csm_gex_filter_valid_barcode_reads_examined",
    "csm_gex_filter_invalid_barcode_reads_examined",
    "csm_gex_tso_candidate_reads",
    "csm_gex_tso_exact_reads",
    "csm_gex_tso_fuzzy_reads",
    "csm_gex_filter_positive_reads",
    "csm_gex_filter_negative_reads",
    "csm_gex_filter_positive_valid_barcode_reads",
    "csm_gex_filter_positive_invalid_barcode_reads",
    "csm_gex_filter_positive_ambiguous_reads",
    "csm_gex_filter_positive_unique_sequence_reads",
    "csm_gex_filter_positive_exact_reads",
    "csm_gex_filter_positive_hamming_1_reads",
    "csm_gex_step1c_rejected_raw_pairs",
    "csm_gex_step1c_barcode_evidence_rows",
    "csm_gex_survivor_full_tso_trimmed_reads",
    "csm_gex_survivor_parse_17mer_trimmed_reads",
    "csm_gex_survivor_untrimmed_reads",
)

# Keys of pre_align_stats.csv owned by preprocess, in the order written.
DECODE_STATISTIC_KEYS = (
    "number_of_reads",
    "reads_valid_barcode",
    "reads_too_short",
    "reads_ambig_bc",
    "bc_edit_dist_0",
    "bc_edit_dist_1",
    "bc_edit_dist_2",
    "bc_edit_dist_NA",
    "reads_bc_exact",
    "reads_bc_corrected",
    "reads_bc_no_match",
    "reads_bc_ambiguous",
    "reads_bc_below_threshold",
    "reads_barcode_read_truncated",
    "reads_round1_unassigned_well",
    "reads_excluded_wells",
    "reads_tso_trim",
    "bc1_perfrac",
    "bc2_perfrac",
    "bc3_perfrac",
    "bc1_Q30",
    "bc2_Q30",
    "bc3_Q30",
)
PREPROCESS_STATISTIC_KEYS = DECODE_STATISTIC_KEYS + HOOK_STATISTIC_KEYS

DECONTAMINATION_ENVIRONMENT = (
    "CSM_GEX_DECONTAM_CONFIG",
    "CSM_GEX_DECONTAM_LIBRARY",
    "CSM_GEX_DECONTAM_OUTPUT_DIR",
)

_ACCEPTED = frozenset(("exact", "corrected"))
_TOKEN_LETTERS = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
_WORD_TAIL = re.compile(rb"\w+\Z")
_STATE_CODES = {
    barcode_layout.WELL_STATE_SAMPLE: 0,
    barcode_layout.WELL_STATE_EXCLUDED: 1,
    barcode_layout.WELL_STATE_UNDECLARED: 2,
}


class PreprocessError(RuntimeError):
    """Preprocess cannot run or produced inconsistent results."""


class PreprocessResult(NamedTuple):
    """What `run_preprocess` did for one library."""

    process_dir: str
    reused: bool
    statistics: dict
    barcode_head: str
    complete_path: str


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def _sha256_file(path: str | os.PathLike) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(_COPY_BLOCK_BYTES), b""):
            digest.update(block)
    return digest.hexdigest()


def _write_json_atomic(path: str | os.PathLike, payload: Any) -> str:
    path = Path(path)
    temporary = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    try:
        with open(temporary, "w", encoding="ascii", newline="\n") as handle:
            json.dump(payload, handle, indent=2, sort_keys=True, ensure_ascii=True)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    finally:
        if temporary.exists():
            temporary.unlink()
    return str(path)


def run_token(settings_identity: str, input_identity_sha256: str) -> str:
    """The per-run read-name token: six digits and two letters, no clock.

    Derived from the settings and input identities, so a rerun on the same
    inputs and settings writes the same names and the token matches the
    ``[0-9]{6}[A-Za-z]{2}`` shape of Parse's per-run stamp.
    """
    digest = hashlib.sha256(
        f"{settings_identity}\n{input_identity_sha256}".encode("utf-8")
    ).digest()
    number = int.from_bytes(digest[:8], "big")
    letters = _TOKEN_LETTERS[(number >> 24) % 52] + _TOKEN_LETTERS[(number >> 32) % 52]
    return f"{number % 1_000_000:06d}{letters}"


def sequencing_index(header: bytes, cache: dict | None = None) -> bytes | None:
    """The ``__SI_`` field: the word characters after the last ``:`` of the R1 header.

    Equivalent to Parse's default regex ``.+:(\\w+)$`` on the header line: a
    dual-index header ending ``...:AAAA+CCCC`` has no index (``+`` is not a
    word character), and a header without ``:`` after its first character has
    none either.
    """
    position = header.rfind(b":")
    if position < 1:
        return None
    tail = header[position + 1:]
    if cache is not None:
        found = cache.get(tail, cache)
        if found is not cache:
            return found
    result = tail if tail and _WORD_TAIL.match(tail) else None
    if cache is not None and len(cache) < 4096:
        cache[tail] = result
    return result


def tso_trim_end(cdna: bytes) -> int:
    """End of the leftmost exact TSO lying within cDNA[0:32], or 0 without one."""
    index = cdna.find(TSO_SEQUENCE, 0, TSO_SEARCH_END)
    return index + len(TSO_SEQUENCE) if index >= 0 else 0


class _GzipMember:
    """One gzip member written incrementally: fixed level, mtime 0, no file name.

    The header is written by hand (OS byte 255), so the bytes depend only on
    the content and the deflate implementation, never on the platform the
    zlib library was built for.
    """

    _HEADER = b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\xff"

    def __init__(self, handle):
        self.handle = handle
        self.compressor = zlib.compressobj(GZIP_LEVEL, zlib.DEFLATED, -zlib.MAX_WBITS)
        self.crc = 0
        self.size = 0
        handle.write(self._HEADER)

    def write(self, data: bytes) -> None:
        if data:
            self.crc = zlib.crc32(data, self.crc)
            self.size += len(data)
            self.handle.write(self.compressor.compress(data))

    def close(self) -> None:
        self.handle.write(self.compressor.flush())
        self.handle.write(self.crc.to_bytes(4, "little"))
        self.handle.write((self.size & 0xFFFFFFFF).to_bytes(4, "little"))


class _LineCutter:
    """Cut a raw byte stream into runs of whole lines without parsing records."""

    def __init__(self, raw):
        self.raw = raw
        self.buffer = b""

    def take(self, n_lines: int) -> bytes:
        """Return the next `n_lines` lines (fewer only at the end of the stream)."""
        pieces = []
        needed = n_lines
        while needed > 0:
            if not self.buffer:
                self.buffer = self.raw.read(_CUT_BLOCK_BYTES)
                if not self.buffer:
                    break
            count = self.buffer.count(b"\n")
            if count < needed:
                pieces.append(self.buffer)
                needed -= count
                self.buffer = b""
                continue
            position = -1
            for _ in range(needed):
                position = self.buffer.index(b"\n", position + 1)
            pieces.append(self.buffer[: position + 1])
            self.buffer = self.buffer[position + 1:]
            needed = 0
        return b"".join(pieces)


def _split_lines(data: bytes) -> list[bytes]:
    lines = data.split(b"\n")
    if lines and lines[-1] == b"":
        lines.pop()
    if b"\r" in data:
        lines = [line.rstrip(b"\r") for line in lines]
    return lines


# ---------------------------------------------------------------------------
# Decontamination hook
# ---------------------------------------------------------------------------

def decontamination_enabled(cfg: Mapping) -> bool:
    block = cfg.get("gex_decontamination") or {}
    if not isinstance(block, Mapping):
        raise pipeline_config.ConfigError(
            "config key gex_decontamination must be a mapping"
        )
    return bool(block.get("enabled", False))


def load_hook_module():
    """`scripts/gex_grna_preprocess_hook.py`, imported on first use."""
    try:
        import scripts.gex_grna_preprocess_hook as hook
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.gex_grna_preprocess_hook"):
            raise
        import gex_grna_preprocess_hook as hook
    return hook


def check_decontamination_environment(
    cfg: Mapping, config_path: str | None, library: str
) -> None:
    """Check the ``CSM_GEX_DECONTAM_*`` contract set by Step 1a (WP7).

    Errors name the config key or the environment variable at fault.
    """
    block = cfg.get("gex_decontamination") or {}
    existing = block.get("existing_alignment") or {}
    if isinstance(existing, Mapping) and bool(existing.get("enabled", False)):
        raise PreprocessError(
            "config key gex_decontamination.existing_alignment.enabled is true: the "
            "existing-alignment sandbox route needs a Parse-made source and the v2.1 "
            "checkout; it is not part of the native GEX arm (docs/MIGRATING_TO_V3.md)"
        )
    missing = [name for name in DECONTAMINATION_ENVIRONMENT if not os.environ.get(name)]
    if missing:
        raise PreprocessError(
            "config key gex_decontamination.enabled is true but the environment "
            f"variable(s) {', '.join(missing)} are not set; run Step 1a through "
            "scripts/run_gex_step1a.py, which sets them before preprocess starts"
        )
    if os.environ["CSM_GEX_DECONTAM_LIBRARY"] != library:
        raise PreprocessError(
            f"CSM_GEX_DECONTAM_LIBRARY is {os.environ['CSM_GEX_DECONTAM_LIBRARY']!r} "
            f"but preprocess runs library {library!r}"
        )
    if config_path is not None:
        named = os.environ["CSM_GEX_DECONTAM_CONFIG"]
        try:
            same = os.path.samefile(named, config_path)
        except OSError:
            same = False
        if not same:
            raise PreprocessError(
                f"CSM_GEX_DECONTAM_CONFIG names {named}, which is not the config "
                f"preprocess runs with ({config_path})"
            )


def _environment_directory(name: str) -> str:
    return os.path.realpath(os.path.expanduser(os.environ.get(name, "")))


def check_hook_binding(hook, library: str) -> None:
    """Refuse a hook preloaded for another library, output directory or run.

    The hook caches its library, output directory and run id at the first
    ``preload_from_environment`` of an interpreter and returns the cached state
    afterwards, so a second library in the same process would write into the
    first library's filter directory. The cached values (``_LIBRARY``,
    ``_OUTPUT_DIR``, ``_RUN_ID``) are compared with the environment when the
    module exposes them.
    """
    cached_library = getattr(hook, "_LIBRARY", None)
    if cached_library is not None and str(cached_library) != library:
        raise PreprocessError(
            f"the decontamination hook in this process is bound to library "
            f"{cached_library!r} but CSM_GEX_DECONTAM_LIBRARY names {library!r}; the "
            "hook preloads once per interpreter, so run each library in its own process"
        )
    cached_output = getattr(hook, "_OUTPUT_DIR", None)
    if cached_output is not None and os.path.realpath(
        os.fspath(cached_output)
    ) != _environment_directory("CSM_GEX_DECONTAM_OUTPUT_DIR"):
        raise PreprocessError(
            f"the decontamination hook in this process writes to {cached_output} but "
            f"CSM_GEX_DECONTAM_OUTPUT_DIR names {os.environ.get('CSM_GEX_DECONTAM_OUTPUT_DIR')}; "
            "run each library in its own process"
        )
    cached_run = getattr(hook, "_RUN_ID", None)
    wanted_run = os.environ.get("CSM_GEX_DECONTAM_RUN_ID", "")
    if cached_run is not None and wanted_run and str(cached_run) != wanted_run:
        raise PreprocessError(
            f"the decontamination hook in this process uses run id {cached_run!r} but "
            f"CSM_GEX_DECONTAM_RUN_ID is {wanted_run!r}; run each library in its own process"
        )


def check_hook_manifest(manifest_path: str, manifest: Mapping, library: str) -> None:
    """The finalized hook manifest must belong to `library` and its output directory."""
    if manifest.get("library") != library:
        raise PreprocessError(
            f"decontamination manifest {manifest_path} belongs to library "
            f"{manifest.get('library')!r}, not {library!r} (CSM_GEX_DECONTAM_LIBRARY)"
        )
    if os.path.dirname(os.path.realpath(manifest_path)) != _environment_directory(
        "CSM_GEX_DECONTAM_OUTPUT_DIR"
    ):
        raise PreprocessError(
            f"decontamination manifest {manifest_path} does not lie in "
            f"CSM_GEX_DECONTAM_OUTPUT_DIR ({os.environ.get('CSM_GEX_DECONTAM_OUTPUT_DIR')})"
        )


def _remove_stale_hook_parts() -> None:
    """Delete worker parts left by an earlier attempt with the same run id."""
    run_id = os.environ.get("CSM_GEX_DECONTAM_RUN_ID", "")
    output = os.environ.get("CSM_GEX_DECONTAM_OUTPUT_DIR", "")
    if not run_id or not output or not os.path.isdir(output):
        return
    prefix = f".{run_id}."
    for name in os.listdir(output):
        if name.startswith(prefix):
            os.unlink(os.path.join(output, name))


# ---------------------------------------------------------------------------
# Worker state and chunk processing
# ---------------------------------------------------------------------------

_STATE: dict | None = None  # set in the parent before workers are forked


def _round_fragments(layout) -> tuple[dict, dict]:
    """Per round ``sequence -> (windzp, bci, sequence)`` as bytes; Round-1 stype."""
    fragments = {}
    stypes = {}
    for rnd in barcode_layout.ROUNDS:
        table = {}
        for sequence, row in layout.rounds[rnd].by_sequence.items():
            table[sequence] = (
                str(row.windzp).encode("ascii"),
                str(int(row.bci)).encode("ascii"),
                sequence.encode("ascii"),
            )
            if rnd == 1:
                stypes[sequence] = str(row.stype).encode("ascii")
        fragments[rnd] = table
    return fragments, stypes


def _build_state(layout, decoder, profile, token: str, process_dir: str, hook) -> dict:
    fragments, stypes = _round_fragments(layout)
    well_state = {}
    for sequence, row in layout.rounds[1].by_sequence.items():
        well_state[sequence] = _STATE_CODES[layout.round1_well_state(int(row.wind))]
    return {
        "layout": layout,
        "decoder": decoder,
        "profile": profile,
        "token": token.encode("ascii"),
        "process_dir": process_dir,
        "hook": hook,
        "fragments": fragments,
        "stypes": stypes,
        "well_state": well_state,
    }


def _worker_initializer() -> None:
    """Run once in every forked worker, before its first chunk.

    The decoder, the calibration and the preloaded classifier are inherited
    from the parent; a worker only checks that the state is there. The hook's
    per-chunk sink is opened by `process_chunk` (``start_worker``).
    """
    if _STATE is None:
        raise PreprocessError("preprocess worker started without the parent's state")


def quality_route_counters(decoder) -> dict | None:
    """The quality decoder's route counters (a copy), or None for any other mode.

    ``barcode_decoding.gex.mode: quality`` builds a
    ``barcode_decoder_quality.QualityDecoder``; its ``counter_dict()`` counts
    the route each decoded read took (DESIGN.md section 5.2). Parity decoders
    have none, and the statistics then gain no ``quality_routes`` key.
    """
    if getattr(decoder, "mode", None) != "quality":
        return None
    counter_dict = getattr(decoder, "counter_dict", None)
    if not callable(counter_dict):
        raise PreprocessError(
            "config key barcode_decoding.gex.mode is 'quality' but the decoder has no "
            "route counters (counter_dict)"
        )
    return {str(name): int(value) for name, value in counter_dict().items()}


def _load_quality_module():
    """`scripts/barcode_decoder_quality.py` (route-counter merge), imported on first use."""
    try:
        import scripts.barcode_decoder_quality as barcode_decoder_quality
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.barcode_decoder_quality"):
            raise
        import barcode_decoder_quality
    return barcode_decoder_quality


def part_path(process_dir: str, fastq_index: int, chunk_index: int) -> str:
    return os.path.join(
        process_dir, f".barcode_head.f{fastq_index:04d}.c{chunk_index:06d}.part.gz"
    )


def _record_error(path: str, record: int, problem: str) -> PreprocessError:
    return PreprocessError(f"{path}: record {record} (0-based) {problem}")


def process_chunk(task: tuple) -> dict:
    """Decode, classify, trim and write one chunk; return its counters.

    `task` is ``(fastq_index, chunk_index, first_record, r1_path, r2_path,
    r1_bytes, r2_bytes)``. Runs in a worker (or in the parent with one
    worker) and reads the module state `_STATE` set before forking.
    """
    state = _STATE
    if state is None:
        raise PreprocessError("process_chunk called before the preprocess state was built")
    fastq_index, chunk_index, first_record, r1_path, r2_path, data1, data2 = task
    lines1 = _split_lines(data1)
    lines2 = _split_lines(data2)
    del data1, data2
    for path, lines in ((r1_path, lines1), (r2_path, lines2)):
        if len(lines) % 4:
            raise _record_error(
                path,
                first_record + len(lines) // 4,
                "is incomplete; the file ends in the middle of a four-line FASTQ record",
            )
    n_pairs = len(lines1) // 4
    if len(lines2) // 4 != n_pairs:
        longer, shorter = (r1_path, r2_path) if n_pairs > len(lines2) // 4 else (r2_path, r1_path)
        raise PreprocessError(
            f"R1 and R2 differ in length: {shorter} ends after "
            f"{first_record + min(n_pairs, len(lines2) // 4)} records but {longer} has "
            "more. The pair is truncated or mismatched."
        )
    if n_pairs:
        for index in (0, n_pairs - 1):
            header1, header2 = lines1[4 * index], lines2[4 * index]
            if not fastq_inputs.headers_match(header1, header2):
                raise PreprocessError(
                    f"read names differ at record {first_record + index} (0-based): "
                    f"{header1!r} in {r1_path} versus {header2!r} in {r2_path}. The "
                    "files are not a matching R1/R2 pair."
                )

    stats = barcode_decoder.DecodeStats()
    reader = barcode_decoder.BarcodeReadDecoder(
        state["layout"], state["decoder"], state["profile"], stats
    )
    # Route counters of the quality decoder accumulate in the (forked or
    # in-process) decoder object across chunks; the chunk reports its delta.
    routes_before = quality_route_counters(state["decoder"])
    decode = reader.decode_read_bytes
    fragments1 = state["fragments"][1]
    fragments2 = state["fragments"][2]
    fragments3 = state["fragments"][3]
    stypes = state["stypes"]
    well_state = state["well_state"]
    token = state["token"]
    hook = state["hook"]
    write_decisions = write_rejected = False
    if hook is not None:
        hook.start_worker(
            fastq_index=fastq_index,
            chunk=chunk_index,
            parse_tso_sequence=TSO_SEQUENCE.decode("ascii"),
            parse_search_end=TSO_SEARCH_END,
        )
        write_decisions = bool(hook.write_read_decisions_enabled())
        write_rejected = bool(hook.write_rejected_raw_pairs_enabled())
    tso_text = TSO_SEQUENCE.decode("ascii")

    # per round: sequence -> [exact, total, survivors]
    wells = {1: {}, 2: {}, 3: {}}
    states = [0, 0, 0]  # survivors by Round-1 well state: sample, excluded, undeclared
    survivors = tso_trimmed = 0
    index_cache: dict = {}
    prefix_cache: dict = {}
    output: list[bytes] = []
    path = part_path(state["process_dir"], fastq_index, chunk_index)
    hook_stats: dict = {}
    with open(path, "wb") as handle:
        member = _GzipMember(handle)
        for offset in range(0, 4 * n_pairs, 4):
            header1 = lines1[offset]
            seq1 = lines1[offset + 1]
            qual1 = lines1[offset + 3]
            header2 = lines2[offset]
            seq2 = lines2[offset + 1]
            qual2 = lines2[offset + 3]
            if (
                header1[:1] != b"@"
                or lines1[offset + 2][:1] != b"+"
                or len(seq1) != len(qual1)
            ):
                raise _record_error(
                    r1_path, first_record + offset // 4,
                    "is not a four-line FASTQ record (expected '@' header, sequence, "
                    "'+' line and a quality line as long as the sequence)",
                )
            if (
                header2[:1] != b"@"
                or lines2[offset + 2][:1] != b"+"
                or len(seq2) != len(qual2)
            ):
                raise _record_error(
                    r2_path, first_record + offset // 4,
                    "is not a four-line FASTQ record (expected '@' header, sequence, "
                    "'+' line and a quality line as long as the sequence)",
                )
            result = decode(len(seq1), seq2, qual2)
            status = result.status
            if status == "too_short":
                continue  # the hook sees only pairs passing both length gates
            valid = status in _ACCEPTED
            if valid:
                decision = result.decision
                s1, s2, s3 = decision.sequences
                d1, d2, d3 = decision.distances
                for rnd_wells, sequence, distance in (
                    (wells[1], s1, d1), (wells[2], s2, d2), (wells[3], s3, d3)
                ):
                    counts = rnd_wells.get(sequence)
                    if counts is None:
                        counts = rnd_wells[sequence] = [0, 0, 0]
                    counts[1] += 1
                    if distance == 0:
                        counts[0] += 1
            positive = False
            trim_end = None
            if hook is not None:
                text1 = seq1.decode("latin-1")
                if write_decisions:
                    filter_decision = hook.classify_and_record_decision(
                        header1=header1.decode("latin-1"),
                        seq1=text1,
                        quality1=qual1.decode("latin-1"),
                        header2=header2.decode("latin-1"),
                        seq2=seq2.decode("latin-1"),
                        quality2=qual2.decode("latin-1"),
                        barcode_valid=valid,
                    )
                else:
                    filter_decision, compact_end = hook.process_compact(
                        seq1=text1, barcode_valid=valid
                    )
                positive = bool(filter_decision.filter_positive)
                if positive and write_rejected and not write_decisions:
                    hook.record_rejected_pair(
                        header1=header1.decode("latin-1"),
                        seq1=text1,
                        quality1=qual1.decode("latin-1"),
                        header2=header2.decode("latin-1"),
                        seq2=seq2.decode("latin-1"),
                        quality2=qual2.decode("latin-1"),
                    )
                if positive and valid:
                    f1, f2, f3 = fragments1[s1], fragments2[s2], fragments3[s3]
                    hook.record_barcode_evidence(
                        header1=header1.decode("latin-1"),
                        bc_wells=b"_".join((f1[0], f2[0], f3[0])).decode("ascii"),
                        bc_bci=b"_".join((f1[1], f2[1], f3[1])).decode("ascii"),
                        umi=result.umi.decode("latin-1"),
                        seq1=text1,
                        quality1=qual1.decode("latin-1"),
                    )
                if valid and not positive:
                    if write_decisions:
                        trim_end, route = hook.resolve_survivor_trim(
                            decision=filter_decision,
                            seq1=text1,
                            parse_tso_sequence=tso_text,
                            parse_search_end=TSO_SEARCH_END,
                        )
                        hook.record_survivor_trim(route)
                    else:
                        trim_end = compact_end
            if not valid or positive:
                continue

            survivors += 1
            if trim_end is None:
                trim_end = tso_trim_end(seq1)
            if trim_end > 0:
                seq1 = seq1[trim_end:]
                qual1 = qual1[trim_end:]
                tso_trimmed += 1
            states[well_state[s1]] += 1
            wells[1][s1][2] += 1
            wells[2][s2][2] += 1
            wells[3][s3][2] += 1
            triple = decision.sequences
            prefix = prefix_cache.get(triple)
            if prefix is None:
                f1, f2, f3 = fragments1[s1], fragments2[s2], fragments3[s3]
                prefix = b"".join((
                    b"@", f1[0], b"_", f2[0], b"_", f3[0],
                    b"__", stypes[s1],
                    b"__", f1[1], b"_", f2[1], b"_", f3[1],
                    b"__", f1[2], b"_", f2[2], b"_", f3[2],
                    b"__",
                ))
                if len(prefix_cache) < 200_000:
                    prefix_cache[triple] = prefix
            index = sequencing_index(header1, index_cache)
            output.append(b"".join((
                prefix, result.umi, b"__", token,
                b"__SI_" + index if index is not None else b"",
                b"__OH_", header1, b"\n", seq1, b"\n+\n", qual1, b"\n",
            )))
            if len(output) >= _FLUSH_RECORDS:
                member.write(b"".join(output))
                output.clear()
        member.write(b"".join(output))
        output.clear()
        member.close()
        if hook is not None:
            hook_stats = dict(hook.close_worker())

    stats.check_identity()
    routes = None
    if routes_before is not None:
        routes_after = quality_route_counters(state["decoder"])
        routes = {
            name: routes_after.get(name, 0) - routes_before.get(name, 0)
            for name in routes_after
        }
    return {
        "quality_routes": routes,
        "fastq_index": fastq_index,
        "chunk_index": chunk_index,
        "first_record": first_record,
        "n_pairs": n_pairs,
        "part": path,
        "decode": stats.to_dict(),
        "survivors": survivors,
        "tso_trimmed": tso_trimmed,
        "round1_states": states,
        "wells": {rnd: {seq: list(counts) for seq, counts in table.items()} for rnd, table in wells.items()},
        "hook": hook_stats,
    }


# ---------------------------------------------------------------------------
# Restart (completion file)
# ---------------------------------------------------------------------------

def process_dir_for(out_dir: str | os.PathLike) -> str:
    return os.path.join(os.fspath(out_dir), PROCESS_DIR_NAME)


def read_completion(process_dir: str | os.PathLike) -> dict | None:
    """``preprocess.complete.json`` as a dict, or None when absent or unreadable."""
    path = os.path.join(os.fspath(process_dir), COMPLETE_NAME)
    try:
        with open(path, encoding="ascii") as handle:
            payload = json.load(handle)
    except (OSError, ValueError):
        return None
    return payload if isinstance(payload, dict) else None


def completion_mismatch(
    process_dir: str | os.PathLike,
    *,
    settings_identity: str,
    layout_identity: str,
    whitelist_identity: str,
    input_identity_sha256: str,
    decontamination: bool,
) -> str | None:
    """Why the recorded preprocess outputs cannot be reused; None when they can.

    Compares the identities recorded in ``preprocess.complete.json`` with the
    current ones and re-hashes every recorded file (the survivor FASTQ, the
    contract files and, when decontamination is on, the hook manifest).
    """
    process_dir = os.fspath(process_dir)
    marker = read_completion(process_dir)
    if marker is None:
        return f"{COMPLETE_NAME} is absent or unreadable"
    if marker.get("complete") is not True or marker.get("schema") != COMPLETE_SCHEMA:
        return f"{COMPLETE_NAME} is not a complete schema-{COMPLETE_SCHEMA} record"
    expected = {
        "settings_identity": settings_identity,
        "layout_identity": layout_identity,
        "whitelist_identity": whitelist_identity,
    }
    for key, value in expected.items():
        if marker.get(key) != value:
            return f"{key} changed"
    if (marker.get("input_identity") or {}).get("ordered_identity_sha256") != input_identity_sha256:
        return "the input FASTQ identity changed (files replaced, resized, touched or reordered)"
    if bool((marker.get("decontamination") or {}).get("enabled")) != bool(decontamination):
        return "gex_decontamination.enabled changed"
    head = marker.get("barcode_head") or {}
    head_path = os.path.join(process_dir, BARCODE_HEAD_NAME)
    if not os.path.isfile(head_path) or _sha256_file(head_path) != head.get("sha256"):
        return f"{BARCODE_HEAD_NAME} is missing or changed"
    for name, digest in (marker.get("artifacts") or {}).items():
        path = os.path.join(process_dir, name)
        if not os.path.isfile(path) or _sha256_file(path) != digest:
            return f"{name} is missing or changed"
    if decontamination:
        manifest = (marker.get("decontamination") or {}).get("manifest")
        digest = (marker.get("decontamination") or {}).get("manifest_sha256")
        if not manifest or not os.path.isfile(manifest) or _sha256_file(manifest) != digest:
            return "the decontamination manifest is missing or changed"
    return None


def _remove_stale_outputs(process_dir: str) -> None:
    """Remove the completion file first, then every preprocess output."""
    for name in _STALE_NAMES:
        path = os.path.join(process_dir, name)
        if os.path.lexists(path):
            os.unlink(path)
    for name in os.listdir(process_dir):
        if _PART_PATTERN.match(name) or name.startswith(f".{BARCODE_HEAD_NAME}.tmp"):
            os.unlink(os.path.join(process_dir, name))


# ---------------------------------------------------------------------------
# Detection
# ---------------------------------------------------------------------------

def load_detector():
    """`scripts/barcode_detect.py` (DESIGN.md section 8), or an error naming the key."""
    try:
        try:
            import scripts.barcode_detect as detector
        except ModuleNotFoundError as error:
            if error.name not in ("scripts", "scripts.barcode_detect"):
                raise
            import barcode_detect as detector
        return detector
    except ModuleNotFoundError as error:
        if error.name != "barcode_detect":
            raise
        raise PreprocessError(
            "scripts/barcode_detect.py cannot be imported; preprocess runs the layout "
            "checks of docs/AUTO_DETECTION.md through it (config key auto_detect)"
        ) from None


def _verdict(results: Sequence[Any]) -> str:
    statuses = {str(getattr(result, "status", "")) for result in results}
    for level in ("error", "insufficient", "warn"):
        if level in statuses:
            return level
    return "ok"


_RESULT_FIELDS = ("id", "status", "scope", "observed", "threshold", "message", "remedy")


def _result_record(result: Any) -> dict:
    """A check result as JSON: ``CheckResult.to_dict()`` when the result has it."""
    if hasattr(result, "to_dict"):
        record = dict(result.to_dict())
    elif isinstance(result, Mapping):
        record = dict(result)
    elif hasattr(result, "_asdict"):
        record = dict(result._asdict())
    else:
        record = {key: getattr(result, key, None) for key in _RESULT_FIELDS}
    return json.loads(json.dumps(record, default=str))


def _result_line(result: Any) -> str:
    """One readable line of a check result (``CheckResult.line()`` when present)."""
    if hasattr(result, "line"):
        return str(result.line())
    record = _result_record(result)
    scope = f" ({record['scope']})" if record.get("scope") else ""
    text = f"[{record.get('id')}] {record.get('status')}{scope}: {record.get('message') or ''}"
    text += f" (observed {record.get('observed')}, threshold {record.get('threshold')})"
    if record.get("remedy"):
        text += f" -- remedy: {record['remedy']}"
    return text


def _run_a_checks(detector, cfg, config_path, library, pairs, layout, process_dir, options):
    """A checks before calibration and decoding; returns the run-definition record.

    The record is ``DetectionReport.run_definition_record`` when the detector
    offers it: ``overrides`` lists the findings let through by a config key.
    """
    record = {
        "enabled": bool(options["enabled"]),
        "on_mismatch": options["on_mismatch"],
        "overrides": [],
        "auto_detect_overrides": pipeline_config.auto_detect_overrides(cfg),
    }
    if detector is None:
        record.update(verdict="not_run", report=None)
        return record
    if not options["enabled"]:
        record.update(verdict="disabled", report=None)
        return record
    report = detector.run_detection(cfg, config_path, library, ARM, pairs, layout)
    report.write(
        os.path.join(process_dir, DETECTION_JSON_NAME),
        os.path.join(process_dir, DETECTION_TEXT_NAME),
    )
    report.raise_if_blocking()
    if hasattr(report, "run_definition_record"):
        return {"auto_detect_overrides": record["auto_detect_overrides"],
                **report.run_definition_record(DETECTION_JSON_NAME)}
    verdict = getattr(report, "verdict", None) or _verdict(getattr(report, "results", ()))
    record.update(verdict=str(verdict), report=DETECTION_JSON_NAME)
    return record


def _blocking_assertions(detector, results, library, cfg, options) -> list:
    """B findings that stop the run; ``auto_detect.on_mismatch`` never applies.

    Uses ``barcode_detect.assertion_report`` when the detector offers it: an
    ``error`` always blocks, ``insufficient`` blocks unless
    ``auto_detect.allow_small_input`` is true.
    """
    if hasattr(detector, "assertion_report"):
        report = detector.assertion_report(results, library=library, arm=ARM, cfg=cfg)
        return list(report.blocking())
    allow_small = bool(options.get("allow_small_input", False))
    return [
        result for result in results
        if _result_record(result).get("status") == "error"
        or (_result_record(result).get("status") == "insufficient" and not allow_small)
    ]


def _run_b_checks(detector, statistics, decode_payload, layout, cfg, options) -> list[dict]:
    """B assertions after decoding; a blocking finding always stops the run."""
    if detector is None:
        return []
    results = list(detector.post_run_assertions(
        {**statistics, "barcode_decode_stats": decode_payload}, layout, ARM, cfg
    ))
    records = [_result_record(result) for result in results]
    for result, record in zip(results, records):
        if record.get("status") not in ("ok", None):
            print(f"[gex_preprocess] post-run check {_result_line(result)}", file=sys.stderr)
    blocking = _blocking_assertions(detector, results, layout.library, cfg, options)
    if blocking:
        raise PreprocessError(
            f"post-run layout assertion(s) failed for library {layout.library} "
            "(docs/AUTO_DETECTION.md; auto_detect.on_mismatch does not apply to them):\n"
            + "\n".join("  " + _result_line(result) for result in blocking)
            + "\nAn insufficient finding is let through only by config key "
            "auto_detect.allow_small_input: true."
        )
    return records


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def _dead_worker_error(task_label: str, error: BaseException) -> PreprocessError:
    return PreprocessError(
        f"a preprocess worker died while processing {task_label}: {error}. A worker "
        "killed without a Python error is usually the scheduler enforcing the "
        "per-slot memory limit; request more memory per slot or fewer --threads"
    )


class _Totals:
    """Chunk results merged in chunk order."""

    def __init__(self, pairs):
        self.decode = barcode_decoder.DecodeStats()
        self.survivors = 0
        self.tso_trimmed = 0
        self.round1_states = [0, 0, 0]
        self.wells = {1: {}, 2: {}, 3: {}}
        self.hook = dict.fromkeys(HOOK_STATISTIC_KEYS, 0)
        self.lanes = [
            {
                "pair_index": pair.lane_index,
                "r1": pair.r1,
                "r2": pair.r2,
                "chunks": 0,
                "number_of_reads": 0,
                "reads_too_short": 0,
                "reads_ambig_bc": 0,
                "reads_decoded": 0,
                "reads_valid_barcode": 0,
            }
            for pair in pairs
        ]
        self.chunks = 0
        self.quality_routes = None  # merged route counters (quality mode only)

    def add(self, result: dict) -> None:
        decode = barcode_decoder.DecodeStats.from_dict(result["decode"])
        self.decode.merge(decode)
        routes = result.get("quality_routes")
        if routes is not None:
            merge = _load_quality_module().merge_counters
            self.quality_routes = (
                merge(routes) if self.quality_routes is None
                else merge(self.quality_routes, routes)
            )
        self.survivors += result["survivors"]
        self.tso_trimmed += result["tso_trimmed"]
        for position, count in enumerate(result["round1_states"]):
            self.round1_states[position] += count
        for rnd, table in result["wells"].items():
            target = self.wells[int(rnd)]
            for sequence, counts in table.items():
                current = target.setdefault(sequence, [0, 0, 0])
                for position in range(3):
                    current[position] += counts[position]
        for key, value in result["hook"].items():
            if key not in self.hook:
                raise PreprocessError(
                    f"the decontamination hook reported an unknown statistic {key!r}; "
                    "update gex_preprocess.HOOK_STATISTIC_KEYS together with the hook"
                )
            self.hook[key] += int(value)
        lane = self.lanes[result["fastq_index"]]
        rows = decode.counts()
        lane["chunks"] += 1
        lane["number_of_reads"] += rows["number_of_reads"]
        lane["reads_too_short"] += rows["reads_too_short"]
        lane["reads_ambig_bc"] += rows["reads_ambig_bc"]
        lane["reads_decoded"] += decode.reads_decoded
        lane["reads_valid_barcode"] += result["survivors"]
        self.chunks += 1


def _append_part(result: dict, output, digest, totals: _Totals) -> None:
    """Append one worker part to the survivor FASTQ, hash its content, delete it."""
    path = result["part"]
    decompressor = zlib.decompressobj(16 + zlib.MAX_WBITS)
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(_COPY_BLOCK_BYTES), b""):
            output.write(block)
            digest.update(decompressor.decompress(block))
    digest.update(decompressor.flush())
    if not decompressor.eof or decompressor.unused_data:
        raise PreprocessError(f"worker part {path} is not one complete gzip member")
    os.unlink(path)
    totals.add(result)


def _wells_record(layout, wells: Mapping[int, Mapping[str, list]]) -> dict:
    record = {}
    for rnd in barcode_layout.ROUNDS:
        by_wind: dict[int, list[int]] = {}
        for sequence, counts in wells[rnd].items():
            wind = int(layout.rounds[rnd].by_sequence[sequence].wind)
            current = by_wind.setdefault(wind, [0, 0, 0])
            for position in range(3):
                current[position] += counts[position]
        rows = []
        for wind in sorted(by_wind):
            exact, total, survivors = by_wind[wind]
            row = {
                "wind": wind,
                "well": layout.well_label(rnd, wind),
                "exact": exact,
                "total": total,
                "survivors": survivors,
            }
            if rnd == 1:
                row["state"] = layout.round1_well_state(wind)
                row["sample"] = layout.sample_for_round1_wind(wind)
            rows.append(row)
        record[str(rnd)] = rows
    return record


def _statistics(totals: _Totals, calibration) -> dict:
    counts = totals.decode.counts()
    rows: dict[str, int | float] = {
        "number_of_reads": counts["number_of_reads"],
        "reads_valid_barcode": totals.survivors,
        "reads_too_short": counts["reads_too_short"],
        "reads_ambig_bc": counts["reads_ambig_bc"],
    }
    for key in DECODE_STATISTIC_KEYS:
        if key in counts and key not in rows:
            rows[key] = counts[key]
    rows["reads_round1_unassigned_well"] = totals.round1_states[2]
    rows["reads_excluded_wells"] = totals.round1_states[1]
    rows["reads_tso_trim"] = totals.tso_trimmed
    for rnd, value in zip(barcode_layout.ROUNDS, calibration.perfect_fractions()):
        rows[f"bc{rnd}_perfrac"] = float(value)
    for rnd, value in zip(barcode_layout.ROUNDS, calibration.round_q30):
        rows[f"bc{rnd}_Q30"] = float(value)
    rows.update(totals.hook)
    ordered = {key: rows[key] for key in PREPROCESS_STATISTIC_KEYS}
    if set(ordered) != set(rows):
        raise PreprocessError("internal: preprocess statistics keys out of step")
    return ordered


def _check_consistency(statistics: Mapping, totals: _Totals, hook_enabled: bool) -> None:
    totals.decode.check_identity()
    decoded = statistics["reads_bc_exact"] + statistics["reads_bc_corrected"]
    removed = statistics["csm_gex_filter_positive_valid_barcode_reads"]
    problems = []
    if statistics["reads_valid_barcode"] + removed != decoded:
        problems.append(
            "reads_valid_barcode + csm_gex_filter_positive_valid_barcode_reads != decoded reads"
        )
    if sum(totals.round1_states) != statistics["reads_valid_barcode"]:
        problems.append("Round-1 well states do not sum to reads_valid_barcode")
    if hook_enabled:
        examined = statistics["number_of_reads"] - statistics["reads_too_short"]
        if statistics["csm_gex_filter_reads_examined"] != examined:
            problems.append("csm_gex_filter_reads_examined != pairs passing the length gates")
    if problems:
        raise PreprocessError("preprocess statistics are inconsistent: " + "; ".join(problems))


def run_preprocess(
    cfg: Mapping,
    config_path: str | None,
    library: str,
    out_dir: str | os.PathLike,
    *,
    settings_identity: str,
    genome_dir: str,
    reference_identity: str,
    workers: int = 1,
    reuse: bool = True,
    detector: Any = "auto",
    hook_module: Any = None,
    chunk_pairs: int = CHUNK_PAIRS,
    pipeline_version: str = PIPELINE_VERSION,
    quiet: bool = True,
) -> PreprocessResult:
    """Preprocess the GEX reads of `library` into ``<out_dir>/process``.

    `settings_identity`, `genome_dir` and `reference_identity` are recorded in
    the run definition and the completion file (the settings identity of
    DESIGN.md section 7.7 is computed by the caller). `workers` is the number
    of decoding processes (1 runs in this process). `detector` is the layout
    detector module (``"auto"`` imports ``scripts/barcode_detect.py``; None
    skips the checks and records the verdict ``not_run``, for callers that
    run them themselves). `hook_module` replaces the decontamination hook
    module (tests). `chunk_pairs` is the chunk size (`CHUNK_PAIRS`; recorded).
    """
    if isinstance(workers, bool) or not isinstance(workers, int) or workers < 1:
        raise PreprocessError(f"workers must be a positive integer; got {workers!r}")
    if isinstance(chunk_pairs, bool) or not isinstance(chunk_pairs, int) or chunk_pairs < 1:
        raise PreprocessError(f"chunk_pairs must be a positive integer; got {chunk_pairs!r}")
    if not settings_identity:
        raise PreprocessError("run_preprocess needs the settings identity "
                              "(gex_alignment.settings_identity; docs/MIGRATING_TO_V3.md)")

    fastq_inputs.check_fastq_inputs(cfg, config_path=config_path)
    layout = barcode_layout.load_layout(cfg, config_path, library, quiet=quiet)
    profile = pipeline_config.decoder_profile(cfg, ARM)
    options = pipeline_config.auto_detect_options(cfg)
    pairs = fastq_inputs.resolve_fastq_pairs(cfg, library, ARM, config_path=config_path)
    identity = fastq_inputs.input_identity(
        library, pairs, ordering=fastq_inputs.fastq_ordering(cfg, library, ARM)
    )
    input_sha = identity["ordered_identity_sha256"]

    hook_enabled = decontamination_enabled(cfg)
    hook = None
    if hook_enabled:
        check_decontamination_environment(cfg, config_path, library)
        hook = hook_module if hook_module is not None else load_hook_module()
        try:
            hook.preload_from_environment()
        except Exception as error:  # the hook raises RuntimeError on config problems
            raise PreprocessError(
                f"the GEX decontamination hook cannot start for library {library} "
                f"(config key gex_decontamination): {error}"
            ) from error
        check_hook_binding(hook, library)
    if detector == "auto":
        detector = load_detector()

    out_dir = os.fspath(out_dir)
    process_dir = process_dir_for(out_dir)
    os.makedirs(process_dir, exist_ok=True)
    if os.path.exists(os.path.join(process_dir, barcode_layout.LEGACY_RUN_DEFINITION_NAME)):
        raise PreprocessError(
            f"{process_dir} holds a Parse-made run (run_proc_def.json); legacy output "
            "directories are not resumable by the native Step 1a. Set paths.output_dir "
            "to a new directory (docs/MIGRATING_TO_V3.md)"
        )
    complete_path = os.path.join(process_dir, COMPLETE_NAME)
    head_path = os.path.join(process_dir, BARCODE_HEAD_NAME)

    if reuse:
        reason = completion_mismatch(
            process_dir,
            settings_identity=settings_identity,
            layout_identity=layout.layout_identity,
            whitelist_identity=layout.whitelist_identity,
            input_identity_sha256=input_sha,
            decontamination=hook_enabled,
        )
        if reason is None and hook is not None and not hook.existing_filter_manifest_is_compatible():
            reason = "the decontamination manifest is not compatible with the current filter"
        if reason is None:
            marker = read_completion(process_dir)
            statistics = dict(marker["statistics"])
            # auto_detect is outside the settings identity, so the B assertions
            # (statistics only, cheap) are re-evaluated under the current config.
            with open(os.path.join(process_dir, DECODE_STATS_NAME), encoding="ascii") as handle:
                recorded_payload = json.load(handle)
            _run_b_checks(detector, statistics, recorded_payload, layout, cfg, options)
            gex_stats.update_pre_align_stats(process_dir, statistics)
            print(f"[gex_preprocess] library {library}: reusing preprocess outputs ({complete_path})")
            return PreprocessResult(process_dir, True, statistics, head_path, complete_path)
        if os.path.exists(complete_path):
            print(f"[gex_preprocess] library {library}: rerunning preprocess: {reason}")

    _remove_stale_outputs(process_dir)
    if hook is not None:
        _remove_stale_hook_parts()

    sample = barcode_decoder.read_calibration_sample([pair.r2 for pair in pairs], layout, profile)
    # The A checks run before calibration (as in Step 2), so a layout that does
    # not describe the reads is diagnosed by its check id; calibrate's 1 % error
    # stays the backstop.
    detection = _run_a_checks(detector, cfg, config_path, library, pairs, layout, process_dir, options)
    calibration = barcode_decoder.calibrate(sample, layout, profile)
    if calibration.short_input:
        print(
            f"[gex_preprocess] warning: library {library}: the calibration window of "
            f"barcode_decoding.gex.calibration is longer than {pairs[0].r2}; calibrated on "
            f"all {calibration.n_sampled} records (short_input)",
            file=sys.stderr,
        )
    decoder = barcode_decoder.make_decoder(layout, calibration, profile)

    barcode_layout.write_barcode_data_csv(process_dir, layout)
    barcode_decoder.write_calibration(calibration, os.path.join(process_dir, CALIBRATION_NAME))
    barcode_layout.write_run_definition(
        process_dir,
        layout,
        pipeline_version=pipeline_version,
        arm=ARM,
        decoder_profile=profile,
        calibration=calibration.summary(),
        genome_dir=genome_dir,
        reference_identity=reference_identity,
        fastq_pairs=pairs,
        fastq_identity=input_sha,
        chunk_pairs=chunk_pairs,
        detection=detection,
        settings_identity=settings_identity,
    )

    token = run_token(settings_identity, input_sha)
    totals = _Totals(pairs)
    temporary_head = os.path.join(process_dir, f".{BARCODE_HEAD_NAME}.tmp")
    head_digest = hashlib.sha256()
    global _STATE
    _STATE = _build_state(layout, decoder, profile, token, process_dir, hook)
    executor = None
    try:
        with open(temporary_head, "wb") as output:
            if workers > 1:
                if "fork" not in multiprocessing.get_all_start_methods():
                    raise PreprocessError(
                        "parallel preprocess needs the 'fork' start method, which this "
                        "platform lacks; run with one worker"
                    )
                gc.collect()
                gc.freeze()
                executor = concurrent.futures.ProcessPoolExecutor(
                    max_workers=workers,
                    mp_context=multiprocessing.get_context("fork"),
                    initializer=_worker_initializer,
                )
            pending: collections.deque = collections.deque()

            def finish_one() -> None:
                task_label, future = pending.popleft()
                try:
                    result = future.result()
                except PreprocessError:
                    raise
                except concurrent.futures.BrokenExecutor as error:
                    raise _dead_worker_error(task_label, error) from error
                except Exception as error:
                    raise PreprocessError(
                        f"preprocess failed on {task_label}: {type(error).__name__}: {error}"
                    ) from error
                _append_part(result, output, head_digest, totals)

            for pair in pairs:
                with fastq_inputs.FastqStream(pair.r1) as stream1, fastq_inputs.FastqStream(
                    pair.r2
                ) as stream2:
                    cutter1 = fastq_inputs_cutter(stream1)
                    cutter2 = fastq_inputs_cutter(stream2)
                    chunk_index = 0
                    first_record = 0
                    while True:
                        data1 = cutter1.take(4 * chunk_pairs)
                        data2 = cutter2.take(4 * chunk_pairs)
                        if not data1 and not data2:
                            break
                        if not data1 or not data2:
                            ended, other = (pair.r1, pair.r2) if not data1 else (pair.r2, pair.r1)
                            raise PreprocessError(
                                f"R1 and R2 differ in length: {ended} ends after "
                                f"{first_record} records but {other} has more. The pair "
                                "is truncated or mismatched."
                            )
                        task = (
                            pair.lane_index, chunk_index, first_record,
                            pair.r1, pair.r2, data1, data2,
                        )
                        label = f"chunk {chunk_index} of FASTQ pair {pair.lane_index} ({pair.r1})"
                        del data1, data2
                        if executor is None:
                            try:
                                result = process_chunk(task)
                            except PreprocessError:
                                raise
                            except Exception as error:
                                raise PreprocessError(
                                    f"preprocess failed on {label}: "
                                    f"{type(error).__name__}: {error}"
                                ) from error
                            _append_part(result, output, head_digest, totals)
                        else:
                            try:
                                future = executor.submit(process_chunk, task)
                            except concurrent.futures.BrokenExecutor as error:
                                in_flight = ", ".join(item[0] for item in pending) or "none"
                                raise _dead_worker_error(
                                    f"{label} (submitting; chunks in flight: {in_flight})",
                                    error,
                                ) from error
                            pending.append((label, future))
                            while len(pending) >= workers + 2:
                                finish_one()
                        del task
                        chunk_index += 1
                        first_record += chunk_pairs
            while pending:
                finish_one()
            output.flush()
            os.fsync(output.fileno())
    except BaseException:
        if executor is not None:
            executor.shutdown(wait=True, cancel_futures=True)
            executor = None
        _remove_stale_outputs(process_dir)
        raise
    finally:
        if executor is not None:
            executor.shutdown(wait=True)
        _STATE = None
        if gc.get_freeze_count():
            gc.unfreeze()
    os.replace(temporary_head, head_path)

    hook_manifest = None
    if hook is not None:
        hook_manifest = hook.finalize_from_environment()
        with open(hook_manifest, encoding="utf-8") as handle:
            manifest_payload = json.load(handle)
        check_hook_manifest(hook_manifest, manifest_payload, library)
        manifest_statistics = manifest_payload.get("statistics", {})
        for key, value in manifest_statistics.items():
            if totals.hook.get(key) != value:
                raise PreprocessError(
                    f"decontamination manifest {hook_manifest}: statistic {key} = {value} "
                    f"but the preprocess workers counted {totals.hook.get(key)}"
                )

    statistics = _statistics(totals, calibration)
    _check_consistency(statistics, totals, hook is not None)
    gex_stats.update_pre_align_stats(process_dir, statistics)
    decode_payload = {
        "schema": DECODE_STATS_SCHEMA,
        "library": library,
        "arm": ARM,
        "whitelist_identity": layout.whitelist_identity,
        "layout_identity": layout.layout_identity,
        "decoder_profile": profile.to_dict(),
        "calibration": {
            **calibration.summary(),
            "perfect_fractions": list(calibration.perfect_fractions()),
            "round_exact": list(calibration.round_exact),
            "round_q30": list(calibration.round_q30),
        },
        "counts": totals.decode.counts(),
        "per_round_classes": {str(rnd): classes for rnd, classes in totals.decode.per_round().items()},
        "wells": _wells_record(layout, totals.wells),
        "round1_well_states": {
            "sample": totals.round1_states[0],
            "excluded": totals.round1_states[1],
            "undeclared": totals.round1_states[2],
        },
        "per_lane": totals.lanes,
        "preprocess": {
            "chunk_pairs": chunk_pairs,
            "chunks": totals.chunks,
            "reads_valid_barcode": totals.survivors,
            "reads_tso_trim": totals.tso_trimmed,
            "tso_sequence": TSO_SEQUENCE.decode("ascii"),
            "tso_search_end": TSO_SEARCH_END,
            "decontamination": hook is not None,
        },
    }
    if getattr(decoder, "mode", None) == "quality":
        # Route counters of every chunk, merged (DESIGN.md section 5.2). In
        # parity mode the key is absent and the payload keeps its parity form.
        decode_payload["quality_routes"] = (
            totals.quality_routes if totals.quality_routes is not None
            else _load_quality_module().merge_counters()
        )
    _write_json_atomic(os.path.join(process_dir, DECODE_STATS_NAME), decode_payload)

    assertions = _run_b_checks(detector, statistics, decode_payload, layout, cfg, options)

    artifacts = {
        name: _sha256_file(os.path.join(process_dir, name))
        for name in (
            barcode_layout.RUN_DEFINITION_NAME,
            barcode_layout.BARCODE_DATA_NAME,
            CALIBRATION_NAME,
            DECODE_STATS_NAME,
        )
    }
    marker = {
        "schema": COMPLETE_SCHEMA,
        "complete": True,
        "library": library,
        "arm": ARM,
        "pipeline_version": pipeline_version,
        "settings_identity": settings_identity,
        "layout_identity": layout.layout_identity,
        "whitelist_identity": layout.whitelist_identity,
        "input_identity": {
            "ordering": identity["ordering"],
            "pair_count": identity["pair_count"],
            "ordered_identity_sha256": input_sha,
        },
        "chunk_pairs": chunk_pairs,
        "barcode_head": {
            "file": BARCODE_HEAD_NAME,
            "sha256": _sha256_file(head_path),
            "size_bytes": os.path.getsize(head_path),
            "decompressed_sha256": head_digest.hexdigest(),
            "records": totals.survivors,
        },
        "artifacts": artifacts,
        "decontamination": {
            "enabled": hook is not None,
            "manifest": hook_manifest,
            "manifest_sha256": _sha256_file(hook_manifest) if hook_manifest else None,
        },
        "detection_verdict": detection["verdict"],
        "post_run_assertions": assertions,
        # Thresholds in force and code identity (DESIGN.md 18.2 items 6, 7);
        # recorded only, never compared by the restart check.
        "auto_detect_overrides": pipeline_config.auto_detect_overrides(cfg),
        "code_sha256": grna_io.code_sha256(),
        # Peak memory (DESIGN.md 18.4 item 11): recorded only, never compared.
        "peak_rss_bytes": grna_io.peak_rss_bytes(),
        "statistics": statistics,
    }
    _write_json_atomic(complete_path, marker)
    print(
        f"[gex_preprocess] library {library}: {statistics['number_of_reads']} read pairs, "
        f"{statistics['reads_valid_barcode']} valid-barcode survivors written to {head_path}"
    )
    return PreprocessResult(process_dir, False, statistics, head_path, complete_path)


def fastq_inputs_cutter(stream) -> _LineCutter:
    """A line cutter over the decompressed bytes of a `fastq_inputs.FastqStream`."""
    return _LineCutter(stream.raw)


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------

def _load_gex_alignment():
    """`scripts/gex_alignment.py`, owner of the settings identity (DESIGN.md 7.7)."""
    try:
        import scripts.gex_alignment as gex_alignment
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.gex_alignment"):
            raise
        import gex_alignment
    return gex_alignment


def _settings_identity_from_config(cfg, config_path, library) -> str:
    """The native settings identity, exactly as the later stages compute it.

    ``gex_alignment.settings_identity(config, config_path, library)`` is the
    value `gex_run_context.build_run_context` compares the run definition with.
    """
    return str(_load_gex_alignment().settings_identity(cfg, config_path, library))


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Native GEX preprocess (barcode decoding, decontamination, TSO trim)."
    )
    parser.add_argument("--config", required=True, help="pipeline config YAML")
    parser.add_argument("--library", required=True, help="libraries[].sublibrary_name")
    parser.add_argument("--threads", type=int, default=1, help="decoding worker processes")
    parser.add_argument(
        "--out-dir", help="library output directory (default {paths.output_dir}/gex_<library>)"
    )
    parser.add_argument(
        "--settings-identity",
        help="override the settings identity (docs/MIGRATING_TO_V3.md, settings that need a new "
        "output directory; default: "
        "gex_alignment.settings_identity of the config; later stages refuse any other value)",
    )
    parser.add_argument(
        "--force", action="store_true", help="recompute even when the completion file matches"
    )
    arguments = parser.parse_args(argv)
    try:
        if arguments.threads < 1:
            raise PreprocessError(f"--threads must be a positive integer; got {arguments.threads}")
        config_path = os.path.abspath(arguments.config)
        cfg = pipeline_config.load_config(config_path)
        gex_alignment = _load_gex_alignment()
        out_dir = arguments.out_dir
        if out_dir is None:
            if not (cfg.get("paths") or {}).get("output_dir"):
                raise PreprocessError("config key paths.output_dir is required (or pass --out-dir)")
            # The same resolution as the later stages (gex_alignment.library_output_dir).
            out_dir = gex_alignment.library_output_dir(cfg, config_path, arguments.library)
        genome_dir = gex_alignment.genome_dir(cfg, config_path)
        reference_identity = gex_alignment.star_reference_identity(cfg, config_path)
        settings = arguments.settings_identity or _settings_identity_from_config(
            cfg, config_path, arguments.library
        )
        run_preprocess(
            cfg,
            config_path,
            arguments.library,
            out_dir,
            settings_identity=settings,
            genome_dir=os.fspath(genome_dir),
            reference_identity=reference_identity,
            workers=arguments.threads,
            reuse=not arguments.force,
            quiet=False,
        )
    except (ValueError, RuntimeError, OSError) as error:
        print(f"[gex_preprocess] ERROR: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
