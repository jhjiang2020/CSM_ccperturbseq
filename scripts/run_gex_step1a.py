#!/usr/bin/env python3
"""GEX Step 1a for one sublibrary, without Parse (DESIGN.md sections 3, 6-8).

Stages, in this order (each one stops the run with a non-zero exit):

1. **Config.** ``pipeline_config.load_config``; the existing-alignment sandbox
   route is rejected (section 7.8); ``gex_alignment.backend_options``.
2. **Inputs.** ``fastq_inputs.check_fastq_inputs`` for the whole config, then
   the library's GEX pairs (section 14, item 9).
3. **Output checks.** A Parse-made ``process/`` directory is refused (section
   10.1); a missing cell-bound source is refused (``check_cell_bound``, which
   calls ``gex_run_context.check_cell_bound``; a fixed ``cell_calling.cell_umi_threshold``
   with no declared cell bound is a warning, since Step 5's pairing check then
   stops); the guide-layout checks that need no reads (``check_guide_layout_config``:
   A10 stops, nested-reference and tolerance-key warnings);
   ``gex_alignment.check_output_backend`` and a
   read-only comparison of the settings identity with the counting markers
   (``check_settings_binding``) run before hours of work start (kallisto:
   reference manifest and executable). Nothing is written here: the settings
   binding ``process/gex_counting.settings.json`` is written by
   ``gex_runtime.run_counting`` when counting starts, so a run that stopped
   before counting can be corrected and rerun in place.
4. **Decontamination environment** (``gex_decontamination.enabled``): the
   ``CSM_GEX_DECONTAM_*`` variables the hook reads, and
   ``<paths.output_dir>/gex_grna_filter/<library>/step1a_input_identity.json``
   (the ordered FASTQ identity) written before preprocessing starts. With
   decontamination off every such variable is removed from the environment.
5. **Preprocess** (``gex_preprocess.run_preprocess``). The layout-detection
   gate of section 8 runs inside it: the A checks after the calibration sample
   is read and before decoding, the B1/B2 assertions after decoding.
6. **Alignment and counting** by route: STAR (``gex_star.run_alignment``, which
   checks B5 before and B6 after STAR) followed by the STAR counter
   (``run_star_fractional.run_counting``, unique or fractional); or kallisto
   (``run_kallisto_gex.run_counting``). Counting runs through
   ``gex_runtime.run_counting``, which calls cells (B3) and seals
   ``process/{backend}.complete.json``.
7. **Fresh harmonized-BAM record** (STAR with decontamination):
   ``gex_grna_bam_filter.register_fresh_harmonized_bam`` on
   ``process/barcode_headAligned_sorted.bam``.
8. **Completion check**: ``gex_alignment.validate_completion`` on the sealed
   library (structure and settings; files are hashed by the stages).

Exit status: 0 complete; 1 a stage failed; 2 invalid arguments or config
(including options of the retired Parse wrapper).

    python scripts/run_gex_step1a.py --config config.yaml --library C1 --threads 16
    python scripts/run_gex_step1a.py --config config.yaml --task-index "${SGE_TASK_ID}"
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import traceback
from pathlib import Path

try:
    import scripts.pipeline_config as pipeline_config
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.pipeline_config"):
        raise
    import pipeline_config
try:
    import scripts.fastq_inputs as fastq_inputs
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.fastq_inputs"):
        raise
    import fastq_inputs
try:
    import scripts.gex_alignment as gex_alignment
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_alignment"):
        raise
    import gex_alignment
try:
    import scripts.barcode_layout as barcode_layout
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_layout"):
        raise
    import barcode_layout


ARM = "gex"
SCRIPT_DIR = Path(__file__).resolve().parent
HOOK_PATH = SCRIPT_DIR / "gex_grna_preprocess_hook.py"
INPUT_IDENTITY_NAME = "step1a_input_identity.json"
FILTER_MANIFEST_NAME = "rejected_pairs.complete.json"
SORTED_BAM = "barcode_headAligned_sorted.bam"
MIGRATION_GUIDE = "docs/MIGRATING_TO_V3.md"

EXIT_OK = 0
EXIT_STAGE_FAILED = 1
EXIT_USAGE = 2

# The environment contract of scripts/gex_grna_preprocess_hook.py (and the
# checks of gex_preprocess.check_decontamination_environment).
DECONTAMINATION_VARIABLES = (
    "CSM_GEX_DECONTAM_CONFIG",
    "CSM_GEX_DECONTAM_LIBRARY",
    "CSM_GEX_DECONTAM_OUTPUT_DIR",
    "CSM_GEX_DECONTAM_HOOK",
    "CSM_GEX_DECONTAM_RUN_ID",
    "CSM_GEX_DECONTAM_INPUT_MANIFEST",
)
# Read only by the retired split-pipe patch; removed so it cannot leak.
RETIRED_VARIABLES = ("CSM_PRESERVE_HARMONIZED_BAM",)

# Options of the Parse wrapper route (submit_step1a_gex_array.sh before v3,
# the retired Parse wrapper scripts and gex_alignment.py's legacy STAR policy files).
RETIRED_OPTIONS = (
    "--write-star-policy", "--write-star-parameters", "--write-star-combined-policy",
    "--validate-star-policies", "--validate-star-policy", "--parfile", "--kit",
    "--chemistry", "--sample", "--mode", "--one_step", "--kit_score_skip",
    "--save_anndata", "--genome_dir", "--fq1", "--fq2", "--output_dir", "--nthreads",
)
RETIRED_PREFIXES = ("--wrapper_", "--write-star-", "--validate-star-")


class Step1aError(RuntimeError):
    """A stage of Step 1a failed; the message names the stage and the cause."""


class UsageError(ValueError):
    """Invalid arguments or config; exit status 2."""


# --------------------------------------------------------------------------
# Arguments
# --------------------------------------------------------------------------


def retired_option(argv):
    """The first retired Parse-wrapper option in ``argv``, or None."""
    for argument in argv:
        if not argument.startswith("--"):
            continue
        name = argument.split("=", 1)[0]
        if name in RETIRED_OPTIONS or name.startswith(RETIRED_PREFIXES):
            return name
    return None


def parse_arguments(argv):
    retired = retired_option(argv)
    if retired is not None:
        raise UsageError(
            f"option {retired} belonged to the Parse split-pipe wrapper route and is not "
            "accepted by the native Step 1a: the STAR policy, parameter and kit files are "
            "no longer written, and kit, chemistry, samples and FASTQs come from the config "
            f"(barcode_layout / libraries[]). See {MIGRATION_GUIDE}")
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", required=True, help="pipeline config YAML")
    which = parser.add_mutually_exclusive_group(required=True)
    which.add_argument("--library", help="libraries[].sublibrary_name")
    which.add_argument("--task-index", type=int,
                       help="1-based position in libraries[] (the array task id)")
    parser.add_argument("--threads", type=int, default=None,
                        help="worker processes and STAR/samtools threads (default: NSLOTS, else 1)")
    parser.add_argument("--force-preprocess", action="store_true",
                        help="recompute preprocessing even when preprocess.complete.json matches")
    try:
        arguments = parser.parse_args(argv)
    except SystemExit as stop:
        if stop.code in (0, None):
            raise
        raise UsageError("invalid command line (see the usage above)") from None
    if arguments.threads is None:
        slots = os.environ.get("NSLOTS", "1")
        if not slots.isdigit():
            raise UsageError(f"environment variable NSLOTS is {slots!r}; pass --threads N")
        arguments.threads = int(slots)
    if arguments.threads < 1:
        raise UsageError(f"--threads must be a positive integer; got {arguments.threads}")
    return arguments


def resolve_library(cfg, library, task_index):
    """The library named by ``--library`` or by the 1-based ``--task-index``."""
    names = pipeline_config.library_names(cfg)
    if library is not None:
        if library not in names:
            raise UsageError(
                f"library {library!r} is not in config key libraries "
                f"(sublibrary_name values: {', '.join(names)})")
        return library
    if not 1 <= task_index <= len(names):
        raise UsageError(
            f"--task-index {task_index} is outside config key libraries "
            f"({len(names)} entries; the array range must be 1-{len(names)})")
    return names[task_index - 1]


# --------------------------------------------------------------------------
# Stages (module-level so tests can replace the heavy ones)
# --------------------------------------------------------------------------


def load_config(config_path):
    """Load and validate the config; reject the sandbox route; resolve the backend."""
    try:
        cfg = pipeline_config.load_config(config_path)
    except FileNotFoundError:
        raise UsageError(f"config file not found: {config_path}") from None
    decontamination = cfg.get("gex_decontamination") or {}
    if not isinstance(decontamination, dict):
        raise UsageError("config key gex_decontamination must be a mapping")
    existing = decontamination.get("existing_alignment") or {}
    if isinstance(existing, dict) and existing.get("enabled", False):
        raise UsageError(
            "config key gex_decontamination.existing_alignment.enabled is true: the "
            "existing-alignment sandbox route needs a Parse-made source alignment and the "
            "v2.1 checkout; the native Step 1a runs only the fresh route. Set it to false "
            f"(see {MIGRATION_GUIDE})")
    try:
        options = gex_alignment.backend_options(cfg)
    except ValueError as error:
        raise UsageError(str(error)) from None
    return cfg, options


def resolve_inputs(cfg, config_path, library):
    """Config-load FASTQ checks for every library, then this library's GEX pairs."""
    try:
        fastq_inputs.check_fastq_inputs(cfg, config_path=str(config_path))
        pairs = fastq_inputs.resolve_fastq_pairs(cfg, library, ARM, config_path=str(config_path))
    except fastq_inputs.FastqInputError as error:
        raise UsageError(str(error)) from None
    if not pairs:
        raise UsageError(
            f"library {library}: no GEX FASTQ pairs (libraries[].gex_prefix or "
            "libraries[].gex_fastqs)")
    return pairs


def check_cell_bound(cfg, config_path, library):
    """Stop before any work when the cell call would have no bound (B2C section 3.2).

    Calls ``gex_run_context.check_cell_bound``, the rule the run context
    applies again at the STAR stage and at counting; its config errors are
    usage errors here (exit status 2).
    """
    try:
        import scripts.gex_run_context as gex_run_context
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.gex_run_context"):
            raise
        import gex_run_context
    try:
        source = gex_run_context.check_cell_bound(cfg, config_path, library,
                                                  log_prefix="[run_gex_step1a]")
    except pipeline_config.ConfigError as error:
        raise UsageError(str(error)) from None
    threshold = pipeline_config.cell_calling_options(cfg)["cell_umi_threshold"]
    if source == gex_run_context.gex_cell_calling.BOUND_SOURCE_NONE and threshold is not None:
        # A fixed threshold calls cells without a bound, but the pairing checks
        # (A8b at Step 2, B4 at Step 5) need one: B4 is then insufficient.
        print(f"[run_gex_step1a] WARNING: library {library}: cell_calling.cell_umi_threshold is fixed "
              f"({threshold}) and no cell bound is declared (an expected, maximum or loaded cell number "
              "in cell_calling, or libraries[].loaded_cells); the pairing check at Step 5 (B4) will then "
              "stop unless libraries[].loaded_cells is declared (or auto_detect.allow_small_input is "
              "true)", flush=True)
    return source


def check_guide_layout_config(cfg):
    """Guide-layout checks that need no reads (A10, nested-reference and tolerance-key
    warnings; ``guide_layout.validate_config``), before any work starts.

    Warnings are printed; an A10 error stops (exit status 2) unless
    ``auto_detect.on_mismatch: warn``, which prints it as a warning. Skipped
    when no library has guide reads (no ``libraries[].grna_prefix`` /
    ``grna_fastqs`` and Step 1c off), when the config has no guide layout, or
    when its reference is not readable (Step 2 then reports it).
    """
    entries = [entry for entry in (cfg.get("libraries") or []) if isinstance(entry, dict)]
    step1c = ((cfg.get("gex_decontamination") or {}).get("step1c") or {})
    if not any(entry.get("grna_prefix") or entry.get("grna_fastqs") for entry in entries) and not (
            isinstance(step1c, dict) and step1c.get("enabled", False)):
        return None
    try:
        import scripts.guide_layout as guide_layout
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.guide_layout"):
            raise
        import guide_layout
    result = guide_layout.validate_config(cfg)
    on_mismatch = pipeline_config.auto_detect_options(cfg)["on_mismatch"]
    if guide_layout.print_config_validation(result, prefix="[run_gex_step1a]", on_mismatch=on_mismatch):
        raise UsageError(guide_layout.config_validation_error(result))
    return result


def check_settings_binding(cfg, config_path, library, options, process):
    """Compare the settings identity with the counting markers, read-only.

    A sealed ``process/{backend}.complete.json`` or a ``{backend}.pending.json``
    under other settings refuses the run: those products belong to the other
    settings. ``gex_counting.settings.json`` is written by
    ``gex_runtime.run_counting`` when counting starts; one that differs from the
    current settings and has neither marker beside it binds no counts (a run
    that stopped before counting, or a run of an earlier driver that wrote it
    before preprocessing), so it is removed here, as counting would otherwise
    refuse the corrected run after hours of preprocessing and alignment.
    Nothing is written.
    """
    process = Path(process)
    identity = gex_alignment.settings_identity(cfg, config_path, library)
    markers = [process / gex_alignment.completion_name(options),
               process / f'{options["backend"]}.pending.json']
    for path in markers:
        if path.is_file() and _settings_sha(path) != identity:
            raise UsageError(
                f"GEX counting settings changed since {path} was written (gex_alignment, "
                "gex_decontamination, barcode_layout, barcode_decoding.gex, cell_calling, "
                "libraries[].loaded_cells, libraries[].excluded_round1_wells or the "
                "reference): its counts belong to the other settings. Choose a separate "
                "paths.output_dir, or restore the settings it was made with")
    binding = process / "gex_counting.settings.json"
    if binding.is_file() and _settings_sha(binding) != identity:
        if any(path.exists() for path in markers):
            raise UsageError(
                f"{binding} names other settings than {markers[0].name}/{markers[1].name}; "
                "choose a separate paths.output_dir")
        print(f"[run_gex_step1a] {binding} names earlier settings but no counting product "
              "is bound to it (no completion or pending marker); removing it", flush=True)
        binding.unlink()
    return identity


def _settings_sha(path):
    try:
        return json.loads(Path(path).read_text()).get("settings_sha256")
    except (OSError, ValueError, AttributeError) as error:
        raise UsageError(f"{path} is not a readable settings record ({error}); "
                         "choose a separate paths.output_dir") from None


def check_output(cfg, config_path, library, options):
    """Refuse a Parse-made or foreign output directory before any work starts."""
    out_dir = gex_alignment.library_output_dir(cfg, config_path, library)
    process = out_dir / "process"
    if (process / barcode_layout.LEGACY_RUN_DEFINITION_NAME).exists():
        raise UsageError(
            f"{process} holds a Parse-made run ({barcode_layout.LEGACY_RUN_DEFINITION_NAME}); "
            "legacy output directories are not resumable by the native Step 1a. Set "
            f"paths.output_dir to a new directory (see {MIGRATION_GUIDE})")
    check_cell_bound(cfg, config_path, library)
    check_guide_layout_config(cfg)
    gex_alignment.check_output_backend(options, process)
    check_settings_binding(cfg, config_path, library, options, process)
    if options["backend"] == "kallisto":
        reference = gex_alignment.resolve_path(options["reference_dir"], config_path)
        gex_alignment.load_reference(reference, verify=False)
        gex_alignment.tool_executable(options["executable"], config_path)
    return out_dir


def decontamination_enabled(cfg):
    block = cfg.get("gex_decontamination") or {}
    return bool(block.get("enabled", False))


def filter_directory(cfg, config_path, library):
    """``<paths.output_dir>/gex_grna_filter/<library>`` (as ``gex_alignment`` resolves it)."""
    root = gex_alignment.resolve_path(cfg["paths"]["output_dir"], config_path)
    return root / "gex_grna_filter" / library


def run_id():
    """Hook run id: scheduler job and task plus the start time (worker parts only)."""
    return (f"{os.environ.get('JOB_ID') or 'local'}.{os.environ.get('SGE_TASK_ID') or '1'}."
            f"{int(time.time())}")


def write_input_identity(cfg, library, pairs, path):
    """Write the ordered FASTQ identity (schema of write_fastq_input_identity.py)."""
    payload = fastq_inputs.input_identity(
        library, pairs, ordering=fastq_inputs.fastq_ordering(cfg, library, ARM))
    gex_alignment.atomic_json(path, payload)
    return payload


def set_decontamination_environment(cfg, config_path, library, pairs, environ=None):
    """Set (or clear) the ``CSM_GEX_DECONTAM_*`` contract; return the identity path or None."""
    environ = os.environ if environ is None else environ
    for name in DECONTAMINATION_VARIABLES + RETIRED_VARIABLES:
        environ.pop(name, None)
    if not decontamination_enabled(cfg):
        return None
    directory = filter_directory(cfg, config_path, library)
    directory.mkdir(parents=True, exist_ok=True)
    identity = directory / INPUT_IDENTITY_NAME
    write_input_identity(cfg, library, pairs, identity)
    environ.update({
        "CSM_GEX_DECONTAM_CONFIG": str(config_path),
        "CSM_GEX_DECONTAM_LIBRARY": library,
        "CSM_GEX_DECONTAM_OUTPUT_DIR": str(directory),
        "CSM_GEX_DECONTAM_HOOK": str(HOOK_PATH),
        "CSM_GEX_DECONTAM_RUN_ID": run_id(),
        "CSM_GEX_DECONTAM_INPUT_MANIFEST": str(identity),
    })
    return identity


def run_preprocess_stage(cfg, config_path, library, out_dir, threads, force):
    """Native preprocess (the layout-detection gate runs inside it)."""
    try:
        import scripts.gex_preprocess as gex_preprocess
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.gex_preprocess"):
            raise
        import gex_preprocess
    return gex_preprocess.run_preprocess(
        cfg, str(config_path), library, out_dir,
        settings_identity=gex_alignment.settings_identity(cfg, config_path, library),
        genome_dir=os.fspath(gex_alignment.genome_dir(cfg, config_path)),
        reference_identity=gex_alignment.star_reference_identity(cfg, config_path),
        workers=threads,
        reuse=not force,
        quiet=False,
    )


def run_star_stage(cfg, config_path, library, threads):
    """STAR, name sort and checks B5/B6 (``gex_star.run_alignment``)."""
    try:
        import scripts.gex_star as gex_star
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.gex_star"):
            raise
        import gex_star
    return gex_star.run_alignment(cfg, config_path, library, threads)


def run_counting_stage(cfg, config_path, library, threads, backend):
    """Count, call cells and seal through ``gex_runtime.run_counting``."""
    try:
        import scripts.gex_runtime as gex_runtime
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.gex_runtime"):
            raise
        import gex_runtime
    if backend == "star":
        try:
            import scripts.run_star_fractional as counter
        except ModuleNotFoundError as error:
            if error.name not in ("scripts", "scripts.run_star_fractional"):
                raise
            import run_star_fractional as counter
    else:
        try:
            import scripts.run_kallisto_gex as counter
        except ModuleNotFoundError as error:
            if error.name not in ("scripts", "scripts.run_kallisto_gex"):
                raise
            import run_kallisto_gex as counter
    return gex_runtime.run_counting(cfg, config_path, library, threads, counter.run_counting)


def register_fresh_stage(cfg, config_path, library, out_dir):
    """Record the fresh, pre-STAR-filtered BAM (``process/csm_harmonized_bam.complete.json``)."""
    try:
        import scripts.gex_grna_bam_filter as gex_grna_bam_filter
    except ModuleNotFoundError as error:
        if error.name not in ("scripts", "scripts.gex_grna_bam_filter"):
            raise
        import gex_grna_bam_filter
    payload, path = gex_grna_bam_filter.register_fresh_harmonized_bam(
        Path(out_dir) / "process" / SORTED_BAM, out_dir,
        filter_directory(cfg, config_path, library) / FILTER_MANIFEST_NAME, library=library)
    return path


def validate_stage(cfg, config_path, library):
    """The completion contract of ``gex_alignment`` (no re-hash of large files)."""
    return gex_alignment.validate_completion(cfg, config_path, library, verify_outputs=False)


# --------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------


def _stage(name, function, *args):
    print(f"[run_gex_step1a] stage {name}: start", flush=True)
    started = time.perf_counter()
    try:
        result = function(*args)
    except UsageError:
        raise
    except Exception as error:  # every stage failure ends the run non-zero
        if not isinstance(error, (ValueError, RuntimeError, OSError, LookupError)):
            traceback.print_exc()
        raise Step1aError(f"stage {name} failed: {error}") from error
    print(f"[run_gex_step1a] stage {name}: done in {time.perf_counter() - started:.1f} s",
          flush=True)
    return result


def run(arguments):
    """Run every stage for one library; return the list of stage names run."""
    config_path = Path(arguments.config).expanduser().resolve()
    cfg, options = load_config(config_path)
    library = resolve_library(cfg, arguments.library, arguments.task_index)
    backend = options["backend"]
    print(f"[run_gex_step1a] library {library}: backend {backend}, gene assignment "
          f"{options['gene_assignment']}, UMI correction {options['umi_correction']}, "
          f"{arguments.threads} threads", flush=True)
    stages = []

    def stage(name, function, *args):
        stages.append(name)
        return _stage(name, function, *args)

    pairs = resolve_inputs(cfg, config_path, library)
    stages.append("inputs")
    out_dir = stage("check_output", check_output, cfg, config_path, library, options)
    stage("decontamination_environment", set_decontamination_environment,
          cfg, config_path, library, pairs)
    stage("preprocess", run_preprocess_stage, cfg, config_path, library, out_dir,
          arguments.threads, arguments.force_preprocess)
    if backend == "star":
        stage("star_alignment", run_star_stage, cfg, config_path, library, arguments.threads)
    stage("counting", run_counting_stage, cfg, config_path, library, arguments.threads, backend)
    if backend == "star" and decontamination_enabled(cfg):
        stage("register_fresh_bam", register_fresh_stage, cfg, config_path, library, out_dir)
    stage("validate_completion", validate_stage, cfg, config_path, library)
    print(f"[run_gex_step1a] Step 1a complete for {library}: {out_dir}", flush=True)
    return stages


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    try:
        arguments = parse_arguments(argv)
        run(arguments)
    except (UsageError, pipeline_config.ConfigError) as error:
        print(f"[run_gex_step1a] ERROR: {error}", file=sys.stderr)
        return EXIT_USAGE
    except Step1aError as error:
        print(f"[run_gex_step1a] ERROR: {error}", file=sys.stderr)
        return EXIT_STAGE_FAILED
    return EXIT_OK


if __name__ == "__main__":
    sys.exit(main())
