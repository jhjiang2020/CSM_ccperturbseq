"""Backend configuration, settings identity and completion contracts of GEX Step 1.

Native outputs (DESIGN.md sections 7.7 and 10.1 of the native GEX arm): every
route -- STAR unique, STAR fractional and kallisto -- seals
`process/{backend}.complete.json`; its provenance carries `gene_assignment`,
`umi_correction` and `max_multimaps`, which `check_output_backend` compares
with the config. The settings identity of a library
(`settings_identity(config, config_path, library)`) hashes the normalised
`gex_alignment` and `gex_decontamination` blocks, the library's layout
identity, the resolved `barcode_decoding.gex` profile, the cell-calling
options, the reference identity and the pipeline schema version.

Legacy outputs (a library `process/` directory with `run_proc_def.json` and no
`run_definition.json`) stay readable: they are validated with the v2 rules,
frozen verbatim below as the `legacy_*` functions and selected by vintage
(`barcode_layout.process_vintage`). Legacy directories are not resumable for
Step 1a/1b. Importing this module requires no vendor code.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
import os
import shutil
from pathlib import Path

import yaml

try:
    import scripts.barcode_layout as barcode_layout
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.barcode_layout"):
        raise
    import barcode_layout
try:
    import scripts.pipeline_config as pipeline_config
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.pipeline_config"):
        raise
    import pipeline_config
try:
    import scripts.gex_reference as gex_reference
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_reference"):
        raise
    import gex_reference


SCHEMA = 1
# Version of the native pipeline's output schema; part of the settings identity.
PIPELINE_SCHEMA_VERSION = 3
# gex_alignment keys that never enter the settings identity (thread counts).
RESOURCE_KEYS = ("count_threads",)
# gex_decontamination sections that only change guide-arm outputs. They are
# left out of the native identity, so a guide-only restart stays compatible.
GUIDE_ONLY_DECONTAMINATION_KEYS = ("step1c", "combine_with_grna_arm")
# The sandbox route is rejected for the native arm (DESIGN.md section 7.8).
NOT_HASHED_DECONTAMINATION_KEYS = GUIDE_ONLY_DECONTAMINATION_KEYS + ("existing_alignment",)
PREPROCESSING_FILES = (barcode_layout.BARCODE_DATA_NAME, barcode_layout.RUN_DEFINITION_NAME)
NATIVE = "native"
LEGACY = "legacy"


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_sha256(payload):
    """SHA-256 of the canonical JSON text of ``payload`` (sorted keys, no spaces)."""
    text = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def atomic_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f".{os.getpid()}.tmp")
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def backend_options(config):
    section = config.get("gex_alignment", {}) or {}
    if not isinstance(section, dict):
        raise ValueError("gex_alignment must be a mapping")
    backend = section.get("backend", "star")
    if backend not in ("star", "kallisto"):
        raise ValueError("gex_alignment.backend must be star or kallisto")
    correction = section.get("umi_correction", "parse")
    if correction not in ("parse", "directional", "none"):
        raise ValueError("gex_alignment.umi_correction must be parse, directional, or none")
    options = (section.get("kallisto", {}) or {}) if backend == "kallisto" else {}
    if not isinstance(options, dict):
        raise ValueError("gex_alignment.kallisto must be a mapping")
    # Common policies live above the backend-specific tool settings. Accept old
    # kallisto configs, but refuse contradictory policies rather than guessing.
    def policy(key, default):
        if key in section and key in options and section[key] != options[key]:
            raise ValueError(f"Conflicting gex_alignment.{key} and kallisto.{key}")
        return section.get(key, options.get(key, default))

    level = policy("output_level", "gene")
    assignment = policy("gene_assignment", "unique")
    transcript_assignment = policy("transcript_assignment", "fractional")
    if level not in ("gene", "transcript", "both"):
        raise ValueError("gex_alignment.output_level must be gene, transcript, or both")
    if assignment not in ("unique", "fractional"):
        raise ValueError("gex_alignment.gene_assignment must be unique or fractional")
    if transcript_assignment not in ("unique", "fractional"):
        raise ValueError("gex_alignment.transcript_assignment must be unique or fractional")
    count_threads = policy("count_threads", 0)
    if isinstance(count_threads, bool) or not isinstance(count_threads, int) or count_threads < 0:
        raise ValueError("gex_alignment.count_threads must be a nonnegative integer")
    common = {"backend": backend, "umi_correction": correction,
              "output_level": level, "gene_assignment": assignment,
              "transcript_assignment": transcript_assignment, "count_threads": count_threads}
    if backend == "star":
        if level != "gene":
            raise ValueError("STAR supports gene output only; use kallisto for transcript/both")
        star = section.get("star", {}) or {}
        if not isinstance(star, dict):
            raise ValueError("gex_alignment.star must be a mapping")
        maximum = star.get("max_multimaps", 3)
        if isinstance(maximum, bool) or not isinstance(maximum, int) or maximum < 1:
            raise ValueError("star.max_multimaps must be a positive integer")
        return dict(common, max_multimaps=maximum, cell_umi_threshold=None)
    if not options.get("reference_dir"):
        raise ValueError("kallisto.reference_dir is required")
    strand = options.get("strand", "forward")
    if strand not in ("forward", "reverse", "unstranded"):
        raise ValueError("kallisto.strand must be forward, reverse, or unstranded")
    if config.get("gex_decontamination", {}).get("existing_alignment", {}).get("enabled", False):
        raise ValueError("kallisto cannot reuse an existing STAR/BAM alignment; use a separate output_dir")
    threshold = options.get("cell_umi_threshold")
    if threshold is not None and (isinstance(threshold, bool) or not isinstance(threshold, (int, float)) or not math.isfinite(threshold) or threshold <= 0):
        raise ValueError("kallisto.cell_umi_threshold must be positive or null (Parse automatic calling)")
    return {
        **common, "reference_dir": str(options["reference_dir"]),
        "executable": str(options.get("executable", "kallisto")),
        "output_level": level, "gene_assignment": assignment,
        "transcript_assignment": transcript_assignment, "strand": strand,
        "cell_umi_threshold": threshold, "count_threads": count_threads,
        "max_genes_per_molecule": pipeline_config.kallisto_gene_cap(config),
    }


def gene_cap(options):
    """The gene cap in force: ``max_genes_per_molecule`` on the kallisto fractional route, else 0 (off).

    STAR routes and kallisto ``gene_assignment: unique`` are never capped
    (DESIGN.md D22, ruling of 2026-12-26, item 4).
    """
    if options.get("backend", "kallisto") != "kallisto" or options.get("gene_assignment") != "fractional":
        return 0
    return int(options.get("max_genes_per_molecule") or 0)


def uses_shared_counter(options):
    """Legacy (v2) dispatch: True when Step 1a used the shared counter.

    Native outputs use the shared counter on every route; this predicate only
    selects the legacy validators of a v2 output directory.
    """
    return options["backend"] == "kallisto" or options.get("gene_assignment") == "fractional"


def completion_name(options):
    return "kallisto.complete.json" if options["backend"] == "kallisto" else "star.complete.json"


def resolve_path(value, config_path):
    path = Path(value).expanduser()
    return path if path.is_absolute() else Path(config_path).resolve().parent / path


def tool_executable(value, config_path):
    candidate = str(resolve_path(value, config_path)) if "/" in value else value
    resolved = shutil.which(candidate)
    if resolved is None:
        raise FileNotFoundError(f"Kallisto executable is unavailable: {candidate}")
    return resolved


def library_output_dir(config, config_path, library):
    root = resolve_path(config["paths"]["output_dir"], config_path)
    existing = (config.get("gex_decontamination") or {}).get("existing_alignment") or {}
    if existing.get("enabled", False):
        template = existing.get("sandbox_output_dir_template", "{output_dir}/gex_{library}_v1_4")
        return resolve_path(template.format(output_dir=root, library=library), config_path)
    return root / f"gex_{library}"


def genome_dir(config, config_path):
    """``paths.genome_dir`` resolved against the config file's folder."""
    value = (config.get("paths") or {}).get("genome_dir")
    if not value:
        raise ValueError(
            "config key paths.genome_dir is required: it names the GEX reference "
            "directory (gene_info.json, all_genes.csv and the STAR index)")
    return resolve_path(value, config_path)


def star_reference_identity(config, config_path):
    """Identity of the GEX reference tables (``gex_reference.reference_identity``)."""
    return gex_reference.reference_identity(genome_dir(config, config_path))


def load_reference(directory, verify=True):
    directory = Path(directory)
    manifest_path = directory / "reference.json"
    manifest = json.loads(manifest_path.read_text())
    if manifest.get("schema_version") != SCHEMA or manifest.get("complete") is not True:
        raise ValueError("Incomplete or unsupported kallisto reference manifest")
    required = {"index.idx", "t2g.txt", "features.tsv"}
    artifacts = manifest.get("artifacts", {})
    if not required <= set(artifacts):
        raise ValueError("Kallisto reference lacks required artifacts")
    for name, digest in artifacts.items():
        path = directory / name
        if path.parent != directory or not path.is_file():
            raise ValueError(f"Missing/invalid kallisto reference artifact: {name}")
        if verify and sha256_file(path) != digest:
            raise ValueError(f"Kallisto reference checksum mismatch: {name}")
    return manifest


# --------------------------------------------------------------------------
# Native settings identity (DESIGN.md section 7.7)
# --------------------------------------------------------------------------


def _normalised_alignment(config):
    options = backend_options(config)
    # Thread counts never enter; the cell threshold is hashed with cell_calling.
    normalised = {key: value for key, value in options.items()
                  if key not in RESOURCE_KEYS + ("cell_umi_threshold", "max_genes_per_molecule")}
    # The gene cap enters only while it is in force (kallisto fractional, not off),
    # so an uncapped run keeps the identity it had before the cap existed.
    cap = gene_cap(options)
    if cap:
        normalised["max_genes_per_molecule"] = cap
    return normalised


def _normalised_decontamination(config):
    block = copy.deepcopy(config.get("gex_decontamination") or {})
    if not isinstance(block, dict):
        raise ValueError("config key gex_decontamination must be a mapping")
    for key in NOT_HASHED_DECONTAMINATION_KEYS:
        block.pop(key, None)
    return block


def _cell_calling_identity(config, library):
    options = dict(pipeline_config.cell_calling_options(config))
    # Only this library's loaded cells change its call.
    options.pop("loaded_cells_per_sublibrary", None)
    options["loaded_cells"] = pipeline_config.loaded_cells(config, library)
    return options


def settings_payload(config, config_path, library):
    """The mapping whose canonical hash is the native settings identity."""
    options = backend_options(config)
    reference = {"gex": star_reference_identity(config, config_path)}
    if options["backend"] == "kallisto":
        reference["kallisto"] = sha256_file(
            resolve_path(options["reference_dir"], config_path) / "reference.json")
    layout = barcode_layout.load_layout(config, config_path, library, quiet=True)
    return {
        "pipeline_schema_version": PIPELINE_SCHEMA_VERSION,
        "gex_alignment": _normalised_alignment(config),
        "gex_decontamination": _normalised_decontamination(config),
        "layout_identity": layout.layout_identity,
        "barcode_decoding_gex": pipeline_config.decoder_profile(config, "gex").to_dict(),
        "cell_calling": _cell_calling_identity(config, library),
        "reference_identity": reference,
    }


def settings_identity(config, config_path=None, library=None):
    """Native settings identity of ``library`` (DESIGN.md section 7.7).

    SHA-256 of the canonical JSON of ``settings_payload``. Thread and memory
    keys, ``gex_output``, ``barcode_decoding.grna``, ``auto_detect`` and the
    guide-only decontamination sections never enter.

    Called with the config alone (no ``library``) it returns the legacy
    four-section hash of v2 outputs (``legacy_settings_identity``), so v2
    callers keep working while they are ported.
    """
    if library is None:
        return legacy_settings_identity(config)
    return canonical_sha256(settings_payload(config, config_path, library))


def guide_restart_compatible(saved_hash, config, config_path=None, library=None):
    """True when ``saved_hash`` differs from the current config only in gRNA-only keys.

    Native identities leave every gRNA-only key out, so equality decides. With
    no ``library`` the legacy rule of v2 outputs applies.
    """
    if library is None:
        return legacy_guide_restart_compatible(saved_hash, config)
    return saved_hash == settings_identity(config, config_path, library)


def check_counting_settings(config, config_path, library, process):
    """Bind a native counting run to its settings before anything is overwritten."""
    options = backend_options(config)
    process = Path(process)
    identity = settings_identity(config, config_path, library)
    paths = [process / "gex_counting.settings.json", process / completion_name(options),
             process / f'{options["backend"]}.pending.json']
    for path in paths:
        if path.is_file() and json.loads(path.read_text()).get("settings_sha256") != identity:
            raise ValueError(
                f"GEX counting settings changed since {path.name} was written (gex_alignment, "
                "gex_decontamination, barcode_layout, barcode_decoding.gex, cell_calling or "
                "the reference); choose a separate paths.output_dir")
    atomic_json(paths[0], {"schema_version": SCHEMA, "settings_sha256": identity})
    return identity


def check_output_backend(options, process):
    """Refuse an output directory made by another backend or counting policy.

    STAR refuses kallisto products and kallisto refuses STAR BAMs. A sealed
    completion must carry the configured ``gene_assignment``, ``umi_correction``
    and (STAR) ``max_multimaps`` in its provenance.
    """
    process = Path(process)
    if options["backend"] == "star" and any((process / name).exists() for name in
            ("kallisto.complete.json", "kallisto.pending.json", "kallisto")):
        raise ValueError("Output contains kallisto products; choose a separate STAR output_dir")
    if options["backend"] == "kallisto":
        if any(process.glob("barcode_headAligned*.bam")) or (process / "star.complete.json").exists():
            raise ValueError("Output contains STAR BAMs; choose a separate kallisto output_dir")
        if (process / "aw_uf_count_matrix.mtx").exists() and not (process / "kallisto").exists():
            raise ValueError("Output contains prior GEX counts; choose a separate kallisto output_dir")
    marker = process / completion_name(options)
    if not marker.is_file():
        return
    provenance = json.loads(marker.read_text()).get("provenance", {})
    if provenance.get("gene_assignment") != options["gene_assignment"]:
        raise ValueError("Output contains another gene assignment policy "
                         "(gex_alignment.gene_assignment); choose a separate output_dir")
    if provenance.get("umi_correction") != options["umi_correction"]:
        raise ValueError("Output contains another UMI correction policy "
                         "(gex_alignment.umi_correction); choose a separate output_dir")
    if options["backend"] == "star" and provenance.get("max_multimaps") != options["max_multimaps"]:
        raise ValueError("STAR mapping limit changed (gex_alignment.star.max_multimaps); "
                         "choose a separate output_dir")


# --------------------------------------------------------------------------
# Vintage (DESIGN.md section 10.1)
# --------------------------------------------------------------------------


def library_vintage(config, config_path, library):
    """``native`` or ``legacy`` for one library's Step 1a directory."""
    return barcode_layout.process_vintage(library_output_dir(config, config_path, library) / "process")


def output_vintage(config, config_path):
    """The one vintage of every configured library; mixing is an error."""
    vintages = {entry["sublibrary_name"]: library_vintage(config, config_path, entry["sublibrary_name"])
                for entry in config["libraries"]}
    found = sorted(set(vintages.values()))
    if len(found) != 1:
        detail = ", ".join(f"{name}: {vintage}" for name, vintage in vintages.items())
        raise ValueError(
            f"paths.output_dir mixes legacy (Parse-made) and native GEX libraries ({detail}); "
            "native runs need a new output directory (docs/MIGRATING_TO_V3.md)")
    return found[0]


# --------------------------------------------------------------------------
# Native validators
# --------------------------------------------------------------------------


def _check_artifacts(root, artifacts, verify_outputs, label):
    if not artifacts:
        raise ValueError(f"Empty {label} artifact set")
    for relative, digest in artifacts.items():
        path = Path(root) / relative
        if Path(relative).is_absolute() or ".." in Path(relative).parts or not path.is_file():
            raise ValueError(f"Missing {label} artifact: {relative}")
        if verify_outputs and sha256_file(path) != digest:
            raise ValueError(f"Changed {label} artifact: {relative}")


def check_run_definition_genome(config, config_path, process):
    """``paths.genome_dir`` must be the genome Step 1a preprocessing recorded."""
    definition = barcode_layout.read_run_definition(process)
    used = definition.get("genome", {}).get("genome_dir")
    configured = genome_dir(config, config_path)
    if not used or Path(used).expanduser().resolve() != configured.resolve():
        raise ValueError(
            f"GEX genome configuration differs from Step 1a preprocessing: paths.genome_dir is "
            f"{configured}, {Path(process) / barcode_layout.RUN_DEFINITION_NAME} records {used!r}")
    return definition


def validate_completion(config, config_path, library, *, verify_outputs=True, verify_reference=True):
    """Validate one library's sealed Step 1a outputs; legacy directories use the v2 rules."""
    process = library_output_dir(config, config_path, library) / "process"
    if barcode_layout.process_vintage(process) == LEGACY:
        return legacy_validate_completion(config, config_path, library, verify_outputs=verify_outputs,
                                          verify_reference=verify_reference)
    options = backend_options(config)
    path = process / completion_name(options)
    if not path.is_file():
        raise ValueError(f"Missing GEX Step 1a completion {path}; rerun Step 1a for {library}")
    payload = json.loads(path.read_text())
    if payload.get("schema_version") != SCHEMA or payload.get("complete") is not True:
        raise ValueError("Incomplete GEX Step 1a")
    if payload.get("backend") != options["backend"]:
        raise ValueError("Backend mismatch in GEX completion manifest (gex_alignment.backend)")
    if payload.get("library") != library:
        raise ValueError(f"GEX completion {path} belongs to library {payload.get('library')!r}")
    if not guide_restart_compatible(payload.get("settings_sha256"), config, config_path, library):
        raise ValueError(
            f"Stale GEX library/configuration for {library}: the settings identity differs from "
            f"{path.name}; only gRNA-only keys may change after Step 1a. Rerun Step 1a in a new "
            "paths.output_dir")
    provenance = payload.get("provenance", {})
    for key in ("gene_assignment", "umi_correction"):
        if provenance.get(key) != options[key]:
            raise ValueError(f"gex_alignment.{key} differs from the Step 1a provenance of {library}")
    if options["backend"] == "star" and provenance.get("max_multimaps") != options["max_multimaps"]:
        raise ValueError(f"gex_alignment.star.max_multimaps differs from the Step 1a provenance of {library}")
    if star_reference_identity(config, config_path) != payload.get("reference_sha256"):
        raise ValueError("Stale GEX reference (paths.genome_dir); rerun Step 1a")
    if options["backend"] == "kallisto":
        reference = resolve_path(options["reference_dir"], config_path)
        if sha256_file(reference / "reference.json") != payload.get("kallisto_reference_sha256"):
            raise ValueError("Stale kallisto reference (gex_alignment.kallisto.reference_dir); rerun Step 1a")
        load_reference(reference, verify=verify_outputs and verify_reference)
    else:
        if not payload.get("inputs"):
            raise ValueError("Missing STAR alignment provenance")
        for name, digest in payload["inputs"].items():
            if Path(name).name != name or (verify_outputs and sha256_file(process / name) != digest):
                raise ValueError(f"Changed STAR alignment input: {name}")
    preprocessing = payload.get("preprocessing", {})
    if set(preprocessing) != set(PREPROCESSING_FILES):
        raise ValueError(f"GEX completion {path} lacks the preprocessing hashes")
    for name, digest in preprocessing.items():
        if sha256_file(process / name) != digest:
            raise ValueError(f"Changed GEX preprocessing artifact: {name}")
    check_run_definition_genome(config, config_path, process)
    decontam = config.get("gex_decontamination", {}) or {}
    if decontam.get("enabled", False):
        root = resolve_path(config["paths"]["output_dir"], config_path)
        filter_path = root / "gex_grna_filter" / library / "rejected_pairs.complete.json"
        if sha256_file(filter_path) != payload.get("filter_manifest_sha256"):
            raise ValueError("Changed GEX decontamination evidence; rerun Step 1a")
    _check_artifacts(process.parent, payload.get("artifacts", {}), verify_outputs, "GEX output")
    return payload


def sublibrary_positions(config):
    """``[[position, sublibrary_name], ...]`` in config order (0-based positions)."""
    return [[index, name] for index, name in enumerate(pipeline_config.library_names(config))]


def validate_combined(config, config_path, *, verify_outputs=True):
    """Validate Step 1b; legacy output directories use the v2 rules.

    A legacy directory is dispatched by its backend, as Step 1a made it: the
    shared counter (kallisto, or STAR with fractional gene assignment) goes to
    ``legacy_validate_combined``; a Parse STAR-unique run to
    ``legacy_validate_star_combined_policy`` (``gex_combined/gex_umi_policy.json``,
    which returns None for Parse-default outputs without that file). Callers
    can therefore call this function for every output directory.
    """
    if output_vintage(config, config_path) == LEGACY:
        if not uses_shared_counter(backend_options(config)):
            return legacy_validate_star_combined_policy(config, config_path)
        return legacy_validate_combined(config, config_path, verify_outputs=verify_outputs)
    options = backend_options(config)
    root = resolve_path(config["paths"]["output_dir"], config_path)
    destination = root / "gex_combined"
    marker = destination / completion_name(options)
    if not marker.is_file():
        raise ValueError(f"Missing GEX Step 1b marker {marker}; rerun Step 1b")
    payload = json.loads(marker.read_text())
    if payload.get("schema_version") != SCHEMA or payload.get("complete") is not True or payload.get("backend") != options["backend"]:
        raise ValueError("Incomplete GEX Step 1b")
    if payload.get("sublibraries") != sublibrary_positions(config):
        raise ValueError(
            "The sublibrary order of libraries[] differs from the Step 1b marker "
            f"(recorded {payload.get('sublibraries')}); rerun Step 1b")
    output = pipeline_config.gex_output_options(config)
    if payload.get("gex_output_sha256") != canonical_sha256(output):
        raise ValueError("gex_output.gene_names changed since Step 1b; rerun Step 1b")
    expected = set(pipeline_config.library_names(config))
    if set(payload.get("sources", {})) != expected:
        raise ValueError("Combined GEX library set is stale")
    for name, digest in payload["sources"].items():
        path = library_output_dir(config, config_path, name) / "process" / completion_name(options)
        if sha256_file(path) != digest:
            raise ValueError(f"GEX Step 1a changed since combine: {name}")
        validate_completion(config, config_path, name, verify_outputs=False)
    _check_artifacts(destination, payload.get("artifacts", {}), verify_outputs, "combined GEX")
    return payload


def validate_star_combined_policy(config, config_path):
    """Step 5 entry point of v2 STAR-unique outputs; native outputs go to ``validate_combined``."""
    if output_vintage(config, config_path) == NATIVE:
        return validate_combined(config, config_path)
    return legacy_validate_star_combined_policy(config, config_path)


# --------------------------------------------------------------------------
# Legacy (v2) validators, frozen. Bodies are the pre-v3 functions verbatim,
# with their internal calls renamed to the legacy_* names.
# --------------------------------------------------------------------------


def legacy_settings_identity(config):
    # Include sample ordering, barcode settings, guide policy and reference path.
    # Path-independent output fields are omitted so a run can be relocated.
    keys = ("gex_alignment", "splitpipe", "libraries", "gex_decontamination")
    payload = {key: config.get(key) for key in keys}
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()


def legacy_guide_restart_compatible(saved_hash, config):
    """Prove that only guide-only enable switches changed in old full hashes.

    No GEX filter, alignment, counting, sample or barcode change is accepted.
    Existing manifests remain immutable; all artifact checks still run.
    """
    if saved_hash == legacy_settings_identity(config):
        return True
    import copy
    from itertools import product
    for first, second in product((False, True, None), repeat=2):
        candidate = copy.deepcopy(config)
        decontam = candidate.setdefault('gex_decontamination', {})
        for name, value in (('step1c', first), ('combine_with_grna_arm', second)):
            section = decontam.setdefault(name, {})
            if value is None:
                section.pop('enabled', None)
            else:
                section['enabled'] = value
        if legacy_settings_identity(candidate) == saved_hash:
            return True
    return False


def legacy_check_output_backend(options, process):
    process = Path(process)
    if options["backend"] == "star" and any((process / name).exists() for name in
            ("kallisto.complete.json", "kallisto.pending.json", "kallisto")):
        raise ValueError("Output contains kallisto products; choose a separate STAR output_dir")
    if options["backend"] == "star" and (process / "aw_uf_count_matrix.mtx").exists():
        shared = process / "star.complete.json"
        if (shared.exists() or (process / "star.pending.json").exists()) != uses_shared_counter(options):
            raise ValueError("Output contains another gene assignment policy; choose a separate output_dir")
        if shared.is_file():
            payload = json.loads(shared.read_text())
            provenance = payload.get("provenance", {})
            recorded = provenance.get("umi_correction")
            if recorded != options.get("umi_correction", "parse"):
                raise ValueError("Output contains another UMI correction policy; choose a separate output_dir")
            if provenance.get("max_multimaps") != options.get("max_multimaps", 3):
                raise ValueError("STAR mapping limit changed; choose a separate output_dir")
            return
        marker = process / "gex_umi_policy.json"
        policy = json.loads(marker.read_text()) if marker.is_file() else {}
        recorded = policy.get("umi_correction", "parse")
        if recorded != options.get("umi_correction", "parse"):
            raise ValueError("Output contains another UMI correction policy; choose a separate output_dir")
        if policy.get("max_multimaps", 3) != options.get("max_multimaps", 3):
            raise ValueError("STAR mapping limit changed; choose a separate output_dir")
    if options["backend"] == "kallisto":
        if any(process.glob("barcode_headAligned*.bam")):
            raise ValueError("Output contains STAR BAMs; choose a separate kallisto output_dir")
        if (process / "aw_uf_count_matrix.mtx").exists() and not (process / "kallisto").exists():
            raise ValueError("Output contains prior GEX counts; choose a separate kallisto output_dir")


def legacy_check_counting_settings(config, process):
    """Bind shared-counter runs before Parse can skip existing intermediates."""
    options = backend_options(config)
    if not uses_shared_counter(options):
        return
    process = Path(process)
    identity = legacy_settings_identity(config)
    paths = [process / "gex_counting.settings.json", process / completion_name(options),
             process / f'{options["backend"]}.pending.json']
    for path in paths:
        if path.is_file() and json.loads(path.read_text()).get("settings_sha256") != identity:
            raise ValueError("GEX counting settings changed; choose a separate output_dir")
    atomic_json(paths[0], {"schema_version": SCHEMA, "settings_sha256": identity})


def legacy_star_reference_identity(config, config_path):
    reference = resolve_path(config["paths"]["genome_dir"], config_path)
    artifacts = {name: sha256_file(reference / name) for name in ("gene_info.json", "all_genes.csv")}
    return hashlib.sha256(json.dumps(artifacts, sort_keys=True).encode()).hexdigest()


def _legacy_policy_payload(config):
    try:
        from scripts.kallisto_umi import umi_policy
    except ModuleNotFoundError:
        from kallisto_umi import umi_policy
    options = backend_options(config)
    if options["backend"] != "star" or uses_shared_counter(options):
        raise ValueError("STAR UMI policy requires the STAR backend")
    flavor = options["umi_correction"]
    return {"schema_version": SCHEMA, "complete": True, "backend": "star",
            "gene_assignment": "unique", "max_multimaps": options["max_multimaps"],
            "umi_correction": flavor, "umi_policy": umi_policy(flavor)}


def _legacy_check_star_policy(payload, config):
    for key, expected in _legacy_policy_payload(config).items():
        legacy_defaults = {"gene_assignment": "unique", "max_multimaps": 3}
        if payload.get(key, legacy_defaults.get(key)) != expected:
            raise ValueError("GEX UMI correction policy changed; rerun Step 1 with a separate output_dir")


def legacy_write_star_policy(config, directory):
    process = Path(directory) / "process"
    payload = _legacy_policy_payload(config)
    assignment = "tscp_assignment.csv" if (process / "tscp_assignment.csv").is_file() else "tscp_assignment.csv.gz"
    # The existing combine wrapper may rename samples in run_proc_def.json.
    # Bind immutable molecule/barcode products without preventing that handoff.
    payload["artifacts"] = {name: sha256_file(process / name) for name in
                            ("aw_uf_count_matrix.mtx", assignment, "barcode_data.csv")}
    atomic_json(process / "gex_umi_policy.json", payload)


def legacy_validate_star_policies(config, config_path):
    if uses_shared_counter(backend_options(config)):
        raise ValueError("Fractional STAR requires shared completion validation")
    sources = {}
    for library in config["libraries"]:
        name = library["sublibrary_name"]
        process = library_output_dir(config, config_path, name) / "process"
        marker = process / "gex_umi_policy.json"
        if not marker.is_file():
            options = backend_options(config)
            if options["umi_correction"] != "parse" or options["max_multimaps"] != 3:
                raise ValueError(f"Missing UMI correction provenance for {name}; rerun Step 1a")
            sources[name] = None  # Historical Parse-default output remains usable.
            continue
        payload = json.loads(marker.read_text())
        _legacy_check_star_policy(payload, config)
        if not payload.get("artifacts"):
            raise ValueError(f"Empty UMI correction provenance for {name}")
        for relative, digest in payload["artifacts"].items():
            if Path(relative).name != relative or sha256_file(process / relative) != digest:
                raise ValueError(f"GEX molecule output changed for {name}: {relative}")
        sources[name] = sha256_file(marker)
    return sources


def legacy_write_star_combined_policy(config, config_path):
    destination = resolve_path(config["paths"]["output_dir"], config_path) / "gex_combined"
    payload = _legacy_policy_payload(config)
    payload["sources"] = legacy_validate_star_policies(config, config_path)
    payload["artifacts"] = {}
    for sample in sorted({lib["sample_name"] for lib in config["libraries"]}):
        for name in ("anndata.h5ad", "count_matrix.mtx", "cell_metadata.csv"):
            relative = f"{sample}/DGE_filtered/{name}"
            payload["artifacts"][relative] = sha256_file(destination / relative)
    atomic_json(destination / "gex_umi_policy.json", payload)


def legacy_validate_star_combined_policy(config, config_path):
    destination = resolve_path(config["paths"]["output_dir"], config_path) / "gex_combined"
    marker = destination / "gex_umi_policy.json"
    sources = legacy_validate_star_policies(config, config_path)
    if not marker.is_file():
        if backend_options(config)["umi_correction"] != "parse" or any(sources.values()):
            raise ValueError("Missing combined UMI correction provenance; rerun Step 1b")
        return  # Legacy default-Parse outputs.
    payload = json.loads(marker.read_text())
    _legacy_check_star_policy(payload, config)
    if payload.get("sources") != sources or not payload.get("artifacts"):
        raise ValueError("GEX molecule inputs changed since Step 1b; rerun combination")
    for relative, digest in payload["artifacts"].items():
        if Path(relative).is_absolute() or ".." in Path(relative).parts or sha256_file(destination / relative) != digest:
            raise ValueError(f"Combined GEX output changed: {relative}")


def legacy_validate_completion(config, config_path, library, *, verify_outputs=True, verify_reference=True):
    options = backend_options(config)
    root = resolve_path(config["paths"]["output_dir"], config_path)
    process = library_output_dir(config, config_path, library) / "process"
    path = process / completion_name(options)
    payload = json.loads(path.read_text())
    if not uses_shared_counter(options) or payload.get("backend") != options["backend"]:
        raise ValueError("Backend mismatch in GEX completion manifest")
    if payload.get("schema_version") != SCHEMA or payload.get("complete") is not True:
        raise ValueError("Incomplete GEX Step 1a")
    if payload.get("library") != library or not legacy_guide_restart_compatible(payload.get("settings_sha256"), config):
        raise ValueError("Stale GEX library/configuration; rerun Step 1a")
    if options["backend"] == "kallisto":
        reference = resolve_path(options["reference_dir"], config_path)
        if sha256_file(reference / "reference.json") != payload.get("reference_sha256"):
            raise ValueError("Stale kallisto reference; rerun Step 1a")
        load_reference(reference, verify=verify_outputs and verify_reference)
    else:
        if legacy_star_reference_identity(config, config_path) != payload.get("reference_sha256"):
            raise ValueError("Stale STAR annotation reference; rerun Step 1a")
        if not payload.get("inputs"):
            raise ValueError("Missing STAR alignment provenance")
        for name, digest in payload["inputs"].items():
            if Path(name).name != name or (verify_outputs and sha256_file(process / name) != digest):
                raise ValueError(f"Changed STAR alignment input: {name}")
    for name, digest in payload.get("preprocessing", {}).items():
        if sha256_file(process / name) != digest:
            raise ValueError(f"Changed Parse preprocessing artifact: {name}")
    configured_genome = config.get("paths", {}).get("genome_dir")
    if configured_genome:
        run_info = json.loads((process / "run_proc_def.json").read_text())
        used_genome = run_info.get("genome", {}).get("genome_dir")
        if not used_genome or Path(used_genome).resolve() != resolve_path(configured_genome, config_path).resolve():
            raise ValueError("Parse genome configuration differs from Step 1a preprocessing")
    decontam = config.get("gex_decontamination", {})
    if decontam.get("enabled", False):
        filter_path = root / "gex_grna_filter" / library / "rejected_pairs.complete.json"
        if sha256_file(filter_path) != payload.get("filter_manifest_sha256"):
            raise ValueError("Changed GEX decontamination evidence; rerun Step 1a")
    artifacts = payload.get("artifacts", {})
    if not artifacts:
        raise ValueError("Empty GEX completion artifact set")
    for relative, digest in artifacts.items():
        artifact = process.parent / relative
        if Path(relative).is_absolute() or ".." in Path(relative).parts or not artifact.is_file():
            raise ValueError(f"Missing GEX output: {relative}")
        if verify_outputs and sha256_file(artifact) != digest:
            raise ValueError(f"Changed GEX output: {relative}")
    return payload


def legacy_validate_combined(config, config_path, *, verify_outputs=True):
    options = backend_options(config)
    root = resolve_path(config["paths"]["output_dir"], config_path)
    destination = root / "gex_combined"
    payload = json.loads((destination / completion_name(options)).read_text())
    if payload.get("schema_version") != SCHEMA or payload.get("complete") is not True or payload.get("backend") != options["backend"]:
        raise ValueError("Incomplete GEX Step 1b")
    if not legacy_guide_restart_compatible(payload.get("settings_sha256"), config):
        raise ValueError("Stale combined GEX configuration: only guide recovery/merge enable switches may change during a guide-only restart; preserve the prior config and rerun GEX for other changes")
    expected = {lib["sublibrary_name"] for lib in config["libraries"]}
    if set(payload.get("sources", {})) != expected:
        raise ValueError("Combined GEX library set is stale")
    for name, digest in payload["sources"].items():
        path = library_output_dir(config, config_path, name) / "process" / completion_name(options)
        if sha256_file(path) != digest:
            raise ValueError(f"GEX Step 1a changed since combine: {name}")
        legacy_validate_completion(config, config_path, name, verify_outputs=False)
    if not payload.get("artifacts"):
        raise ValueError("Empty GEX Step 1b artifacts")
    for relative, digest in payload["artifacts"].items():
        path = destination / relative
        if Path(relative).is_absolute() or ".." in Path(relative).parts or not path.is_file():
            raise ValueError(f"Missing combined GEX artifact: {relative}")
        if verify_outputs and sha256_file(path) != digest:
            raise ValueError(f"Changed combined GEX artifact: {relative}")
    return payload


def write_star_parameters(config, path):
    """Legacy only: Parse parameter file for the v2 STAR route (not used natively)."""
    options = backend_options(config)
    if options["backend"] != "star":
        raise ValueError("STAR parameters require the STAR backend")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"align_star_args --outFilterMultimapNmax,{options['max_multimaps']}\n"
                    "star_extra_args --outSAMmultNmax,-1\n")
    return path


# v2 names kept for callers that are not yet ported; they act on legacy outputs only.
write_star_policy = legacy_write_star_policy
validate_star_policies = legacy_validate_star_policies
write_star_combined_policy = legacy_write_star_combined_policy


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    parser.add_argument("--library")
    parser.add_argument("--field", choices=("backend", "gene_assignment", "max_multimaps", "shared_counter"))
    parser.add_argument("--check-output", action="store_true")
    parser.add_argument("--write-star-policy", metavar="LIBRARY_OUTPUT_DIR", help="legacy (v2) outputs only")
    parser.add_argument("--write-star-parameters", metavar="PARAMETER_FILE", help="legacy (v2) outputs only")
    parser.add_argument("--validate-star-policies", action="store_true", help="legacy (v2) outputs only")
    parser.add_argument("--write-star-combined-policy", action="store_true", help="legacy (v2) outputs only")
    args = parser.parse_args()
    config = yaml.safe_load(Path(args.config).read_text())
    options = backend_options(config)
    if args.write_star_parameters:
        write_star_parameters(config, resolve_path(args.write_star_parameters, args.config))
        return
    if args.field:
        print(str(uses_shared_counter(options)).lower() if args.field == "shared_counter" else options[args.field])
        return
    if args.write_star_policy or args.validate_star_policies or args.write_star_combined_policy:
        if options["backend"] != "star":
            parser.error("STAR UMI policy operations require the STAR backend")
        if args.write_star_policy:
            legacy_write_star_policy(config, resolve_path(args.write_star_policy, args.config))
        elif args.write_star_combined_policy:
            legacy_write_star_combined_policy(config, args.config)
        else:
            legacy_validate_star_policies(config, args.config)
    if args.check_output:
        if not args.library:
            parser.error("--check-output requires --library")
        process = library_output_dir(config, args.config, args.library) / "process"
        check_output_backend(options, process)
        check_counting_settings(config, args.config, args.library, process)
        if options["backend"] == "kallisto":
            load_reference(resolve_path(options["reference_dir"], args.config), verify=False)
            tool_executable(options["executable"], args.config)
    print(options["backend"])


if __name__ == "__main__":
    main()
