#!/usr/bin/env python3
"""Step 1b: combine the per-sublibrary GEX products of every route (DESIGN.md 7.6).

For each sample (enumerated from the layout through
`pipeline_config.library_samples`) the libraries that carry it are taken in
config order; cell ids become ``{bc_wells}__s{k}`` with ``k`` the 1-based
ordinal of the library among them, and the explicit ``sublibrary`` column is
kept. Gene names follow ``gex_output.gene_names`` (decision D7). The combined
marker ``gex_combined/{backend}.complete.json`` records the (position,
sublibrary name) list, the hash of ``gex_output`` and the hash of every
product; ``gex_combined/agg_sample_summary.csv`` concatenates the
per-sublibrary summaries with their loading records. Legacy (Parse-made)
libraries cannot be combined, and a mix of legacy and native libraries is an
error.
"""

import argparse
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import io as sio, sparse

try:
    from scripts.gex_alignment import (NATIVE, SCHEMA, atomic_json, backend_options, canonical_sha256,
                                       completion_name, library_output_dir, output_vintage,
                                       resolve_path, sha256_file, sublibrary_positions,
                                       validate_completion)
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_alignment"):
        raise
    from gex_alignment import (NATIVE, SCHEMA, atomic_json, backend_options, canonical_sha256,
                               completion_name, library_output_dir, output_vintage,
                               resolve_path, sha256_file, sublibrary_positions,
                               validate_completion)
try:
    from scripts.gex_counting import SAMPLE_SUMMARY_NAME, read_cell_metadata, write_product
except ModuleNotFoundError as error:
    if error.name not in ("scripts", "scripts.gex_counting"):
        raise
    from gex_counting import SAMPLE_SUMMARY_NAME, read_cell_metadata, write_product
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


def sample_libraries(config):
    """``{sample: [library, ...]}``: samples in first-seen order, libraries in config order."""
    result = {}
    for library in pipeline_config.library_names(config):
        for sample in pipeline_config.library_samples(config, library):
            result.setdefault(sample, []).append(library)
    return result


def combine(config, config_path):
    options = backend_options(config)
    names = pipeline_config.library_names(config)
    if len(names) != len(set(names)):
        raise ValueError("Duplicated sublibrary names in config key libraries")
    if output_vintage(config, config_path) != NATIVE:
        raise ValueError(
            "paths.output_dir holds legacy (Parse-made) GEX libraries; they are not resumable for "
            f"Step 1b. Use a new output directory ({pipeline_config.MIGRATION_GUIDE})")
    root = resolve_path(config["paths"]["output_dir"], config_path)
    destination = root / "gex_combined"
    destination.mkdir(parents=True, exist_ok=True)
    completion = destination / completion_name(options)
    completion.unlink(missing_ok=True)
    output = pipeline_config.gex_output_options(config)
    library_manifests = {}
    for name in names:
        # Every library uses the same configured reference. Hash its large
        # index once per combine; still verify every library product in full.
        library_manifests[name] = validate_completion(
            config, config_path, name, verify_reference=not library_manifests)
    reference_hashes = {payload["reference_sha256"] for payload in library_manifests.values()}
    if len(reference_hashes) != 1:
        raise ValueError("Cannot combine GEX libraries built against different references")
    artifacts = []
    for sample, libraries in sample_libraries(config).items():
        if options["output_level"] != "both":
            for suffix in ("filtered", "unfiltered"):
                stale = destination / sample / f"DGE_transcript_{suffix}"
                if stale.is_dir():
                    shutil.rmtree(stale)
        directories = [(f"DGE_{suffix}", "transcript" if options["output_level"] == "transcript" else "gene")
                       for suffix in ("filtered", "unfiltered")]
        if options["output_level"] == "both":
            directories += [(f"DGE_transcript_{suffix}", "transcript")
                            for suffix in ("filtered", "unfiltered")]
        for dirname, level in directories:
            matrices, cells = [], []
            features = None
            provenance = None
            for suffix, library in enumerate(libraries, start=1):
                source = library_output_dir(config, config_path, library) / sample / dirname
                if not (source / "count_matrix.mtx").is_file():
                    raise ValueError(
                        f"{source} is missing: sample {sample} of library {library} has no {dirname} "
                        "(its cell call failed or Step 1a did not finish)")
                current_features = pd.read_csv(source / "features.csv", dtype=str, keep_default_na=False)
                if features is None:
                    features = current_features
                    provenance = library_manifests[library]["provenance"]
                elif not features.equals(current_features):
                    raise ValueError(f"Feature order/annotations differ in {library}/{dirname}")
                obs = read_cell_metadata(source / "cell_metadata.csv")
                matrix = sparse.csr_matrix(sio.mmread(source / "count_matrix.mtx"))
                if matrix.shape != (len(obs), len(features)) or not obs.index.is_unique:
                    raise ValueError(f"Malformed cell/feature matrix in {source}")
                if not np.isfinite(matrix.data).all() or (matrix.data < 0).any():
                    raise ValueError(f"Invalid counts in {source}")
                if not obs["sample"].eq(sample).all():
                    raise ValueError(f"Unexpected sample annotation in {source}")
                if "sublibrary" in obs and not obs["sublibrary"].eq(library).all():
                    raise ValueError(f"Unexpected sublibrary annotation in {source}")
                obs["sublibrary"] = pd.Series([library] * len(obs), index=obs.index, dtype=object)
                obs.index = pd.Index(np.asarray([f"{barcode}__s{suffix}" for barcode in obs.index], dtype=object),
                                     dtype=object, name="bc_wells")
                matrices.append(matrix)
                cells.append(obs)
            combined = sparse.vstack(matrices, format="csr")
            obs = pd.concat(cells)
            if not obs.index.is_unique:
                raise ValueError("Combined barcodes are not unique")
            target = destination / sample / dirname
            write_product(target, combined, features, obs,
                          dict(provenance, feature_level=level, sublibraries=libraries), level,
                          gene_names=output["gene_names"])
            artifacts += [target / name for name in ("count_matrix.mtx", "features.csv",
                                                     "cell_metadata.csv", "anndata.h5ad")]
            artifacts.append(target / ("all_genes.csv" if level == "gene" else "all_transcripts.csv"))
    summaries = []
    for name in names:
        path = library_output_dir(config, config_path, name) / SAMPLE_SUMMARY_NAME
        summary = pd.read_csv(path, dtype={"sample": str, "sublibrary": str}, keep_default_na=False,
                              na_values=[""])
        summaries.append(summary)
    pd.concat(summaries, ignore_index=True).to_csv(destination / SAMPLE_SUMMARY_NAME, index=False)
    artifacts.append(destination / SAMPLE_SUMMARY_NAME)
    payload = {
        "schema_version": SCHEMA, "complete": True, "backend": options["backend"],
        "settings_sha256": canonical_sha256({name: library_manifests[name]["settings_sha256"] for name in names}),
        "reference_sha256": reference_hashes.pop(),
        "sublibraries": sublibrary_positions(config),
        "gex_output": output, "gex_output_sha256": canonical_sha256(output),
        "sources": {name: sha256_file(library_output_dir(config, config_path, name) / "process" / completion_name(options))
                    for name in names},
        "artifacts": {path.relative_to(destination).as_posix(): sha256_file(path) for path in artifacts},
        # Code identity (DESIGN.md 18.2 item 7): recorded only, never compared.
        "code_sha256": grna_io.code_sha256(),
        # Peak memory (DESIGN.md 18.4 item 11): recorded only, never compared.
        "peak_rss_bytes": grna_io.peak_rss_bytes(),
    }
    atomic_json(completion, payload)
    return destination


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    args = parser.parse_args()
    config = pipeline_config.load_config(args.config)
    print(combine(config, args.config))


if __name__ == "__main__":
    main()
