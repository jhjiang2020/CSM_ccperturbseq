"""Tests of scripts/gex_run_context.py and the native publishing path.

Covers DESIGN.md sections 7.4, 7.5, 14.16-14.18 and 15 and
cell_calling/BARCODE_TO_CELL_DESIGN.md sections 3.2-3.5: building the run
context from a native run definition, sample masks and excluded wells, the
cell bound from loaded cells, the error when no bound source is declared, the
cell-calling QC record keyed by (sublibrary, sample), and `publish_samples`.

The module also holds fixtures shared with the other WP6 tests (a small GEX
reference, a native Step 1a library, and an AnnData stand-in used where the
real package is not installed; tests that need the real package skip).
"""

import contextlib
import copy
import gzip
import importlib.util
import io
import json
import pickle
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd
from scipy import sparse

from scripts import barcode_layout as bl
from scripts import gex_alignment as contract
from scripts import gex_counting
from scripts import gex_run_context as grc
from scripts import gex_stats
from scripts import pipeline_config as pc

ROOT = Path(__file__).resolve().parents[1]
CUSTOM_DIR = ROOT / "references" / "barcode_sets" / "custom"
HAVE_ANNDATA = importlib.util.find_spec("anndata") is not None
DETECTION = {"verdict": "ok", "enabled": True, "on_mismatch": "error", "overrides": [], "report": {}}
CALIBRATION = {"n_sampled": 10, "n_perfect": 9, "threshold": 1, "window_used": "head",
               "first_record": 0, "short_input": True}

# Genes of the default fixture reference: id, name, genome, chrom, strand,
# start, end (0-based inclusive), biotype, exons {start: end}.
DEFAULT_GENES = [
    ("G1", "Alpha", "human", "human_chr1", "+", 0, 499, "protein_coding", {0: 99}),
    ("G2", "Alpha-AS1", "human", "human_chr1", "+", 0, 499, "protein_coding", {200: 299}),
    ("G3", "Beta", "human", "human_chr1", "+", 600, 899, "lncRNA", {600: 699}),
    ("G4", "Gamma", "human", "human_chr1", "+", 600, 899, "lncRNA", {800: 899}),
    ("G5", "Delta", "human", "human_chr1", "-", 0, 499, "protein_coding", {0: 499}),
]
STEP = 1000


# --------------------------------------------------------------------------
# Shared fixtures
# --------------------------------------------------------------------------


def write_reference(directory, genes=DEFAULT_GENES, step=STEP):
    """Write all_genes.csv and gene_info.json of a small reference; return the path."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    rows = sorted(genes)
    lines = ["gene_id,gene_name,genome"] + [f'{g[0]},"{g[1]}",{g[2]}' for g in rows]
    (directory / "all_genes.csv").write_text("\n".join(lines) + "\n")
    bins = {}
    for gene, _, _, chrom, strand, start, end, _, _ in rows:
        for first in range(start // step * step, end // step * step + 1, step):
            bins.setdefault(f"{chrom}:{first}:{strand}", []).append(gene)
    info = {
        "gene_bins": bins,
        "genes_to_exons": {g[0]: {str(s): e for s, e in g[8].items()} for g in rows},
        "gene_starts": {g[0]: g[5] for g in rows},
        "gene_ends": {g[0]: g[6] for g in rows},
        "gtf_dict_stepsize": step,
        "gene_id_to_name": {g[0]: f'"{g[1]}"' for g in rows},
        "gene_id_to_genome": {g[0]: g[2] for g in rows},
        "gene_id_to_chrom": {g[0]: g[3] for g in rows},
        "gene_id_to_strand": {g[0]: g[4] for g in rows},
        "gene_id_to_biotype": {g[0]: g[7] for g in rows},
    }
    (directory / "gene_info.json").write_text(json.dumps(info))
    return directory


def layout_config(root, *, libraries=("S1", "S2"), samples=None, excluded=None,
                  cell_calling=None, gex_alignment=None, **extra):
    """A v3 config over the tracked custom barcode sets."""
    root = Path(root)
    config = {
        "paths": {"output_dir": str(root / "output"), "genome_dir": str(root / "reference"),
                  "barcode_set_dirs": [str(CUSTOM_DIR)]},
        "barcode_layout": {
            "schema": 1, "read_structure": "v3",
            "round1": {"sets": ["csm-B-R1-rank2"]},
            "round2": {"sets": ["csm-B-L-rank2"]},
            "round3": {"sets": ["csm-B-L-rank3"]},
            "samples": samples or {"ctrl": "A1:A6", "drug": "A7:A12"},
        },
        "libraries": [{"sublibrary_name": name, "gex_prefix": f"GEX_{name}"} for name in libraries],
        "gex_alignment": gex_alignment or {"backend": "star", "gene_assignment": "unique"},
        "gex_decontamination": {"enabled": False},
    }
    if excluded:
        for entry in config["libraries"]:
            entry["excluded_round1_wells"] = {"wells": excluded, "reason": "other cell type"}
    if cell_calling is not None:
        config["cell_calling"] = cell_calling
    config.update(extra)
    return config


def write_config(root, config):
    path = Path(root) / "config.yaml"
    import yaml
    path.write_text(yaml.safe_dump(config, sort_keys=False))
    return path


def make_native_library(config, config_path, library, *, stats=None, settings=None):
    """Write a native Step 1a process directory (run definition, barcode table, stats)."""
    layout = bl.load_layout(config, config_path, library, quiet=True)
    process = contract.library_output_dir(config, config_path, library) / "process"
    process.mkdir(parents=True, exist_ok=True)
    genome = contract.genome_dir(config, config_path)
    bl.write_run_definition(
        process, layout, pipeline_version="3.0.0", arm="gex",
        decoder_profile=pc.decoder_profile(config, "gex"), calibration=CALIBRATION,
        genome_dir=str(genome), reference_identity=contract.star_reference_identity(config, config_path),
        fastq_pairs=[("a_R1.fastq.gz", "a_R2.fastq.gz")], fastq_identity="f" * 64,
        chunk_pairs=1_000_000, detection=DETECTION,
        settings_identity=settings or contract.settings_identity(config, config_path, library))
    bl.write_barcode_data_csv(process, layout)
    gex_stats.update_pre_align_stats(str(process), stats or {
        "number_of_reads": 200_000, "reads_valid_barcode": 150_000})
    with gzip.open(process / grc.BARCODE_HEAD_NAME, "wt") as handle:
        handle.write("@01_02_03__T__1_2_3__AA_CC_GG__AAAA__tok__OH_@r0\nACGTACGTAC\n+\nIIIIIIIIII\n")
    write_preprocess_complete(process, library, layout,
                              settings or contract.settings_identity(config, config_path, library))
    return process, layout


def write_preprocess_complete(process, library, layout, settings, *, statistics=None):
    """``preprocess.complete.json`` as scripts/gex_preprocess.py writes it (check B5).

    Call again after replacing ``barcode_head.fastq.gz`` in a test.
    """
    process = Path(process)
    head = process / grc.BARCODE_HEAD_NAME
    marker = {
        "schema": 1, "complete": True, "library": library, "arm": "gex",
        "settings_identity": settings, "layout_identity": layout.layout_identity,
        "whitelist_identity": layout.whitelist_identity,
        "barcode_head": {"file": head.name, "sha256": contract.sha256_file(head),
                         "size_bytes": head.stat().st_size},
        "artifacts": {name: contract.sha256_file(process / name)
                      for name in ("run_definition.json", "barcode_data.csv")},
        "statistics": statistics or {"number_of_reads": 200_000, "reads_valid_barcode": 150_000},
    }
    (process / grc.PREPROCESS_COMPLETE_NAME).write_text(json.dumps(marker))
    return marker


def knee_counts(n_cells, n_background, seed=7):
    rng = np.random.default_rng(seed)
    cells = rng.integers(800, 2000, size=n_cells)
    background = rng.integers(1, 25, size=n_background)
    return np.concatenate([cells, background])


def sample_barcodes(layout, sample, n, seed=3):
    """``n`` distinct cell keys whose Round-1 well is in ``sample``."""
    rng = np.random.default_rng(seed)
    winds = sorted(layout.samples[sample])
    keys = set()
    while len(keys) < n:
        keys.add(layout.cell_key(int(rng.choice(winds)), int(rng.integers(1, 97)), int(rng.integers(1, 97))))
    return sorted(keys)


class _StubAnnData:
    """Minimal stand-in for anndata.AnnData where the package is absent."""

    def __init__(self, X=None, obs=None, var=None):
        self.X, self.obs, self.var = X, obs, var
        self.layers, self.uns = {}, {}

    @property
    def var_names(self):
        return self.var.index

    @property
    def obs_names(self):
        return self.obs.index

    def var_names_make_unique(self):
        self.var.index = pd.Index(gex_counting.unique_gene_names(self.var.index), dtype=object,
                                  name=self.var.index.name)

    def write_h5ad(self, path, convert_strings_to_categoricals=True):
        Path(path).write_bytes(pickle.dumps({"X": self.X, "obs": self.obs, "var": self.var,
                                             "layers": self.layers, "uns": self.uns}))


def _stub_read(path):
    payload = pickle.loads(Path(path).read_bytes())
    adata = _StubAnnData(payload["X"], payload["obs"], payload["var"])
    adata.layers, adata.uns = payload["layers"], payload["uns"]
    return adata


@contextlib.contextmanager
def anndata_module():
    """The real anndata when installed, else a pickle-backed stand-in in sys.modules."""
    if HAVE_ANNDATA:
        import anndata
        yield anndata
        return
    stub = types.ModuleType("anndata")
    stub.AnnData = _StubAnnData
    stub.read_h5ad = _stub_read
    with mock.patch.dict(sys.modules, {"anndata": stub}):
        yield stub


def synthetic_matrices(context, cells_by_sample, *, genes=None, seed=11):
    """``count_evidence``-shaped products: tscp counts put on the first gene."""
    genes = genes if genes is not None else context.reference.all_genes.copy()
    genes = genes.loc[:, ["gene_id", "gene_name", "genome"]].copy()
    genes["feature_type"] = "gene"
    genes["feature_id"] = genes["gene_id"]
    keys, counts = [], []
    for sample, values in cells_by_sample.items():
        barcodes = sample_barcodes(context.layout, sample, len(values), seed=seed + len(keys))
        keys += barcodes
        counts += list(values)
    order = np.argsort(keys)
    keys = [keys[i] for i in order]
    counts = np.asarray(counts, dtype=np.int64)[order]
    matrix = sparse.csr_matrix((counts, (np.arange(len(keys)), np.zeros(len(keys), dtype=int))),
                               shape=(len(keys), len(genes)))
    obs = pd.DataFrame(index=pd.Index(np.asarray(keys, dtype=object), dtype=object, name="bc_wells"))
    obs["tscp_count"] = counts
    obs["gene_count"] = (counts > 0).astype(int)
    obs["mread_count"] = counts * 2
    obs["tscp_exonic"] = np.nan
    stats = {"molecules": int(counts.sum()), "assigned_read_support": int(counts.sum() * 2)}
    return matrix, genes, None, None, obs, stats


class NativeCase(unittest.TestCase):
    """A temporary root with a reference, a config and native libraries."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        write_reference(self.root / "reference")

    def build(self, config, libraries=None):
        path = write_config(self.root, config)
        for library in libraries or [entry["sublibrary_name"] for entry in config["libraries"]]:
            make_native_library(config, path, library)
        return path


# --------------------------------------------------------------------------
# Tests
# --------------------------------------------------------------------------


class ContextTests(NativeCase):
    def test_context_exposes_layout_reference_and_thresholds(self):
        config = layout_config(self.root, cell_calling={"loaded_cells_per_sublibrary": 600},
                               excluded="B1")
        path = self.build(config)
        context = grc.build_run_context(config, path, "S2")
        self.assertEqual(context.library, "S2")
        self.assertEqual(context.position, 1)
        self.assertEqual(context.sample_names(), ["ctrl", "drug"])
        self.assertEqual(context.thresholds, grc.Thresholds(1, 3, 10, 0.9))
        self.assertEqual(list(context.reference.all_genes["gene_id"]), ["G1", "G2", "G3", "G4", "G5"])
        self.assertEqual(context.well_label(1, 13), "B1")
        keys = [context.layout.cell_key(1, 2, 3), context.layout.cell_key(7, 2, 3),
                context.layout.cell_key(13, 5, 96)]
        frame = context.cell_annotations(keys)
        self.assertEqual(frame["bc1_wind"].tolist(), [1, 7, 13])
        self.assertEqual(frame["bc3_wind"].dtype, np.int64)
        self.assertEqual(frame["bc1_well"].tolist(), ["A1", "A7", "B1"])
        self.assertEqual(frame["bc3_well"].tolist(), ["A3", "A3", "H12"])
        self.assertEqual(frame["bc1_set"].tolist(), ["csm-B-R1-rank2"] * 3)
        self.assertEqual(frame["sublibrary"].tolist(), ["S2"] * 3)
        # The excluded well B1 belongs to no sample.
        self.assertEqual(frame["sample"].tolist(), ["ctrl", "drug", ""])
        np.testing.assert_array_equal(context.sample_mask(frame, "ctrl"), [True, False, False])
        np.testing.assert_array_equal(context.sample_mask(frame, "drug"), [False, True, False])

    def test_bound_from_loaded_cells_scales_by_sample_wells(self):
        config = layout_config(self.root, samples={"ctrl": "A1:A6", "drug": "A7:B12"},
                               cell_calling={"loaded_cells_per_sublibrary": {"S1": 900, "S2": 1800}})
        path = self.build(config)
        context = grc.build_run_context(config, path, "S1")
        self.assertEqual(context.loaded_cells, 900)
        bounds = context.bounds["ctrl"]
        self.assertEqual((bounds.max_cells_source, bounds.max_cells, bounds.min_cells), ("loaded_cells", 300, 5))
        self.assertEqual(context.bounds["drug"].max_cells, 600)
        self.assertAlmostEqual(context.bounds["drug"].loaded_cells_sample, 600.0)
        self.assertEqual(grc.build_run_context(config, path, "S2").bounds["drug"].max_cells, 1200)

    def test_library_loaded_cells_wins_and_excluded_wells_leave_the_denominator(self):
        config = layout_config(self.root, excluded="B1:B6",
                               cell_calling={"loaded_cells_per_sublibrary": 1000})
        config["libraries"][0]["loaded_cells"] = 1200
        path = self.build(config)
        context = grc.build_run_context(config, path, "S1")
        self.assertEqual(context.loaded_cells, 1200)
        # f = 6 / 12: the excluded wells are in no sample and not in the union.
        self.assertEqual(context.bounds["ctrl"].max_cells, 600)

    def test_missing_bound_source_is_an_error_naming_the_keys(self):
        config = layout_config(self.root)
        path = self.build(config)
        with self.assertRaises(pc.ConfigError) as caught:
            grc.build_run_context(config, path, "S1")
        message = str(caught.exception)
        for key in ("libraries[].loaded_cells", "cell_calling.loaded_cells_per_sublibrary",
                    "cell_calling.expected_cells_per_sublibrary", "cell_calling.max_cells_per_sublibrary",
                    "cell_calling.cell_umi_threshold", "auto_detect.on_missing_cell_bound"):
            self.assertIn(key, message)

    def test_missing_bound_warn_mode_and_threshold_override_run_without_bound(self):
        config = layout_config(self.root, auto_detect={"on_missing_cell_bound": "warn"})
        path = self.build(config)
        with contextlib.redirect_stdout(io.StringIO()) as printed:
            context = grc.build_run_context(config, path, "S1")
        self.assertIn("no source for the cell-calling bound", printed.getvalue())
        self.assertIsNone(context.bounds["ctrl"].max_cells)
        config = layout_config(self.root, cell_calling={"cell_umi_threshold": 50})
        path = self.build(config)
        context = grc.build_run_context(config, path, "S1")
        call = context.call_cells("ctrl", knee_counts(40, 400))
        self.assertEqual((call.ok, call.threshold, call.upper_bound_source), (True, 50, "given_threshold"))

    def test_expected_cells_source_keeps_the_round1_denominator(self):
        config = layout_config(self.root, cell_calling={"expected_cells_per_sublibrary": 100})
        path = self.build(config)
        bounds = grc.build_run_context(config, path, "S1").bounds["ctrl"]
        self.assertEqual((bounds.max_cells_source, bounds.max_cells), ("expected_cells", 150))

    def test_existing_alignment_route_is_rejected(self):
        config = layout_config(self.root, cell_calling={"max_cells_per_sublibrary": 500})
        path = self.build(config)
        config["gex_decontamination"]["existing_alignment"] = {"enabled": True}
        with self.assertRaisesRegex(pc.ConfigError, "existing_alignment.enabled"):
            grc.build_run_context(config, path, "S1")

    def test_legacy_directory_is_not_resumable(self):
        config = layout_config(self.root, cell_calling={"max_cells_per_sublibrary": 500})
        path = write_config(self.root, config)
        process = self.root / "output" / "gex_S1" / "process"
        process.mkdir(parents=True)
        (process / "run_proc_def.json").write_text("{}")
        with self.assertRaisesRegex(pc.ConfigError, "not resumable"):
            grc.build_run_context(config, path, "S1")

    def test_changed_settings_or_reference_stop_the_run(self):
        config = layout_config(self.root, cell_calling={"max_cells_per_sublibrary": 500})
        path = self.build(config)
        changed = copy.deepcopy(config)
        changed["cell_calling"]["max_cells_per_sublibrary"] = 600
        with self.assertRaisesRegex(pc.ConfigError, "settings identity"):
            grc.build_run_context(changed, path, "S1")
        # Guide-only keys and output styles do not enter the identity.
        guide_only = copy.deepcopy(config)
        guide_only["gex_decontamination"]["step1c"] = {"enabled": True}
        guide_only["gex_output"] = {"gene_names": "symbol_genome"}
        guide_only["auto_detect"] = {"cell_rule_disagreement": 0.3}
        grc.build_run_context(guide_only, path, "S1")
        genes = list(DEFAULT_GENES)
        genes[0] = ("G1", "Alpha2") + genes[0][2:]
        write_reference(self.root / "reference", genes)
        with self.assertRaisesRegex(pc.ConfigError, "settings identity"):
            grc.build_run_context(config, path, "S1")
        with self.assertRaisesRegex(pc.ConfigError, "reference changed"):
            grc.build_run_context(config, path, "S1", check_settings=False)

    def test_check_b5_requires_a_matching_preprocess_completion(self):
        config = layout_config(self.root, cell_calling={"max_cells_per_sublibrary": 500})
        path = self.build(config, ["S1"])
        process = self.root / "output/gex_S1/process"
        marker_path = process / grc.PREPROCESS_COMPLETE_NAME
        original = marker_path.read_text()
        self.assertEqual(grc.build_run_context(config, path, "S1").preprocess_record["library"], "S1")
        # Preprocessing stopped on a blocking B check (or was killed): no completion.
        marker_path.unlink()
        with self.assertRaisesRegex(pc.ConfigError, "preprocess.complete.json is missing"):
            grc.build_run_context(config, path, "S1")
        for change, pattern in ((lambda m: m.update(complete=False), "not a complete schema-1"),
                                (lambda m: m.update(settings_identity="0" * 64), "settings identity in"),
                                (lambda m: m.update(library="S2"), "belongs to library 'S2'"),
                                (lambda m: m.update(layout_identity="x"), "layout identity"),
                                (lambda m: m.pop("barcode_head"), "lacks the barcode_head")):
            with self.subTest(pattern=pattern):
                marker = json.loads(original)
                change(marker)
                marker_path.write_text(json.dumps(marker))
                with self.assertRaisesRegex(pc.ConfigError, pattern):
                    grc.build_run_context(config, path, "S1")
        marker_path.write_text(original)
        # A recorded artifact changed after preprocessing.
        data = process / "barcode_data.csv"
        saved = data.read_bytes()
        data.write_bytes(saved + b"\n")
        with self.assertRaisesRegex(pc.ConfigError, "barcode_data.csv is missing or changed"):
            grc.build_run_context(config, path, "S1")
        data.write_bytes(saved)
        # The head FASTQ: size always, SHA-256 on request (the STAR driver asks).
        head = process / grc.BARCODE_HEAD_NAME
        content = head.read_bytes()
        head.write_bytes(content + b"x")
        with self.assertRaisesRegex(pc.ConfigError, "barcode_head.fastq.gz has"):
            grc.build_run_context(config, path, "S1")
        head.write_bytes(bytes([content[0] ^ 1]) + content[1:])
        grc.build_run_context(config, path, "S1")
        with self.assertRaisesRegex(pc.ConfigError, "SHA-256 differs"):
            grc.build_run_context(config, path, "S1", head_sha256=True)
        head.unlink()
        with self.assertRaisesRegex(pc.ConfigError, "barcode_head.fastq.gz is missing"):
            grc.build_run_context(config, path, "S1")

    def test_gene_name_clash_across_genomes_stops_before_counting(self):
        genes = DEFAULT_GENES + [("M1", "Alpha", "mouse", "mouse_chr1", "+", 0, 499, "protein_coding", {0: 99})]
        write_reference(self.root / "reference", genes)
        config = layout_config(self.root, cell_calling={"max_cells_per_sublibrary": 500})
        path = self.build(config, ["S1"])
        with self.assertRaisesRegex(pc.ConfigError, "gex_output.gene_names is symbol.*Alpha"):
            grc.build_run_context(config, path, "S1")
        config["gex_output"] = {"gene_names": "symbol_genome"}
        self.assertEqual(grc.build_run_context(config, path, "S1").gene_names, "symbol_genome")

    def test_settings_identity_entry_point_for_preprocessing(self):
        config = layout_config(self.root, cell_calling={"max_cells_per_sublibrary": 500})
        path = self.build(config)
        identity = grc.settings_identity(config, path, "S1")
        self.assertEqual(identity, contract.settings_identity(config, path, "S1"))
        self.assertEqual(identity, bl.read_run_definition(self.root / "output/gex_S1/process")["settings_identity"])
        # Library-specific inputs (here: loaded cells) enter the identity.
        config["libraries"][1]["loaded_cells"] = 900
        self.assertNotEqual(identity, grc.settings_identity(config, path, "S2"))
        self.assertEqual(identity, grc.settings_identity(config, path, "S1"))
        payload = contract.settings_payload(config, path, "S1")
        self.assertEqual(set(payload), {"pipeline_schema_version", "gex_alignment", "gex_decontamination",
                                        "layout_identity", "barcode_decoding_gex", "cell_calling",
                                        "reference_identity"})
        self.assertNotIn("count_threads", payload["gex_alignment"])

    def test_more_loaded_cells_than_barcodes_is_a_config_error(self):
        config = layout_config(self.root, cell_calling={"loaded_cells_per_sublibrary": 12 * 96 * 96 + 1})
        path = self.build(config)
        with self.assertRaisesRegex(pc.ConfigError, "more loaded cells than barcode combinations"):
            grc.build_run_context(config, path, "S1")


class CellCallingRecordTests(NativeCase):
    def context(self, cell_calling, **extra):
        config = layout_config(self.root, cell_calling=cell_calling, **extra)
        path = self.build(config)
        return grc.build_run_context(config, path, "S1")

    def test_qc_record_holds_every_field_keyed_by_sublibrary_and_sample(self):
        context = self.context({"loaded_cells_per_sublibrary": 1200})
        counts = {"ctrl": knee_counts(300, 3000, seed=1), "drug": knee_counts(250, 2500, seed=2)}
        calls = {name: (values, context.call_cells(name, values)) for name, values in counts.items()}
        qc = context.cell_calling_qc(calls)
        json.dumps(qc)  # JSON-ready
        self.assertEqual(qc["key"], ["sublibrary", "sample"])
        self.assertEqual([(r["sublibrary"], r["sample"]) for r in qc["cell_calling"]],
                         [("S1", "ctrl"), ("S1", "drug")])
        record = qc["cell_calling"][0]
        for key in ("rule", "cell_bound", "cell_bound_source", "threshold", "cells", "bound_change",
                    "bound_change_status", "comparison_rules", "rule_disagreement", "sanity_flags",
                    "loading", "status", "sample_wells", "upper_bound_source", "pinned_at_bound"):
            self.assertIn(key, record)
        self.assertEqual(record["rule"], "knee")
        self.assertEqual((record["cell_bound"], record["cell_bound_source"]), (600, "loaded_cells"))
        self.assertEqual(record["sample_wells"], ["A1", "A2", "A3", "A4", "A5", "A6"])
        self.assertTrue(record["ok"])
        self.assertAlmostEqual(record["cells"], 300, delta=3)
        self.assertIsNotNone(record["bound_change"])
        self.assertEqual(set(record["comparison_rules"]), {"inflection", "order_of_magnitude"})
        for rule in record["comparison_rules"].values():
            self.assertEqual(set(rule), {"rule", "threshold", "n_cells", "relative_difference_from_knee"})
        self.assertEqual(record["rule_disagreement"]["level"], 0.15)
        self.assertEqual(set(record["sanity_flags"]), {"bound_inactive", "threshold_at_floor"})
        # The count bound, not the generous loaded-cells bound, closed the window.
        self.assertTrue(record["sanity_flags"]["bound_inactive"])
        self.assertEqual(record["status"], "warn")
        self.assertAlmostEqual(record["loading"]["loaded_cells_sample"], 600.0)
        self.assertAlmostEqual(record["loading"]["called_over_loaded"], record["cells"] / 600)
        loading = qc["loading"]["sublibrary"]
        self.assertEqual(loading["loaded_cells"], 1200)
        self.assertEqual(loading["barcode_space"], 12 * 96 * 96)
        self.assertEqual(loading["called_cells"], sum(r["cells"] for r in qc["cell_calling"]))
        self.assertEqual(qc["loading_checks"]["config"]["status"], "ok")
        self.assertEqual(len(qc["loading_checks"]["post_run"]), 2)
        self.assertEqual(qc["failures"], [])
        # DESIGN.md 18.2 items 6 and 7: thresholds in force and code identity.
        self.assertEqual(qc["auto_detect_overrides"], pc.auto_detect_overrides(context.config))
        self.assertRegex(qc["code_sha256"], r"^[0-9a-f]{64}$")
        # Peak memory, process and children (DESIGN.md 18.4 item 11).
        self.assertEqual(sorted(qc["peak_rss_bytes"]), ["children", "process"])
        self.assertGreater(qc["peak_rss_bytes"]["process"], 0)

    def test_knee_ambiguity_is_recorded_and_warns_without_changing_the_call(self):
        """DESIGN 18.5 item 6 (warning only, provisional)."""
        import dataclasses
        from scripts import gex_cell_calling as gcc
        context = self.context({"loaded_cells_per_sublibrary": 1200})
        counts = {"ctrl": knee_counts(300, 3000, seed=1), "drug": knee_counts(250, 2500, seed=2)}
        calls = {name: (values, context.call_cells(name, values)) for name, values in counts.items()}
        record = context.cell_calling_qc(calls)["cell_calling"][0]
        self.assertEqual(record["knee_ambiguity"], calls["ctrl"][1].recipe["knee_ambiguity"])
        self.assertEqual(record["knee_ambiguity"]["n_cells_chosen"], record["cells"])
        self.assertFalse(any("knee ambiguity" in m for m in record["messages"]))
        values, call = calls["ctrl"]
        chosen = call.n_cells
        maxima = [{"n_cells": chosen}, {"n_cells": round(chosen * 1.5)}]
        recipe = dict(call.recipe, knee_ambiguity=gcc.knee_ambiguity(maxima, chosen))
        calls["ctrl"] = (values, dataclasses.replace(call, recipe=recipe))
        record = context.cell_calling_qc(calls)["cell_calling"][0]
        self.assertEqual(record["cells"], chosen)
        self.assertEqual(record["knee_ambiguity"]["status"], "warn")
        warning = [m for m in record["messages"] if "knee ambiguity" in m]
        self.assertEqual(len(warning), 1, record["messages"])
        self.assertIn("the call is unchanged", warning[0])
        self.assertIn(f"{round(chosen * 1.5):,}", warning[0])
        self.assertEqual(record["status"], "warn")

    def test_failed_call_and_too_many_called_cells_are_failures(self):
        # Loaded cells given beside max_cells are checked but do not set the bound.
        context = self.context({"loaded_cells_per_sublibrary": 200, "max_cells_per_sublibrary": 2000})
        self.assertEqual(context.bounds["drug"].max_cells_source, "max_cells")
        counts = {"ctrl": np.array([5, 4, 3]), "drug": knee_counts(250, 2500, seed=2)}
        calls = {name: (values, context.call_cells(name, values)) for name, values in counts.items()}
        qc = context.cell_calling_qc(calls)
        ctrl, drug = qc["cell_calling"]
        self.assertFalse(ctrl["ok"])
        self.assertEqual(ctrl["status"], "error")
        self.assertIn("cell_calling.cell_umi_threshold", ctrl["messages"][0])
        # cell_calling is in the settings identity: the remedy names a new output directory.
        self.assertIn("new paths.output_dir", ctrl["messages"][0])
        # 250 cells called against 100 loaded cells in the sample: post-run error.
        self.assertEqual(drug["status"], "error")
        self.assertTrue(any("more cells called than were loaded" in m for m in drug["messages"]))
        self.assertEqual([f["sample"] for f in qc["failures"]], ["ctrl", "drug"])
        self.assertEqual(qc["status"], "error")

    def test_without_loaded_cells_the_loading_fields_are_null(self):
        context = self.context({"max_cells_per_sublibrary": 1000})
        counts = {"ctrl": knee_counts(300, 3000), "drug": knee_counts(250, 2500)}
        qc = context.cell_calling_qc({n: (v, context.call_cells(n, v)) for n, v in counts.items()})
        self.assertIsNone(qc["loading"]["sublibrary"]["loaded_cells"])
        self.assertIn("not declared", qc["loading"]["note"])
        record = qc["cell_calling"][0]
        self.assertEqual(record["cell_bound_source"], "max_cells")
        self.assertIsNone(record["comparison_rules"]["order_of_magnitude"]["n_cells"])
        self.assertEqual(record["checks"][0]["status"], "skipped")

    def test_given_threshold_record(self):
        context = self.context({"cell_umi_threshold": 500, "max_cells_per_sublibrary": 1000})
        counts = {"ctrl": knee_counts(300, 3000), "drug": knee_counts(250, 2500)}
        qc = context.cell_calling_qc({n: (v, context.call_cells(n, v)) for n, v in counts.items()})
        record = qc["cell_calling"][0]
        self.assertEqual((record["rule"], record["threshold"], record["cells"]), ("given_threshold", 500, 300))
        self.assertIsNone(record["bound_change"])
        self.assertFalse(any(record["sanity_flags"].values()))

    def test_pin_rule_uses_auto_detect_levels_and_on_cell_bound(self):
        # A bound far below the cells pins the call; doubling it moves the call a lot.
        for on_cell_bound, status in (("error", "error"), ("warn", "warn")):
            with self.subTest(on_cell_bound=on_cell_bound):
                context = self.context({"max_cells_per_sublibrary": 200},
                                       auto_detect={"on_cell_bound": on_cell_bound})
                values = np.concatenate([np.geomspace(5000, 40, 2000).astype(int), np.full(3000, 3)])
                calls = {"ctrl": (values, context.call_cells("ctrl", values)),
                         "drug": (knee_counts(250, 2500), context.call_cells("drug", knee_counts(250, 2500)))}
                self.assertEqual(context.auto_detect["cell_bound_change_error"], 0.12)
                record = context.cell_calling_qc(calls)["cell_calling"][0]
                self.assertTrue(record["pinned_at_bound"])
                self.assertEqual(record["status"], status)

    def test_write_qc_prints_the_step_log(self):
        context = self.context({"loaded_cells_per_sublibrary": 1200})
        counts = {"ctrl": knee_counts(300, 3000), "drug": knee_counts(250, 2500)}
        qc = context.cell_calling_qc({n: (v, context.call_cells(n, v)) for n, v in counts.items()})
        with contextlib.redirect_stdout(io.StringIO()) as printed:
            path = context.write_cell_calling_qc(qc)
        self.assertEqual(json.loads(path.read_text())["sublibrary"], "S1")
        self.assertIn("[cell_calling] S1/ctrl", printed.getvalue())


class CellsPerWellCheckTests(NativeCase):
    """Check B3, second clause, in the QC record and the step log (DESIGN.md section 8)."""

    def context(self, cell_calling, **extra):
        config = layout_config(self.root, cell_calling=cell_calling, **extra)
        path = self.build(config)
        return grc.build_run_context(config, path, "S1")

    def test_sample_out_of_proportion_warns_in_record_and_log(self):
        context = self.context({"max_cells_per_sublibrary": 3000})
        counts = {"ctrl": knee_counts(600, 3000, seed=1), "drug": knee_counts(60, 3000, seed=2)}
        qc = context.cell_calling_qc({n: (v, context.call_cells(n, v)) for n, v in counts.items()})
        json.dumps(qc)
        ctrl, drug = qc["cell_calling"]
        self.assertTrue(ctrl["ok"] and drug["ok"])
        per_well = {item["observed"]["sample"]: item for item in qc["cells_per_well"]}
        self.assertEqual(set(per_well), {"ctrl", "drug"})
        self.assertEqual(per_well["drug"]["status"], "warn")
        self.assertEqual(per_well["ctrl"]["status"], "ok")
        self.assertIn("sample drug (Round-1 wells A7, A8, A9, A10, A11, A12)", per_well["drug"]["message"])
        self.assertEqual(per_well["drug"]["threshold"]["cells_per_well_gross_factor"], 3.0)
        self.assertIn(per_well["drug"], drug["checks"])
        self.assertTrue(any(m.startswith("B3 cells per well: sample drug") for m in drug["messages"]))
        self.assertEqual(drug["status"], "warn")
        self.assertEqual(qc["auto_detect"]["cells_per_well_gross_factor"], 3.0)
        self.assertNotIn("drug", [f["sample"] for f in qc["failures"]])
        with contextlib.redirect_stdout(io.StringIO()) as printed:
            path = context.write_cell_calling_qc(qc)
        self.assertIn("B3 cells per well: sample drug", printed.getvalue())
        self.assertEqual(json.loads(path.read_text())["cells_per_well"], qc["cells_per_well"])
        # The factor comes from auto_detect.cells_per_well_gross_factor.
        relaxed = self.context({"max_cells_per_sublibrary": 3000},
                               auto_detect={"cells_per_well_gross_factor": 50.0})
        qc = relaxed.cell_calling_qc({n: (v, relaxed.call_cells(n, v)) for n, v in counts.items()})
        self.assertEqual({item["status"] for item in qc["cells_per_well"]}, {"ok"})

    def test_one_sample_is_skipped_with_the_reason(self):
        config = layout_config(self.root, samples={"all": "A1:A12"},
                               cell_calling={"max_cells_per_sublibrary": 3000})
        path = self.build(config)
        context = grc.build_run_context(config, path, "S1")
        values = knee_counts(300, 3000)
        qc = context.cell_calling_qc({"all": (values, context.call_cells("all", values))})
        self.assertEqual([item["status"] for item in qc["cells_per_well"]], ["skipped"])
        self.assertIn("at least two", qc["cells_per_well"][0]["message"])
        self.assertEqual(qc["cell_calling"][0]["checks"][1:], [])
        with contextlib.redirect_stdout(io.StringIO()) as printed:
            context.write_cell_calling_qc(qc)
        self.assertIn("B3 cells per well skipped", printed.getvalue())

    def test_failed_call_takes_no_part(self):
        context = self.context({"max_cells_per_sublibrary": 3000})
        counts = {"ctrl": np.array([5, 4, 3]), "drug": knee_counts(250, 2500, seed=2)}
        qc = context.cell_calling_qc({n: (v, context.call_cells(n, v)) for n, v in counts.items()})
        self.assertEqual([item["status"] for item in qc["cells_per_well"]], ["skipped"])


class CheckCellBoundTests(unittest.TestCase):
    """``check_cell_bound``: the bound-source rule without an output directory."""

    def config(self, cell_calling=None, auto_detect=None, loaded=None):
        config = layout_config("/medpop/rgupta/Jiahao/unused", cell_calling=cell_calling)
        if auto_detect:
            config["auto_detect"] = auto_detect
        if loaded is not None:
            config["libraries"][0]["loaded_cells"] = loaded
        return config

    def test_sources_in_the_order_of_sample_bounds(self):
        cases = [
            (self.config(loaded=900), "loaded_cells"),
            (self.config({"loaded_cells_per_sublibrary": 900}), "loaded_cells"),
            (self.config({"expected_cells_per_sublibrary": 300}, loaded=900), "expected_cells"),
            (self.config({"max_cells_per_sublibrary": 900}, loaded=900), "max_cells"),
            (self.config({"cell_umi_threshold": 100}), "none"),
        ]
        for config, source in cases:
            with self.subTest(source=source, config=config.get("cell_calling")):
                self.assertEqual(grc.check_cell_bound(config, "config.yaml", "S1"), source)

    def test_missing_source_errors_or_warns(self):
        with self.assertRaises(grc.RunContextError) as caught:
            grc.check_cell_bound(self.config(), "config.yaml", "S1")
        message = str(caught.exception)
        for key in ("libraries[].loaded_cells", "cell_calling.loaded_cells_per_sublibrary",
                    "cell_calling.expected_cells_per_sublibrary", "cell_calling.max_cells_per_sublibrary",
                    "cell_calling.cell_umi_threshold", "auto_detect.on_missing_cell_bound"):
            self.assertIn(key, message)
        with contextlib.redirect_stdout(io.StringIO()) as printed:
            source = grc.check_cell_bound(self.config(auto_detect={"on_missing_cell_bound": "warn"}),
                                          "config.yaml", "S1", log_prefix="[test]")
        self.assertEqual(source, "none")
        self.assertIn("[test] warning: library S1: no source", printed.getvalue())

    def test_config_errors_name_the_keys(self):
        config = self.config({"expected_cells_per_sublibrary": 300, "max_cells_per_sublibrary": 900})
        with self.assertRaisesRegex(pc.ConfigError, "both set"):
            grc.check_cell_bound(config, "config.yaml", "S1")
        with self.assertRaisesRegex(grc.RunContextError, "not in config key libraries"):
            grc.check_cell_bound(self.config(loaded=900), "config.yaml", "Z9")


class PublishTests(NativeCase):
    def setUp(self):
        super().setUp()
        self.config = layout_config(self.root, excluded="B1",
                                    cell_calling={"loaded_cells_per_sublibrary": 1200})
        self.path = self.build(self.config)
        self.context = grc.build_run_context(self.config, self.path, "S1")

    def publish(self, cells_by_sample):
        matrices = synthetic_matrices(self.context, cells_by_sample)
        options = contract.backend_options(self.config)
        with anndata_module(), contextlib.redirect_stdout(io.StringIO()):
            return gex_counting.publish_samples(self.context, Path(self.context.out_dir), matrices,
                                               options, {"backend": "star"})

    def test_products_summary_and_qc_record(self):
        qc = self.publish({"ctrl": knee_counts(300, 3000, seed=1), "drug": knee_counts(250, 2500, seed=2)})
        root = Path(self.context.out_dir)
        for sample in ("ctrl", "drug"):
            for name in ("DGE_filtered", "DGE_unfiltered"):
                self.assertTrue((root / sample / name / "anndata.h5ad").is_file())
        metadata = gex_counting.read_cell_metadata(root / "ctrl/DGE_filtered/cell_metadata.csv")
        self.assertEqual(len(metadata), qc["cell_calling"][0]["cells"])
        self.assertEqual(metadata["bc1_wind"].dtype, np.int64)
        self.assertEqual(set(metadata["sample"]), {"ctrl"})
        self.assertEqual(set(metadata["sublibrary"]), {"S1"})
        self.assertEqual(set(metadata["bc1_set"]), {"csm-B-R1-rank2"})
        unfiltered = gex_counting.read_cell_metadata(root / "ctrl/DGE_unfiltered/cell_metadata.csv")
        self.assertTrue((unfiltered["tscp_count"] >= 10).all())
        summary = pd.read_csv(root / "agg_sample_summary.csv")
        self.assertEqual(summary["sample"].tolist(), ["ctrl", "drug"])
        for column in ("valid_barcode_fraction", "transcriptome_map_fraction", "sequencing_saturation",
                       "loaded_cells", "loaded_cells_sample", "called_over_loaded", "cell_bound_source",
                       "barcode_space", "occupancy"):
            self.assertIn(column, summary)
        self.assertAlmostEqual(summary["valid_barcode_fraction"].iloc[0], 0.75)
        self.assertAlmostEqual(summary["sequencing_saturation"].iloc[0], 0.5)
        written = json.loads((root / "process/cell_calling_qc.json").read_text())
        self.assertEqual(written["cell_calling"][1]["sample"], "drug")
        star_qc = json.loads((root / "process/star_qc.json").read_text())
        self.assertEqual(set(star_qc["samples"]), {"ctrl", "drug"})
        bc_counts = pd.read_csv(root / "process/aw_uf_bc_counts.csv")
        self.assertTrue(set(bc_counts["in_mat"]) <= {0, 1})

    def test_failed_sample_writes_products_then_raises(self):
        with self.assertRaisesRegex(gex_counting.CellCallingFailed, r"S1/ctrl \(wells A1,A2") as caught:
            self.publish({"ctrl": np.array([12, 11, 4, 3]), "drug": knee_counts(250, 2500)})
        self.assertIn("new paths.output_dir", str(caught.exception))
        root = Path(self.context.out_dir)
        self.assertTrue((root / "ctrl/DGE_unfiltered/count_matrix.mtx").is_file())
        self.assertFalse((root / "ctrl/DGE_filtered").exists())
        self.assertTrue((root / "drug/DGE_filtered/count_matrix.mtx").is_file())
        qc = json.loads((root / "process/cell_calling_qc.json").read_text())
        self.assertEqual(qc["failures"][0]["sample"], "ctrl")


if __name__ == "__main__":
    unittest.main()
