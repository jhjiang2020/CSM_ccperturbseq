"""Tests of scripts/05_build_anndata.py and scripts/grna_restart.py (B2C sections 5-6).

* Unit tests (workstation): the Step 4 record checks (mismatch stops,
  --legacy-step4, stale settings and inputs), the sublibrary order check, the
  gRNA-arm stamps, check B4 stop and warn, gene names, the string helper, the
  loader's key handling, and the restart helpers (Step 1c archive, object
  replacement by link then one rename).
* End to end: `main()` on a small synthetic Step 1b (native kallisto route,
  sealed and combined) plus a synthetic Step 4 product with its record. It
  runs twice: with an AnnData stand-in (everywhere, checks the logic) and with
  the production anndata package under its default settings (skips on the
  workstation, which has no anndata; runs in the splitpipe env).
"""

import contextlib
import copy
import gzip
import importlib.util
import io
import json
import os
import pickle
import stat
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd
import yaml
from scipy import io as sio, sparse

from scripts import barcode_contract
from scripts import barcode_evidence
from scripts import barcode_layout as bl
from scripts import gex_alignment as contract
from scripts import gex_counting
from scripts import grna_io
from scripts import grna_restart
from scripts import guide_calls
from scripts import pipeline_config as pc
from scripts.combine_kallisto_gex import combine
from scripts.gex_runtime import run_counting as run_library
from scripts.run_kallisto_gex import run_counting

try:
    from tests.test_gex_run_context import (CALIBRATION, DETECTION, layout_config, write_config,
                                            write_preprocess_complete, write_reference)
    from tests.test_kallisto_backend import (DEFAULT_RECORDS, FAKE_KALLISTO, KALLISTO_GENES,
                                             reference_fixture, write_bus)
except ImportError:
    from test_gex_run_context import (CALIBRATION, DETECTION, layout_config, write_config,
                                      write_preprocess_complete, write_reference)
    from test_kallisto_backend import (DEFAULT_RECORDS, FAKE_KALLISTO, KALLISTO_GENES,
                                       reference_fixture, write_bus)
from scripts import gex_run_context as grc
from scripts import gex_stats

ROOT = Path(__file__).resolve().parents[1]
HAVE_ANNDATA = importlib.util.find_spec("anndata") is not None


def load_step5():
    spec = importlib.util.spec_from_file_location("step5_build", ROOT / "scripts/05_build_anndata.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


STEP5 = load_step5()
# The var columns of the v2.1 (legacy-input) object; native products drop
# feature_id and feature_type at Step 5 (DESIGN.md 18.2 item 5).
LEGACY_VAR_COLUMNS = ("gene_id", "gene_name", "genome")


# --------------------------------------------------------------------------
# AnnData stand-in (enough for Step 1a/1b products and Step 5)
# --------------------------------------------------------------------------


class StubAnnData:
    def __init__(self, X=None, obs=None, var=None):
        self.X = X
        self.obs = obs if obs is not None else pd.DataFrame(index=pd.Index([str(i) for i in range(X.shape[0])]))
        self.var = var if var is not None else pd.DataFrame(index=pd.Index([str(i) for i in range(X.shape[1])]))
        self.layers, self.uns, self.obsm = {}, {}, {}

    @property
    def obs_names(self):
        return self.obs.index

    @obs_names.setter
    def obs_names(self, value):
        self.obs.index = pd.Index(value)

    @property
    def var_names(self):
        return self.var.index

    @var_names.setter
    def var_names(self, value):
        self.var.index = pd.Index(value)

    @property
    def n_obs(self):
        return self.obs.shape[0]

    @property
    def n_vars(self):
        return self.var.shape[0]

    def var_names_make_unique(self):
        self.var.index = pd.Index(gex_counting.unique_gene_names(self.var.index), dtype=object)

    def obs_names_make_unique(self):
        self.obs.index = pd.Index(gex_counting.unique_gene_names(self.obs.index), dtype=object)

    def __getitem__(self, rows):
        rows = np.asarray(rows)
        out = StubAnnData(self.X[rows], self.obs.iloc[rows].copy(), self.var.copy())
        out.layers = {key: value[rows] for key, value in self.layers.items()}
        out.obsm = {key: value[rows] for key, value in self.obsm.items()}
        out.uns = dict(self.uns)
        return out

    def copy(self):
        return copy.deepcopy(self)

    def write_h5ad(self, path, convert_strings_to_categoricals=True):
        Path(path).write_bytes(pickle.dumps({"X": self.X, "obs": self.obs, "var": self.var, "layers": self.layers,
                                             "uns": self.uns, "obsm": self.obsm}))


def _stub_read(path):
    payload = pickle.loads(Path(path).read_bytes())
    adata = StubAnnData(payload["X"], payload["obs"], payload["var"])
    adata.layers, adata.uns, adata.obsm = payload["layers"], payload["uns"], payload.get("obsm", {})
    return adata


def _stub_concat(adatas, join="outer", merge=None, index_unique=None):
    out = StubAnnData(sparse.vstack([a.X for a in adatas]).tocsr(), pd.concat([a.obs for a in adatas]),
                      adatas[0].var.copy() if merge == "same" else pd.DataFrame(index=adatas[0].var.index))
    return out


STUB = types.ModuleType("anndata")
STUB.AnnData = StubAnnData
STUB.read_h5ad = _stub_read
STUB.concat = _stub_concat


@contextlib.contextmanager
def stub_anndata():
    with mock.patch.dict(sys.modules, {"anndata": STUB}):
        yield STUB


# --------------------------------------------------------------------------
# Fixture: native Step 1b (kallisto route) + synthetic Step 4 product
# --------------------------------------------------------------------------


GUIDE_ASSIGNMENT = {"dual_guide_counting_mode": True, "min_umi_threshold": 5, "multiplet_strategy": "all",
                    "min_dominance_fraction": 0.0, "umi_dedup_ibar": True, "max_umi_edits": 1,
                    "min_reads_per_umi": 1}
GRNA_MATCHING = {"max_lev_dist": 2, "max_lev_dist_ibar": 1}
REFERENCE = pd.DataFrame({
    "grna_name": ["g1", "g2", "g3", "g4"], "grna_seq": ["A" * 20, "C" * 20, "G" * 20, "T" * 20],
    "target_gene": ["T1", "T2", "T3", "T4"], "position": [1, 2, 1, 2],
    "ibar_seq": ["AAAAAA", "CCCCCC", "GGGGGG", "TTTTTT"], "pair_id": ["P1", "P1", "P2", "P2"],
    "target_combo": ["T1_T2", "T1_T2", "T3_T4", "T3_T4"]})
# (key, guide, pair, position, umi_count, umi_count_r2)
LEDGER = [("0_01_02_03", "g1", "P1", 1, 3, 2), ("0_01_02_03", "g2", "P1", 2, 3, 1),
          ("0_01_02_04", "g1", "P1", 1, 5, 1),
          ("1_01_02_03", "g1", "P1", 1, 3, 3), ("1_01_02_03", "g2", "P1", 2, 3, 0),
          ("1_05_06_07", "g3", "P2", 1, 6, 2)]
DETECTED = [("0_01_02_03", "g1"), ("0_01_02_03", "g2"), ("0_01_02_04", "g1"),
            ("1_01_02_03", "g1"), ("1_01_02_03", "g2"), ("1_05_06_07", "g3")]


def make_library(config, config_path, library, identity):
    """A native Step 1a process directory with its own FASTQ identity."""
    layout = bl.load_layout(config, config_path, library, quiet=True)
    process = contract.library_output_dir(config, config_path, library) / "process"
    process.mkdir(parents=True, exist_ok=True)
    settings = contract.settings_identity(config, config_path, library)
    bl.write_run_definition(
        process, layout, pipeline_version="3.0.0", arm="gex", decoder_profile=pc.decoder_profile(config, "gex"),
        calibration=CALIBRATION, genome_dir=str(contract.genome_dir(config, config_path)),
        reference_identity=contract.star_reference_identity(config, config_path),
        fastq_pairs=[(f"{library}_R1.fastq.gz", f"{library}_R2.fastq.gz")], fastq_identity=identity * 64,
        chunk_pairs=1_000_000, detection=DETECTION, settings_identity=settings)
    bl.write_barcode_data_csv(process, layout)
    gex_stats.update_pre_align_stats(str(process), {"number_of_reads": 200_000, "reads_valid_barcode": 150_000})
    return process, layout


def build_gex(root):
    """Sealed native Step 1a for C1 and C2 and their Step 1b combine (one cell each, 01_02_03)."""
    write_reference(root / "reference", KALLISTO_GENES)
    kallisto_reference = reference_fixture(root, "kallisto_reference")
    source = root / "bus_source"
    source.mkdir()
    write_bus(source / "output.bus", DEFAULT_RECORDS)
    (source / "transcripts.txt").write_text("tx1\ntx2\ntx3\n")
    (source / "matrix.ec").write_text("0\t0\n1\t0,1\n2\t0,2\n")
    executable = root / "kallisto"
    executable.write_text(FAKE_KALLISTO.format(source=source))
    executable.chmod(executable.stat().st_mode | stat.S_IEXEC)
    kallisto = {"gene_assignment": "fractional", "output_level": "both", "transcript_assignment": "fractional",
                "reference_dir": str(kallisto_reference), "executable": str(executable)}
    config = layout_config(root, samples={"Control": "A1:H12"}, libraries=("C1", "C2"),
                           cell_calling={"cell_umi_threshold": 1},
                           gex_alignment={"backend": "kallisto", "kallisto": kallisto},
                           guide_assignment=dict(GUIDE_ASSIGNMENT), grna_matching=dict(GRNA_MATCHING),
                           grna_structure={"grna_lengths": [20], "ibar_length": 6}, analysis_name="step5_test")
    for entry in config["libraries"]:
        entry["grna_prefix"] = f"GRNA_{entry['sublibrary_name']}"
    config["paths"]["grna_reference"] = str(root / "reference.csv")
    REFERENCE.to_csv(root / "reference.csv", index=False)
    path = write_config(root, config)
    for index, library in enumerate(("C1", "C2")):
        process, layout = make_library(config, path, library, str(index + 1))
        with gzip.open(process / "barcode_head.fastq.gz", "wt") as handle:
            for read in range(14):
                barcode, bci, primer = (("AA_CC_GG", "1_2_3", "T") if read % 2 else ("TT_CC_GG", "97_2_3", "R"))
                handle.write(f"@01_02_03__{primer}__{bci}__{barcode}__AAAA__tok__OH_@r{read}\n"
                             "ACGTACGTAC\n+\nIIIIIIIIII\n")
        write_preprocess_complete(process, library, layout, bl.read_run_definition(process)["settings_identity"])
        with contextlib.redirect_stdout(io.StringIO()):
            run_library(config, path, library, 1, run_counting)
    combine(config, path)
    return config, path


def write_step2_stats(root, config, path, *, winds_override=None):
    folder = Path(config["paths"]["output_dir"]) / "grna_barcodes"
    folder.mkdir(parents=True, exist_ok=True)
    stats = {}
    for library in ("C1", "C2"):
        layout = bl.layout_from_run_definition(contract.library_output_dir(config, path, library) / "process")
        stats[library] = {"whitelist_identity": layout.whitelist_identity,
                          "allowed_round1_winds_sha256": winds_override or barcode_contract.round1_winds_sha256(
                              layout.allowed_round1_winds())}
    (folder / "all_extraction_stats.yaml").write_text(yaml.safe_dump(stats))


IBAR_COLUMNS = list(guide_calls.IBAR_COUNT_COLUMNS)


def write_step4(config, *, positions=((0, "C1"), (1, "C2")), skipped=(), record=True, source="dedicated",
                single=False):
    """A Step 4 product of `source` (legacy dual path) with its record.

    With `single` a single-guide iBAR product instead: single-guide assignment
    rows, a guide table with the iBAR UMI counts (own = umi_count - 1, plus one
    other UMI for g1 and one unmatched UMI for g2) and no construct row.
    """
    output = Path(config["paths"]["output_dir"])
    directory = STEP5.guide_anndata.product_paths(output, source)["record"].parent
    directory.mkdir(parents=True, exist_ok=True)
    names = STEP5.guide_anndata.PRODUCT_FILE_NAMES[source]
    ledger = pd.DataFrame(LEDGER, columns=["bc_wells", "grna_name", "pair_id", "position", "umi_count",
                                           "umi_count_r2"])
    ledger["ibar_seq_corrected"] = ledger["grna_name"].map(dict(zip(REFERENCE.grna_name, REFERENCE.ibar_seq)))
    ledger["target_gene"] = ledger["grna_name"].map(dict(zip(REFERENCE.grna_name, REFERENCE.target_gene)))
    ledger["umi_count_raw"] = ledger["umi_count"]
    ledger["read_count"] = ledger["umi_count"] * 2
    grna_io.write_dataframe_gz(directory / names["counts"], ledger, sep=",", columns=list(ledger.columns))
    barcodes = sorted(ledger["bc_wells"].unique())
    guides = ["g1", "g2", "g3"]
    for key, column in (("matrix", "umi_count"), ("matrix_r2", "umi_count_r2")):
        grouped = ledger.groupby(["bc_wells", "grna_name"])[column].sum()
        rows = [barcodes.index(b) for b, _ in grouped.index]
        cols = [guides.index(g) for _, g in grouped.index]
        matrix = sparse.coo_matrix((grouped.to_numpy(), (rows, cols)), shape=(len(barcodes), len(guides)))
        sio.mmwrite(directory / names[key], matrix.tocsr())
    (directory / names["barcodes"]).write_text("\n".join(barcodes) + "\n")
    (directory / names["guides"]).write_text("\n".join(guides) + "\n")
    assignment = pd.DataFrame([
        dict(bc_wells="0_01_02_03", pair_id="P1", combo_type="singlet", detection_status="complete",
             target_combo="T1_T2", gi_pair="", pos1_grna="g1", pos1_ibar="AAAAAA", pos1_target="T1", pos1_umi=3,
             pos2_grna="g2", pos2_ibar="CCCCCC", pos2_target="T2", pos2_umi=3, inferred_pos1_grna="",
             inferred_pos1_target="", inferred_pos2_grna="", inferred_pos2_target="", n_combos=1),
        dict(bc_wells="0_01_02_04", pair_id="P1", combo_type="singlet", detection_status="inferred",
             target_combo="T1_T2", gi_pair="", pos1_grna="g1", pos1_ibar="AAAAAA", pos1_target="T1", pos1_umi=5,
             pos2_grna="", pos2_ibar="", pos2_target="", pos2_umi=0, inferred_pos1_grna="",
             inferred_pos1_target="", inferred_pos2_grna="g2", inferred_pos2_target="T2", n_combos=1),
        dict(bc_wells="1_01_02_03", pair_id="P1", combo_type="singlet", detection_status="complete",
             target_combo="T1_T2", gi_pair="", pos1_grna="g1", pos1_ibar="AAAAAA", pos1_target="T1", pos1_umi=3,
             pos2_grna="g2", pos2_ibar="CCCCCC", pos2_target="T2", pos2_umi=3, inferred_pos1_grna="",
             inferred_pos1_target="", inferred_pos2_grna="", inferred_pos2_target="", n_combos=1),
        dict(bc_wells="1_05_06_07", pair_id="P2", combo_type="singlet", detection_status="inferred",
             target_combo="T3_T4", gi_pair="", pos1_grna="g3", pos1_ibar="GGGGGG", pos1_target="T3", pos1_umi=6,
             pos2_grna="", pos2_ibar="", pos2_target="", pos2_umi=0, inferred_pos1_grna="",
             inferred_pos1_target="", inferred_pos2_grna="g4", inferred_pos2_target="T4", n_combos=1),
    ])
    if single:
        assignment = pd.DataFrame([
            dict(bc_wells=key, grna_name=guide, target_gene=dict(zip(REFERENCE.grna_name, REFERENCE.target_gene))[guide],
                 ibar_seq_corrected=dict(zip(REFERENCE.grna_name, REFERENCE.ibar_seq))[guide],
                 umi_count=umi, combo_type="multiplet" if key.endswith("_03") else "singlet",
                 n_guides=2 if key.endswith("_03") else 1)
            for key, guide, _, _, umi, _ in LEDGER if umi >= 3])
    assignment.to_csv(directory / names["assignment"], index=False)
    by_key = {(k, g): (pair, pos, umi, r2) for k, g, pair, pos, umi, r2 in LEDGER}
    guide_rows = []
    for key, guide in DETECTED:
        pair, position, umi, r2 = by_key[(key, guide)]
        guide_rows.append({column: "" for column in guide_calls.GUIDE_COLUMNS} | dict(
            bc_wells=key, sublibrary="C1" if key.startswith("0_") else "C2", sample_name="Control",
            guide_unit=f"{guide}:x", grna_name=guide, position=position, umi_count=umi, umi_count_r2=r2,
            umi_count_raw=umi, read_count=umi * 2, detection_count=umi, basis="pair_sum", construct=pair,
            status="complete" if key.endswith("_03") else "one_arm", grna_construct_class="single"))
    guides_table = pd.DataFrame(guide_rows, columns=guide_calls.GUIDE_COLUMNS)
    if single:
        guides_table = guides_table.assign(
            guide_unit=guides_table["grna_name"], basis="alone", construct="", status="",
            grna_construct_class="guides_only")
        guides_table[IBAR_COLUMNS[0]] = guides_table["umi_count"] - 1
        guides_table[IBAR_COLUMNS[1]] = (guides_table["grna_name"] == "g1").astype(int)
        guides_table[IBAR_COLUMNS[2]] = (guides_table["grna_name"] == "g2").astype(int)
        guides_table.loc[guides_table["grna_name"] == "g3", IBAR_COLUMNS[0]] += 1
    grna_io.write_dataframe_gz(directory / names["cell_guides"], guides_table, sep="\t",
                               columns=list(guides_table.columns))
    construct_rows = []
    for key, pair, status in (("0_01_02_03", "P1", "complete"), ("0_01_02_04", "P1", "one_arm"),
                              ("1_01_02_03", "P1", "complete"), ("1_05_06_07", "P2", "one_arm")):
        construct_rows.append({column: "" for column in guide_calls.CONSTRUCT_COLUMNS} | dict(
            bc_wells=key, sublibrary="C1" if key.startswith("0_") else "C2", sample_name="Control",
            construct=pair, status=status, grna_construct_class="single", pos1_umi_count=3, pos2_umi_count=0,
            detection_count=3))
    constructs = pd.DataFrame([] if single else construct_rows, columns=guide_calls.CONSTRUCT_COLUMNS)
    grna_io.write_dataframe_gz(directory / names["cell_constructs"], constructs, sep="\t",
                               columns=guide_calls.CONSTRUCT_COLUMNS)
    record_path = directory / names["record"]
    grna_io.remove_step_record(record_path)
    if record:
        grna_io.write_step_record(
            record_path, step="step4", library=None,
            settings={"source_mode": source, "compat": None,
                      "detection": {"mode": "single" if single else "legacy_dual",
                                    "rule": guide_calls.DETECTION_RULES["single" if single else "legacy_dual"],
                                    "min_umi_threshold": 5, "min_reads_per_umi": 1, "detection_count": "umi_count",
                                    "infer_missing_partner": None},
                      "collapse": {"rule": "one-hop", "max_umi_edits": 1, "umi_dedup_ibar": True,
                                   "group_columns": ["bc_wells", "grna_name"]},
                      "guide_assignment": config["guide_assignment"], "grna_matching": config["grna_matching"],
                      "reference": {"path": config["paths"]["grna_reference"],
                                    "content_sha256": grna_io.content_sha256(config["paths"]["grna_reference"])}},
            inputs={"match_files": []},
            outputs={key: directory / names[key] for key in ("assignment", "counts", "matrix", "matrix_r2",
                                                             "barcodes", "guides", "cell_guides", "cell_constructs")},
            extra={"sublibrary_positions": [list(item) for item in positions],
                   "skipped_sublibraries": list(skipped),
                   "tables": {"guides": names["cell_guides"], "constructs": names["cell_constructs"]}})
    return record_path


def run_main(path, *flags):
    with contextlib.redirect_stdout(io.StringIO()) as out:
        STEP5.main(["--config", str(path), *flags])
    return out.getvalue()


# --------------------------------------------------------------------------
# End to end
# --------------------------------------------------------------------------


class EndToEndMixin:
    """`main()` on synthetic Step 1b + Step 4 outputs; `anndata_context` picks the package."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.context = self.anndata_context()
        self.ad = self.context.__enter__()
        self.addCleanup(self.context.__exit__, None, None, None)
        self.config, self.path = build_gex(self.root)
        # DESIGN.md 18.6: one cell per library and no cell bound cannot verify the pairing (check B4
        # insufficient); Step 5 runs here under auto_detect.allow_small_input (Step 1a ran at the defaults).
        self.config["auto_detect"] = {"allow_small_input": True}
        self.path = write_config(self.root, self.config)
        self.output = Path(self.config["paths"]["output_dir"])
        write_step2_stats(self.root, self.config, self.path)
        self.record_path = write_step4(self.config)

    def read(self):
        return self.ad.read_h5ad(self.output / "combined_adata.h5ad")

    def test_object_holds_only_gex_cells_and_every_field(self):
        run_main(self.path)
        adata = self.read()
        # Rows: the two GEX-called cells; guide-positive barcodes that are not cells are not rows.
        self.assertEqual(list(adata.obs_names), ["0_01_02_03", "1_01_02_03"])
        self.assertIsNone(adata.obs.index.name)
        obs = adata.obs
        self.assertEqual(obs["sublib_index"].tolist(), [0, 1])
        self.assertEqual([str(v) for v in obs["sublibrary"]], ["C1", "C2"])
        self.assertEqual([str(v) for v in obs["sample"]], ["Control", "Control"])
        self.assertEqual(obs["grna_n_guides_detected"].tolist(), [2, 2])
        self.assertEqual(obs["grna_n_constructs"].tolist(), [1, 1])
        self.assertEqual([str(v) for v in obs["grna_construct_class"]], ["single", "single"])
        self.assertEqual(obs["grna_observed_umis"].tolist(), [6, 6])
        self.assertEqual(obs["grna_observed_umis_r2"].tolist(), [3, 3])
        self.assertEqual(obs["grna_primary_n_guides"].tolist(), [2, 2])
        self.assertEqual([str(v) for v in obs["pair_id"]], ["P1", "P1"])
        self.assertTrue(bool(obs["has_grna"].all()))
        for column in ("bc1_well", "bc2_well", "bc3_well", "tscp_count", "species"):
            self.assertIn(column, obs.columns)
        # Genes per D7 with their var columns; no counts layer.
        self.assertEqual(list(adata.var_names), ["Alpha", "Beta"])
        self.assertEqual(adata.var["gene_id"].tolist(), ["A", "B"])
        self.assertEqual(adata.var["genome"].tolist(), ["human", "human"])
        # DESIGN.md 18.2 item 5: the v2.1 index names; feature_id / feature_type dropped.
        self.assertEqual(adata.var.index.name, "gene")
        self.assertEqual(list(adata.var.columns), list(LEGACY_VAR_COLUMNS))
        self.assertNotIn("counts", adata.layers)
        # Guide matrices on one axis.
        self.assertEqual(list(adata.uns["gRNA_names"]), ["g1", "g2", "g3"])
        np.testing.assert_array_equal(adata.obsm["gRNA_counts"].toarray(), [[3, 3, 0], [3, 3, 0]])
        np.testing.assert_array_equal(adata.obsm["gRNA_counts_r2"].toarray(), [[2, 1, 0], [3, 0, 0]])
        np.testing.assert_array_equal(adata.obsm["gRNA_assignment"].toarray(), [[1, 1, 0], [1, 1, 0]])
        uns = adata.uns
        guides_path = self.output / "grna_assignment/grna_cell_guides.tsv.gz"
        calls = uns["grna_calls"]
        self.assertEqual(int(calls["version"]), 1)
        self.assertEqual(int(calls["min_umi_threshold"]), 5)
        self.assertEqual(calls["guides_path"], "grna_assignment/grna_cell_guides.tsv.gz")
        self.assertEqual(calls["guides_content_sha256"], grna_io.content_sha256(guides_path))
        self.assertEqual(calls["compat"], "")
        self.assertFalse(bool(calls["legacy_step4"]))
        self.assertIn("combo_type", list(calls["deprecated_columns"]))
        schema = uns["grna_schema"]
        self.assertEqual(int(schema["version"]), 1)
        self.assertEqual(int(schema["primary_umi_threshold"]), 5)
        self.assertEqual(schema["cache_content_sha256"],
                         grna_io.content_sha256(self.output / "grna_assignment/grna_umi_counts.csv.gz"))
        self.assertEqual(uns["grna_cell_constructs"]["cell_id"].tolist(), ["0_01_02_03", "1_01_02_03"])
        self.assertEqual(len(uns["cell_calling"]), 2)
        self.assertEqual(set(uns["cell_calling"]["sublibrary"]), {"C1", "C2"})
        self.assertIn("loaded_cells", uns["cell_loading"].columns)
        self.assertEqual(uns["barcode_detection"]["verdict"].tolist(), ["ok", "ok"])
        # DESIGN.md 18.2 item 6: thresholds in force at Step 1a (none off their defaults).
        self.assertEqual(uns["barcode_detection"]["auto_detect_overrides"].tolist(), ["{}", "{}"])
        self.assertEqual(uns["grna_arm_overlap"]["status"].tolist(), ["insufficient", "insufficient"])
        self.assertEqual(uns["grna_arm_overlap"]["insufficient_reason"].tolist(), ["no_cell_bound", "no_cell_bound"])
        self.assertEqual(uns["grna_arm_overlap"]["detected_guide_barcodes_not_called"].tolist(), [1, 1])
        overlap = uns["grna_arm_overlap"]
        self.assertNotIn("fraction_of_gex", overlap.columns)
        for column in ("share", "chance", "chance_corrected_share", "expected_overlap_by_chance",
                       # DESIGN.md 18.2 item 3: both shares, both chance figures, the judged value
                       "e_gex", "chance_gex", "n_ranked", "overlap_ranked", "share_grna", "chance_grna",
                       "e_grna", "e_judged", "min_barcodes"):
            self.assertIn(column, overlap.columns)
            self.assertTrue(np.isfinite(overlap[column].astype(float)).all(), column)
        self.assertEqual(overlap["judged_on"].tolist(), ["e_gex", "e_gex"])
        self.assertEqual(overlap["e_grna_used"].astype(bool).tolist(), [False, False])
        # Guide barcodes ranked by their guide UMIs; the B4 levels in force (DESIGN.md 18.2 items 3, 6).
        self.assertEqual([str(v) for v in overlap["ranking"]], ["guide_umis", "guide_umis"])
        self.assertEqual(overlap["min_overlap_fraction"].astype(float).tolist(), [0.3, 0.3])
        self.assertEqual(overlap["min_arm_overlap"].astype(float).tolist(), [0.5, 0.5])
        self.assertEqual(overlap["allow_small_input"].astype(bool).tolist(), [True, True])
        self.assertEqual([json.loads(str(v)) for v in uns["barcode_detection"]["step5_auto_detect_overrides"]],
                         [{"allow_small_input": True}] * 2)
        pipeline = uns["ccperturbseq_pipeline"]
        self.assertEqual(pipeline["gene_name_style"], "symbol")
        self.assertNotIn("kit", pipeline)
        self.assertEqual(set(pipeline["barcode_layout"]), {"C1", "C2"})
        self.assertEqual(uns["library_info"]["sublibrary_name"].tolist(), ["C1", "C2"])
        # Evidence tables bound by path and hash.
        evidence = uns["barcode_evidence"]
        self.assertTrue(bool(evidence["built"]))
        self.assertEqual(list(evidence["comparison_set"]), ["C1", "C2"])
        summary = evidence["summary"].set_index("sublibrary")
        for library in ("C1", "C2"):
            table_path = self.output / "barcode_evidence" / f"{library}.tsv.gz"
            self.assertEqual(summary.loc[library, "content_sha256"], grna_io.content_sha256(table_path))
            self.assertEqual(summary.loc[library, "path"], f"barcode_evidence/{library}.tsv.gz")
        c1, _ = barcode_evidence.read_table(self.output / "barcode_evidence/C1.tsv.gz")
        c2, _ = barcode_evidence.read_table(self.output / "barcode_evidence/C2.tsv.gz")
        c1, c2 = c1.set_index("bc_wells"), c2.set_index("bc_wells")
        self.assertEqual(c1.loc["01_02_03", "barcode_class"], "cell")
        self.assertEqual((c1.loc["01_02_04", "barcode_class"], c1.loc["01_02_04", "neighbour_rounds"]),
                         ("neighbour_one_round", "3"))
        self.assertEqual(c2.loc["05_06_07", "barcode_class"], "guide_detected_not_called")
        self.assertEqual(int(summary.loc["C1", "n_neighbour_one_round"]), 1)
        # The Step 5 record is last and verifies.
        record = self.output / "combined_adata.record.json"
        self.assertEqual(grna_io.verify_step_record(record), [])
        body = grna_io.read_step_record(record)["body"]
        self.assertEqual(set(body["outputs"]), {"object", "evidence_C1", "evidence_C2"})
        self.assertEqual(body["inputs"]["step4_record"]["file_sha256"], grna_io.file_sha256(self.record_path))
        leftovers = [p.name for p in self.output.rglob(".*") if p.is_file() and not p.name.startswith("._")]
        self.assertEqual(leftovers, [])
        return adata

    def test_ibar_counts_absent_in_dual_mode(self):
        run_main(self.path)
        adata = self.read()
        for column in ("grna_ibar_own_umis", "grna_ibar_other_umis", "grna_ibar_unmatched_umis"):
            self.assertNotIn(column, adata.obs.columns)
        self.assertNotIn("ibar_umis", adata.uns["grna_calls"])
        step5_record = json.loads(STEP5.resolve_plan(self.config, self.path).record_path.read_text())
        self.assertNotIn("ibar_umis", step5_record["body"]["extra"])

    def test_single_guide_ibar_counts_reach_obs_and_calls(self):
        self.config["guide_assignment"]["dual_guide_counting_mode"] = False
        self.path = write_config(self.root, self.config)
        write_step4(self.config, single=True)
        run_main(self.path)
        adata = self.read()
        obs = adata.obs
        # Cells 0_01_02_03 and 1_01_02_03: g1 (3 UMIs: 2 own, 1 other) and g2 (3: 2 own, 1 unmatched).
        self.assertEqual(obs["grna_ibar_own_umis"].tolist(), [4, 4])
        self.assertEqual(obs["grna_ibar_other_umis"].tolist(), [1, 1])
        self.assertEqual(obs["grna_ibar_unmatched_umis"].tolist(), [1, 1])
        for column in ("grna_ibar_own_umis", "grna_ibar_other_umis", "grna_ibar_unmatched_umis"):
            self.assertEqual(obs[column].dtype, np.int64, column)
        record = adata.uns["grna_calls"]["ibar_umis"]
        self.assertEqual(int(record["all"]["umis"]), 12)
        self.assertEqual(int(record["libraries"]["C1"]["own"]), 4)
        self.assertAlmostEqual(float(record["libraries"]["C2"]["other_share"]), 1 / 6, places=5)
        # The calls do not move: the same primary calls as the guide table.
        self.assertEqual(obs["grna_primary_n_guides"].tolist(), [2, 2])
        # ibar_seqs, the ninth legacy single-guide column, is categorical.
        self.assertIsInstance(obs["ibar_seqs"].dtype, pd.CategoricalDtype)
        self.assertEqual([str(v) for v in obs["ibar_seqs"]], ["AAAAAA,CCCCCC", "AAAAAA,CCCCCC"])
        step5_record = json.loads(STEP5.resolve_plan(self.config, self.path).record_path.read_text())
        self.assertEqual(step5_record["body"]["extra"]["ibar_umis"]["all"]["umis"], 12)

    def test_ibar_share_without_umis_is_null_in_the_json_record(self):
        """A library with no UMI has no share: "" in uns (HDF5 has no null), null in
        combined_adata.record.json (review round 3, code F11)."""
        self.config["guide_assignment"]["dual_guide_counting_mode"] = False
        self.path = write_config(self.root, self.config)
        write_step4(self.config, single=True)
        real = STEP5.guide_anndata.ibar_umis_record

        def with_empty_library(guides, cells):
            record = real(guides, cells)
            record["libraries"]["C9"] = {"umis": 0, "own": 0, "other": 0, "unmatched": 0,
                                         "own_share": "", "other_share": "", "unmatched_share": ""}
            return record

        with mock.patch.object(STEP5.guide_anndata, "ibar_umis_record", with_empty_library):
            run_main(self.path)
        self.assertEqual(self.read().uns["grna_calls"]["ibar_umis"]["libraries"]["C9"]["own_share"], "")
        step5_record = json.loads(STEP5.resolve_plan(self.config, self.path).record_path.read_text())
        written = step5_record["body"]["extra"]["ibar_umis"]
        self.assertIsNone(written["libraries"]["C9"]["own_share"])
        self.assertIsNone(written["libraries"]["C9"]["unmatched_share"])
        self.assertAlmostEqual(written["libraries"]["C2"]["other_share"], 1 / 6, places=5)
        self.assertEqual(written["all"]["umis"], 12)

    def test_rebuild_archives_object_evidence_and_record(self):
        run_main(self.path)
        first = (self.output / "combined_adata.h5ad").read_bytes()
        first_table = (self.output / "barcode_evidence/C1.tsv.gz").read_bytes()
        first_record = (self.output / "combined_adata.record.json").read_text()
        run_main(self.path)
        archives = list((self.output / "grna_restarts").iterdir())
        self.assertEqual(len(archives), 1)
        self.assertEqual((archives[0] / "combined_adata.h5ad").read_bytes(), first)
        self.assertEqual((archives[0] / "barcode_evidence/C1.tsv.gz").read_bytes(), first_table)
        self.assertEqual((archives[0] / "combined_adata.record.json").read_text(), first_record)
        self.assertEqual((self.output / "barcode_evidence/C1.tsv.gz").read_bytes(), first_table)
        self.assertEqual(grna_io.verify_step_record(self.output / "combined_adata.record.json"), [])

    def test_destination_writes_beside_and_replaces_nothing(self):
        target = self.root / "copy" / "standalone.h5ad"
        target.parent.mkdir()
        run_main(self.path, "--destination", str(target))
        self.assertTrue(target.is_file())
        self.assertTrue((target.parent / "standalone_barcode_evidence/C1.tsv.gz").is_file())
        self.assertEqual(grna_io.verify_step_record(target.parent / "standalone.record.json"), [])
        self.assertFalse((self.output / "combined_adata.h5ad").exists())

    def test_record_mismatch_and_missing_record_stop(self):
        ledger = self.output / "grna_assignment/grna_umi_counts.csv.gz"
        original = ledger.read_bytes()
        ledger.write_bytes(original + b"\x00")
        with self.assertRaisesRegex(STEP5.Step5Error, "does not match its outputs"):
            run_main(self.path)
        self.assertFalse((self.output / "combined_adata.h5ad").exists())
        ledger.write_bytes(original)
        self.record_path.unlink()
        with self.assertRaisesRegex(STEP5.Step5Error, "--legacy-step4"):
            run_main(self.path)

    def test_legacy_step4_is_accepted_and_recorded(self):
        self.record_path.unlink()
        run_main(self.path, "--legacy-step4")
        adata = self.read()
        self.assertTrue(bool(adata.uns["grna_calls"]["legacy_step4"]))
        self.assertEqual(adata.uns["grna_calls"]["step4_record_path"], "")
        self.assertTrue(any("--legacy-step4" in item for item in adata.uns["ccperturbseq_pipeline"]["step5_overrides"]))
        body = grna_io.read_step_record(self.output / "combined_adata.record.json")["body"]
        self.assertTrue(body["settings"]["legacy_step4"])
        self.assertIsNone(body["inputs"]["step4_record"])

    def test_legacy_step4_without_the_r2_matrix_records_no_r2_key(self):
        """DESIGN 18.5 item 7: r2_count_key is empty (stored null) when the layer is absent."""
        self.record_path.unlink()
        (self.output / "grna_assignment/grna_umi_matrix_r2.mtx").unlink()
        run_main(self.path, "--legacy-step4")
        adata = self.read()
        self.assertNotIn("gRNA_counts_r2", adata.obsm)
        self.assertEqual(adata.uns["grna_calls"]["r2_count_key"], "")

    def test_stale_settings_stop_with_named_override(self):
        config = copy.deepcopy(self.config)
        config["guide_assignment"]["min_umi_threshold"] = 4
        path = write_config(self.root, config)
        with self.assertRaisesRegex(STEP5.Step5Error, "--allow-stale-step4"):
            run_main(path)
        run_main(path, "--allow-stale-step4")
        adata = self.read()
        # The schema keeps the threshold Step 4 used, not the changed config.
        self.assertEqual(int(adata.uns["grna_schema"]["primary_umi_threshold"]), 5)
        self.assertTrue(any("--allow-stale-step4" in item
                            for item in adata.uns["ccperturbseq_pipeline"]["step5_overrides"]))

    def test_stamp_mismatch_stops(self):
        write_step2_stats(self.root, self.config, self.path, winds_override="0" * 64)
        with self.assertRaisesRegex(STEP5.Step5Error, "allowed_round1_winds_sha256"):
            run_main(self.path)

    def test_b4_stops_when_cells_carry_no_detected_guide(self):
        names = STEP5.guide_anndata.PRODUCT_FILE_NAMES["dedicated"]
        table = pd.read_csv(self.output / "grna_assignment" / names["cell_guides"], sep="\t", dtype=str,
                            keep_default_na=False)
        table = table.loc[~table["bc_wells"].str.startswith("0_01_02_03")]
        grna_io.write_dataframe_gz(self.output / "grna_assignment" / names["cell_guides"], table, sep="\t",
                                   columns=list(table.columns))
        # Re-seal the record over the changed table, so only B4 can stop the run.
        write_step4_record_only(self.config)
        # Without allow_small_input the unverifiable pairing (no cell bound) stops Step 5.
        config = copy.deepcopy(self.config)
        config.pop("auto_detect")
        with self.assertRaisesRegex(STEP5.Step5Error, "check B4"):
            run_main(write_config(self.root, config))

    def test_step5_records_its_own_thresholds_and_ranks_by_guide_umis(self):
        """DESIGN.md 18.2 item 6: keys changed only in the Step 5 config (B4 levels,
        allow_small_input) reach uns['barcode_detection'], uns['grna_arm_overlap'] and
        the record file. DESIGN.md 18.2 item 3: main passes the guide UMIs per barcode
        (row sums of the Step 4 matrix) to check B4."""
        config = copy.deepcopy(self.config)
        config["auto_detect"] = {"min_overlap_fraction": 0.2, "min_arm_overlap": 0.4, "allow_small_input": True}
        path = write_config(self.root, config)
        with mock.patch.object(STEP5, "arm_overlap", wraps=STEP5.arm_overlap) as wrapped:
            run_main(path)
        self.assertEqual(wrapped.call_args.kwargs["guide_umis"],
                         {"0_01_02_03": 6, "0_01_02_04": 5, "1_01_02_03": 6, "1_05_06_07": 6})
        adata = self.read()
        expected = {"allow_small_input": True, "min_arm_overlap": 0.4, "min_overlap_fraction": 0.2}
        detection = adata.uns["barcode_detection"]
        for value in detection["step5_auto_detect_overrides"]:
            self.assertEqual(json.loads(str(value)), expected)
        self.assertEqual([str(v) for v in detection["auto_detect_overrides"]], ["{}", "{}"])   # Step 1a at defaults
        overlap = adata.uns["grna_arm_overlap"]
        self.assertEqual(overlap["min_overlap_fraction"].astype(float).tolist(), [0.2, 0.2])
        self.assertEqual(overlap["min_arm_overlap"].astype(float).tolist(), [0.4, 0.4])
        self.assertEqual(overlap["allow_small_input"].astype(bool).tolist(), [True, True])
        extra = grna_io.read_step_record(self.output / "combined_adata.record.json")["body"]["extra"]
        self.assertEqual(extra["auto_detect_overrides"], expected)
        self.assertEqual(extra["step1a_auto_detect_overrides"], {"C1": {}, "C2": {}})

    def test_threshold_changed_after_a_reused_preprocess_reaches_the_union(self):
        """DESIGN.md 18.4 item 4: a threshold changed between a reused preprocess
        and a later Step 1a stage (here counting and cell calling of C1 rerun with
        auto_detect.on_cell_bound and min_contig_fraction changed) appears in the
        per-library union that Step 5 writes to uns['barcode_detection'] and to its
        record. Recorded only: Step 5 itself runs at the defaults (apart from
        allow_small_input, which every end-to-end run here needs for check B4)."""
        changed = copy.deepcopy(self.config)
        changed["auto_detect"] = {"on_cell_bound": "warn", "min_contig_fraction": 0.4}
        changed_path = write_config(self.root, changed)
        with contextlib.redirect_stdout(io.StringIO()):
            run_library(changed, changed_path, "C1", 1, run_counting)
            combine(changed, changed_path)
        path = write_config(self.root, self.config)
        process = contract.library_output_dir(self.config, path, "C1") / "process"
        # Preprocessing was not rerun: its run definition still holds no override.
        self.assertEqual(bl.read_run_definition(process)["detection"].get("auto_detect_overrides", {}), {})
        run_main(path)
        expected = {"min_contig_fraction": 0.4, "on_cell_bound": "warn"}
        detection = self.read().uns["barcode_detection"]
        libraries = [str(value) for value in detection["library"]]
        union = dict(zip(libraries, (json.loads(str(v)) for v in detection["auto_detect_overrides"])))
        self.assertEqual(union, {"C1": expected, "C2": {}})
        stages = dict(zip(libraries, (json.loads(str(v)) for v in detection["auto_detect_overrides_by_stage"])))
        self.assertEqual(stages["C1"].get("run_definition", {}), {})
        self.assertEqual(stages["C1"]["cell_calling"], expected)
        self.assertEqual(stages["C1"]["kallisto_complete"], expected)
        self.assertEqual([json.loads(str(v)) for v in detection["step5_auto_detect_overrides"]],
                         [{"allow_small_input": True}] * 2)
        extra = grna_io.read_step_record(self.output / "combined_adata.record.json")["body"]["extra"]
        self.assertEqual(extra["step1a_auto_detect_overrides"], {"C1": expected, "C2": {}})
        self.assertEqual(extra["auto_detect_overrides"], {"allow_small_input": True})

    def test_legacy_directory_records_cells_in_excluded_wells(self):
        """DESIGN.md 18.4 item 8 through main(): for an output directory of the old
        pipeline (vintage legacy) the cells kept in Round-1 wells the config
        excludes are counted per library, printed as a warning and recorded in
        uns['barcode_detection'] and the Step 5 record; no cell is removed. A
        native directory records nothing of the kind."""
        run_main(self.path)
        self.assertNotIn("legacy_cells_in_excluded_wells", list(self.read().uns["barcode_detection"].columns))
        extra = grna_io.read_step_record(self.output / "combined_adata.record.json")["body"]["extra"]
        self.assertNotIn("legacy_cells_in_excluded_wells", extra)
        # The live config now excludes A1 (the Round-1 well of both cells) for C1 only.
        layout = bl.layout_from_run_definition(contract.library_output_dir(self.config, self.path, "C1") / "process")
        self.assertEqual(layout.well_label(1, layout.parse_cell_key("01_02_03")[0]), "A1")
        config = copy.deepcopy(self.config)
        config["barcode_layout"]["samples"] = {"Control": "A2:H12"}
        config["libraries"][0]["excluded_round1_wells"] = {"wells": "A1", "reason": "other cell type"}
        path = write_config(self.root, config)
        with mock.patch.object(STEP5, "validate_gex", return_value=contract.LEGACY):
            out = run_main(path)
        self.assertIn("does not apply libraries[].excluded_round1_wells", out)
        self.assertIn("C1 1 (A1)", out)
        self.assertIn("C2 0 (none excluded)", out)
        adata = self.read()
        self.assertEqual(list(adata.obs_names), ["0_01_02_03", "1_01_02_03"])
        detection = adata.uns["barcode_detection"]
        self.assertEqual(dict(zip([str(v) for v in detection["library"]],
                                  [int(v) for v in detection["legacy_cells_in_excluded_wells"]])),
                         {"C1": 1, "C2": 0})
        extra = grna_io.read_step_record(self.output / "combined_adata.record.json")["body"]["extra"]
        self.assertEqual(extra["legacy_cells_in_excluded_wells"], {"C1": 1, "C2": 0})

    # --- named overrides, refused runs and optional sources -----------------

    def patch_concat(self, transform):
        """Change the concatenated GEX object as Step 5 sees it."""
        original = self.ad.concat

        def wrapper(*args, **kwargs):
            return transform(original(*args, **kwargs), original)
        return mock.patch.object(self.ad, "concat", wrapper)

    def test_library_without_cells_override_builds_the_object(self):
        def drop_c2(adata, _):
            keep = np.flatnonzero(np.asarray(adata.obs["sublibrary"].astype(object)) != "C2")
            return adata[keep].copy()
        with self.patch_concat(drop_c2):
            with self.assertRaisesRegex(STEP5.Step5Error, "--allow-library-without-cells"):
                run_main(self.path)
            run_main(self.path, "--allow-library-without-cells")
        adata = self.read()
        self.assertEqual(list(adata.obs_names), ["0_01_02_03"])
        overlap = adata.uns["grna_arm_overlap"].set_index("sublibrary")
        self.assertEqual(overlap.loc["C1", "status"], "insufficient")
        self.assertEqual(overlap.loc["C2", "status"], "skipped")
        self.assertIn("--allow-library-without-cells", overlap.loc["C2", "message"])
        self.assertTrue(any("--allow-library-without-cells" in item
                            for item in adata.uns["ccperturbseq_pipeline"]["step5_overrides"]))
        c2, _ = barcode_evidence.read_table(self.output / "barcode_evidence/C2.tsv.gz")
        self.assertNotIn("cell", set(c2["barcode_class"]))
        self.assertEqual(grna_io.verify_step_record(self.output / "combined_adata.record.json"), [])

    def test_duplicate_keys_override_builds_the_object(self):
        def duplicate_first(adata, concat):
            return concat([adata, adata[[0]].copy()], join="outer", merge="same", index_unique=None)
        with self.patch_concat(duplicate_first):
            with self.assertRaisesRegex(STEP5.Step5Error, "--allow-duplicate-keys"):
                run_main(self.path)
            run_main(self.path, "--allow-duplicate-keys")
        adata = self.read()
        names = list(adata.obs_names)
        self.assertEqual(names[:2], ["0_01_02_03", "1_01_02_03"])
        self.assertEqual(len(names), 3)
        self.assertTrue(names[2].startswith("0_01_02_03") and names[2] != "0_01_02_03")
        self.assertTrue(any("--allow-duplicate-keys" in item
                            for item in adata.uns["ccperturbseq_pipeline"]["step5_overrides"]))
        summary = adata.uns["barcode_evidence"]["summary"].set_index("sublibrary")
        self.assertEqual(int(summary.loc["C1", "n_called"]), 1)
        c1, _ = barcode_evidence.read_table(self.output / "barcode_evidence/C1.tsv.gz")
        self.assertEqual(c1.set_index("bc_wells").loc["01_02_03", "barcode_class"], "cell")
        self.assertEqual(adata.uns["grna_arm_overlap"].set_index("sublibrary").loc["C1", "n_gex"], 1)

    def test_refused_run_keeps_the_previous_record(self):
        run_main(self.path)
        record = self.output / "combined_adata.record.json"
        before = record.read_text()
        config = copy.deepcopy(self.config)
        config["guide_assignment"]["min_umi_threshold"] = 4
        path = write_config(self.root, config)
        with self.assertRaisesRegex(STEP5.Step5Error, "--allow-stale-step4"):
            run_main(path)
        self.assertEqual(record.read_text(), before)
        self.assertEqual(grna_io.verify_step_record(record), [])

    def test_failed_replacement_restores_object_tables_and_record(self):
        run_main(self.path)
        record = self.output / "combined_adata.record.json"
        before = {path: path.read_bytes() for path in (record, self.output / "combined_adata.h5ad",
                                                         self.output / "barcode_evidence/C1.tsv.gz",
                                                         self.output / "barcode_evidence/C2.tsv.gz")}
        real_replace = os.replace
        target = self.output / "combined_adata.h5ad"

        def failing_replace(source, destination):
            if Path(destination) == target:
                raise OSError("rename refused")
            return real_replace(source, destination)
        with mock.patch.object(grna_restart.os, "replace", failing_replace):
            with self.assertRaisesRegex(OSError, "rename refused"):
                run_main(self.path)
        for path, content in before.items():
            self.assertEqual(path.read_bytes(), content, path)
        self.assertEqual(grna_io.verify_step_record(record), [])
        self.assertEqual(list((self.output / "grna_restarts").iterdir()), [])
        leftovers = [p.name for p in self.output.rglob(".*") if p.is_file() and not p.name.startswith("._")]
        self.assertEqual(leftovers, [])

    def step1c_plan(self):
        """Step 5 as with gex_decontamination.step1c.enabled (the GEX fixture's settings identity predates it)."""
        original = STEP5.resolve_plan

        def resolve(*args, **kwargs):
            plan = original(*args, **kwargs)
            plan.step1c_enabled = True
            return plan
        return mock.patch.object(STEP5, "resolve_plan", resolve)

    def test_optional_source_record_is_checked(self):
        patcher = self.step1c_plan()
        patcher.start()
        self.addCleanup(patcher.stop)
        config, path = self.config, self.path
        gex_record = write_step4(config, source="gex")
        run_main(path)
        body = grna_io.read_step_record(self.output / "combined_adata.record.json")["body"]
        stamp = body["inputs"]["optional_step4_records"]["gex"]
        self.assertEqual(stamp["file_sha256"], grna_io.file_sha256(gex_record))
        self.assertIn("gRNA_counts_gex", self.read().obsm)
        # A changed product file stops the run.
        matrix = gex_record.parent / STEP5.guide_anndata.PRODUCT_FILE_NAMES["gex"]["matrix"]
        original = matrix.read_bytes()
        matrix.write_bytes(original + b"%\n")
        with self.assertRaisesRegex(STEP5.Step5Error, "grna_gex.record.json does not match its outputs"):
            run_main(path)
        matrix.write_bytes(original)
        # A product made under other settings stops unless --allow-stale-step4.
        stale = copy.deepcopy(config)
        stale["guide_assignment"]["min_umi_threshold"] = 4
        write_step4(stale, source="gex")
        with self.assertRaisesRegex(STEP5.Step5Error, "grna_gex.record.json is stale.*--allow-stale-step4"):
            run_main(path)
        run_main(path, "--allow-stale-step4")
        # A product without a record stops unless --legacy-step4.
        gex_record.unlink()
        with self.assertRaisesRegex(STEP5.Step5Error, "grna_gex.record.json.*--legacy-step4"):
            run_main(path)
        run_main(path, "--legacy-step4")
        adata = self.read()
        self.assertTrue(any("gex Step 4 product without a record" in item
                            for item in adata.uns["ccperturbseq_pipeline"]["step5_overrides"]))
        body = grna_io.read_step_record(self.output / "combined_adata.record.json")["body"]
        self.assertIsNone(body["inputs"]["optional_step4_records"]["gex"])


def write_step4_record_only(config):
    """Rewrite the record over the files on disk (as a Step 4 rerun would)."""
    names = STEP5.guide_anndata.PRODUCT_FILE_NAMES["dedicated"]
    directory = Path(config["paths"]["output_dir"]) / "grna_assignment"
    record = grna_io.read_step_record(directory / names["record"])
    body = record["body"]
    grna_io.write_step_record(directory / names["record"], step="step4", library=None, settings=body["settings"],
                              inputs=body["inputs"],
                              outputs={key: directory / Path(stamp["path"]).name
                                       for key, stamp in body["outputs"].items()},
                              extra=body["extra"])


class EndToEndStubTests(EndToEndMixin, unittest.TestCase):
    """The logic, with an AnnData stand-in for every product (runs everywhere)."""

    def anndata_context(self):
        return stub_anndata()


@unittest.skipUnless(HAVE_ANNDATA, "anndata is required to write and read the final H5AD; "
                                   "runs in the splitpipe env on the cluster")
class EndToEndAnnDataTests(EndToEndMixin, unittest.TestCase):
    """The same run under the production anndata package and its default settings."""

    def anndata_context(self):
        return contextlib.nullcontext(importlib.import_module("anndata"))

    def test_object_holds_only_gex_cells_and_every_field(self):
        adata = super().test_object_holds_only_gex_cells_and_every_field()
        for column in ("sample", "sublibrary", "grna_construct_class", "target_combo", "bc1_well"):
            self.assertIsInstance(adata.obs[column].dtype, pd.CategoricalDtype, column)
        self.assertEqual(adata.obs["grna_n_guides_detected"].dtype, np.int64)
        self.assertEqual(adata.obsm["gRNA_assignment"].dtype, np.uint8)
        import h5py
        with h5py.File(self.output / "combined_adata.h5ad", "r") as handle:
            self.assertEqual(handle["obs"].attrs["_index"], "_index")
            for column in ("target_combo", "sample", "sublibrary"):
                self.assertIn("categories", handle["obs"][column])
                self.assertIn("codes", handle["obs"][column])
            self.assertEqual(handle["X"].attrs["encoding-type"], "csr_matrix")


# --------------------------------------------------------------------------
# Unit tests
# --------------------------------------------------------------------------


class UnitCase(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.config = layout_config(self.root, libraries=("C1", "C2", "C3"), guide_assignment=dict(GUIDE_ASSIGNMENT),
                                    grna_matching=dict(GRNA_MATCHING))
        self.config["paths"]["grna_reference"] = str(self.root / "reference.csv")
        REFERENCE.to_csv(self.root / "reference.csv", index=False)
        self.path = write_config(self.root, self.config)
        self.plan = STEP5.resolve_plan(self.config, self.path)


class Step4RecordTests(UnitCase):
    def record(self, **extra):
        directory = self.root / "output/grna_assignment"
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "grna_umi_counts.csv.gz").write_text("x")
        defaults = {"sublibrary_positions": [[0, "C1"], [1, "C2"]],
                    "skipped_sublibraries": [{"position": 2, "sublibrary": "C3", "reason": "no guide arm"}]}
        defaults.update(extra)
        return grna_io.write_step_record(
            directory / "grna_dedicated.record.json", step="step4", library=None,
            settings={"source_mode": "dedicated", "guide_assignment": self.config["guide_assignment"],
                      "grna_matching": self.config["grna_matching"],
                      "reference": {"content_sha256": grna_io.content_sha256(self.root / "reference.csv")}},
            inputs={"match_files": []}, outputs={"counts": directory / "grna_umi_counts.csv.gz"}, extra=defaults)

    def test_missing_record_needs_legacy_flag(self):
        with self.assertRaisesRegex(STEP5.Step5Error, "--legacy-step4"):
            STEP5.read_step4(self.plan, STEP5.Overrides())
        overrides = STEP5.Overrides(legacy_step4=True)
        step4 = STEP5.read_step4(self.plan, overrides)
        self.assertTrue(step4.legacy)
        self.assertIsNone(step4.record)
        self.assertTrue(overrides.used[0].startswith("--legacy-step4"))
        self.assertEqual(STEP5.check_sublibrary_order(self.plan, step4)["checked"], False)

    def test_changed_output_and_wrong_source_stop(self):
        self.record()
        (self.root / "output/grna_assignment/grna_umi_counts.csv.gz").write_text("y")
        with self.assertRaisesRegex(STEP5.Step5Error, "does not match its outputs"):
            STEP5.read_step4(self.plan, STEP5.Overrides())
        self.record()
        plan = STEP5.resolve_plan(dict(self.config, gex_decontamination={"combine_with_grna_arm": {"enabled": True}}),
                                  self.path)
        (self.root / "output/grna_assignment/grna_dedicated.record.json").rename(
            self.root / "output/grna_assignment/grna_combined.record.json")
        with self.assertRaisesRegex(STEP5.Step5Error, "source combined"):
            STEP5.read_step4(plan, STEP5.Overrides())

    def test_stale_inputs_and_settings(self):
        step3 = self.root / "output/grna_matches/C1_grna_matches.record.json"
        step3.parent.mkdir(parents=True)
        (step3.parent / "m.tsv.gz").write_text("m")
        first = grna_io.write_step_record(step3, step="step3", library="C1", settings={}, inputs={},
                                          outputs={"matches": step3.parent / "m.tsv.gz"})
        record = self.record()
        record["body"]["inputs"] = {"match_files": [{"sublibrary": "C1", "record": str(step3),
                                                     "record_sha256": first["record_sha256"]}]}
        self.assertEqual(STEP5.step4_staleness(record, self.config), [])
        grna_io.write_step_record(step3, step="step3", library="C1", settings={"changed": 1}, inputs={},
                                  outputs={"matches": step3.parent / "m.tsv.gz"})
        self.assertIn("rewritten after Step 4", STEP5.step4_staleness(record, self.config)[0])
        changed = copy.deepcopy(self.config)
        changed["guide_assignment"]["legacy_anndata_metadata"] = False   # Step-5-only key
        step3.unlink()
        problems = STEP5.step4_staleness(record, changed)
        self.assertEqual(len(problems), 1)
        self.assertIn("no longer exists", problems[0])
        changed["grna_matching"]["compat"] = "v2_1"
        self.assertTrue(any("grna_matching" in p for p in STEP5.step4_staleness(record, changed)))
        (self.root / "reference.csv").write_text("grna_name\nx\n")
        self.assertTrue(any("paths.grna_reference" in p for p in STEP5.step4_staleness(record, self.config)))

    def test_sublibrary_order(self):
        self.record()
        step4 = STEP5.read_step4(self.plan, STEP5.Overrides())
        self.assertEqual(step4.guide_libraries, ["C1", "C2"])
        self.assertTrue(STEP5.check_sublibrary_order(self.plan, step4)["checked"])
        self.record(sublibrary_positions=[[0, "C2"], [1, "C1"]])
        with self.assertRaisesRegex(STEP5.Step5Error, "position 1 in config key libraries but at position 0"):
            STEP5.check_sublibrary_order(self.plan, STEP5.read_step4(self.plan, STEP5.Overrides()))
        self.record(skipped_sublibraries=[])
        with self.assertRaisesRegex(STEP5.Step5Error, r"\['C3'\].*neither saw nor"):
            STEP5.check_sublibrary_order(self.plan, STEP5.read_step4(self.plan, STEP5.Overrides()))
        self.record(sublibrary_positions=[[0, "C1"], [1, "C2"], [3, "C9"]])
        with self.assertRaisesRegex(STEP5.Step5Error, "C9.*not in config key libraries"):
            STEP5.check_sublibrary_order(self.plan, STEP5.read_step4(self.plan, STEP5.Overrides()))


class StampTests(UnitCase):
    def test_stamps(self):
        layouts = {name: bl.load_layout(self.config, self.path, name, quiet=True) for name in ("C1", "C2", "C3")}
        step4 = STEP5.Step4(guide_libraries=["C1", "C2"])
        with self.assertRaisesRegex(STEP5.Step5Error, "allowed_round1_winds_sha256 stamp"):
            STEP5.check_stamps(self.plan, layouts, contract.NATIVE, step4, STEP5.Overrides())
        legacy = STEP5.Step4(guide_libraries=["C1"], legacy=True)
        self.assertTrue(STEP5.check_stamps(self.plan, layouts, contract.NATIVE, legacy, STEP5.Overrides())["C1"]
                        .startswith("absent"))
        folder = self.root / "output/grna_barcodes"
        folder.mkdir(parents=True)
        good = {name: {"whitelist_identity": layouts[name].whitelist_identity,
                       "allowed_round1_winds_sha256": barcode_contract.round1_winds_sha256(
                           layouts[name].allowed_round1_winds())} for name in ("C1", "C2")}
        (folder / "C1_extraction_stats.yaml").write_text(yaml.safe_dump({"C1": good["C1"]}))
        (folder / "all_extraction_stats.yaml").write_text(yaml.safe_dump(good))
        self.assertEqual(STEP5.check_stamps(self.plan, layouts, contract.NATIVE, step4, STEP5.Overrides()),
                         {"C1": "match", "C2": "match"})
        bad = copy.deepcopy(good)
        bad["C2"]["whitelist_identity"] = "other"
        (folder / "all_extraction_stats.yaml").write_text(yaml.safe_dump(bad))
        with self.assertRaisesRegex(STEP5.Step5Error, "library C2: whitelist_identity"):
            STEP5.check_stamps(self.plan, layouts, contract.NATIVE, step4, STEP5.Overrides())

    def test_exchanged_step2_statistics_are_named_as_such(self):
        """DESIGN.md 18.4 item 13 (B2C 8 item 8b): when <LIB>_extraction_stats.yaml holds
        another library's statistics, the stop says so instead of reporting a missing stamp."""
        layouts = {name: bl.load_layout(self.config, self.path, name, quiet=True) for name in ("C1", "C2", "C3")}
        step4 = STEP5.Step4(guide_libraries=["C1", "C2"])
        folder = self.root / "output/grna_barcodes"
        folder.mkdir(parents=True)
        stamp = {name: {"whitelist_identity": layouts[name].whitelist_identity,
                        "allowed_round1_winds_sha256": barcode_contract.round1_winds_sha256(
                            layouts[name].allowed_round1_winds())} for name in ("C1", "C2")}
        # The per-library files of C1 and C2 exchanged; no combined file.
        (folder / "C1_extraction_stats.yaml").write_text(yaml.safe_dump({"C2": stamp["C2"]}))
        (folder / "C2_extraction_stats.yaml").write_text(yaml.safe_dump({"C1": stamp["C1"]}))
        with self.assertRaises(STEP5.Step5Error) as caught:
            STEP5.check_stamps(self.plan, layouts, contract.NATIVE, step4, STEP5.Overrides())
        message = str(caught.exception)
        self.assertIn("library C1: the Step 2 statistics", message)
        self.assertIn("C1_extraction_stats.yaml hold the statistics of C2, not of C1", message)
        self.assertIn("exchanged", message)
        self.assertNotIn("carry no allowed_round1_winds_sha256 stamp", message)
        # Only the message changed: a legacy Step 4 still records the stamp as absent.
        legacy = STEP5.Step4(guide_libraries=["C1"], legacy=True)
        self.assertTrue(STEP5.check_stamps(self.plan, layouts, contract.NATIVE, legacy, STEP5.Overrides())["C1"]
                        .startswith("absent"))
        # A combined file that holds the library still wins over the exchanged per-library file.
        (folder / "all_extraction_stats.yaml").write_text(yaml.safe_dump(stamp))
        self.assertEqual(STEP5.check_stamps(self.plan, layouts, contract.NATIVE, step4, STEP5.Overrides()),
                         {"C1": "match", "C2": "match"})


class ArmOverlapTests(UnitCase):
    """Check B4 at Step 5 (DESIGN.md 18.6): sets D and R per library, the comparison with every
    other library in both directions, the stop, the printed lines and the table columns."""

    SET_COLUMNS = tuple(f"{name}_{field}" for name in ("d", "r") for field in STEP5.B4_SET_COLUMNS)
    OLD_NUMBERS = ("e_gex", "chance_gex", "n_ranked", "overlap_ranked", "share_grna", "chance_grna", "e_grna",
                   "e_judged", "min_barcodes")

    def setUp(self):
        super().setUp()
        self.rng = np.random.default_rng(5)
        self.layouts = {name: bl.load_layout(self.config, self.path, name, quiet=True) for name in ("C1", "C2", "C3")}

    def wells(self, n, exclude=()):
        """`n` distinct random well triples of the 12 x 96 x 96 layout."""
        taken, out = set(exclude), []
        while len(out) < n:
            for row in self.rng.integers(1, [13, 97, 97], size=(2 * n, 3)):
                triple = tuple(int(x) for x in row)
                if triple not in taken:
                    taken.add(triple)
                    out.append(triple)
                    if len(out) == n:
                        break
        return out

    def keys(self, wells, position):
        return [f"{position}_{self.layouts['C1'].cell_key(*w)}" for w in wells]

    def run_b4(self, cells, detected, guide_umis=None, *, guide_libraries=("C1", "C2"), auto_detect=None,
            bounds=None, **options):
        """`cells`, `detected`: {library: keys}. Returns (table indexed by sublibrary, printout)."""
        config = copy.deepcopy(self.config)
        if auto_detect is not None:
            config["auto_detect"] = dict(auto_detect)
        plan = STEP5.resolve_plan(config, self.path)
        names = [name for name in ("C1", "C2", "C3") for _ in cells.get(name, [])]
        index = [key for name in ("C1", "C2", "C3") for key in cells.get(name, [])]
        obs = pd.DataFrame({"sublibrary": names}, index=pd.Index(index, dtype=object))
        adata = types.SimpleNamespace(obs=obs, n_obs=len(index))
        grna = {key for keys in detected.values() for key in keys}
        barcodes = grna | set(guide_umis or ())
        bounds = bounds or {name: (2000.0, "loaded_cells") for name in ("C1", "C2", "C3")}
        out = io.StringIO()
        try:
            with contextlib.redirect_stdout(out):
                table = STEP5.arm_overlap(plan, adata, self.layouts,
                                          STEP5.Step4(guide_libraries=list(guide_libraries)),
                                          grna, barcodes, guide_umis=guide_umis, cell_bounds=bounds, **options)
        finally:
            self.printed = out.getvalue()     # also when the check stops
        return table.set_index("sublibrary"), self.printed

    def two_libraries(self):
        w1 = self.wells(1500)
        w2 = self.wells(1500, exclude=w1)
        return w1, w2

    def test_library_cell_bounds_from_cell_calling_and_config(self):
        qc = {"C1": {"cell_calling": [{"cell_bound": 600, "cell_bound_source": "loaded_cells"},
                                      {"cell_bound": 400, "cell_bound_source": "loaded_cells"}]},
              "C2": {"cell_calling": [{"cell_bound": None, "cell_bound_source": "none"}]}}
        config = copy.deepcopy(self.config)
        config["libraries"][2]["loaded_cells"] = 1200
        plan = STEP5.resolve_plan(config, self.path)
        bounds = STEP5.library_cell_bounds(plan, self.layouts, qc)
        self.assertEqual(bounds["C1"], (1000.0, "loaded_cells"))   # summed over the samples
        self.assertEqual(bounds["C2"], (None, "none"))
        self.assertEqual(bounds["C3"], (1200, "loaded_cells"))     # no record: the config's bound
        self.assertEqual(STEP5.library_cell_bounds(self.plan, self.layouts, {})["C1"], (None, "none"))

    def test_correct_pairings_are_ok_and_every_column_is_written(self):
        w1, w2 = self.two_libraries()
        cells = {"C1": self.keys(w1, 0), "C2": self.keys(w2, 1)}
        detected = {"C1": cells["C1"][:1200], "C2": cells["C2"][:1100]}
        umis = {key: 20 for keys in cells.values() for key in keys[:1300]}
        table, out = self.run_b4(cells, detected, umis)
        self.assertEqual(table["status"].to_dict(), {"C1": "ok", "C2": "ok", "C3": "skipped"})
        row = table.loc["C1"]
        self.assertEqual((row["decision"], row["d_status"], row["r_status"]), ("ok", "ok", "ok"))
        self.assertEqual((row["d_n_a"], row["d_n_b"], row["d_overlap"]), (1500, 1200, 1200))
        self.assertEqual((row["cell_bound"], row["cell_bound_source"]), (2000.0, "loaded_cells"))
        self.assertEqual((row["pairing_alpha"], bool(row["old_fields_judged"])), (0.001, False))
        # Run level: C2 in both directions, C3 skipped in both (no cells, no guide arm): one notice each.
        self.assertEqual((row["run_comparisons"], row["run_best_library"]), (2, "C2"))
        self.assertAlmostEqual(row["run_level"], 0.001 / 4)
        self.assertEqual(row["run_skipped"], "C3:guide_arm_against_other_gex,C3:gex_arm_against_other_guide")
        notices = [line for line in out.splitlines() if "NOTICE: B4 C1" in line]
        self.assertEqual(len(notices), 2, out)
        for column in self.SET_COLUMNS + ("evidence_needed_log10", "cell_bound", "run_best_lift", "run_lift_ratio"):
            self.assertIn(column, table.columns)
            if not column.endswith(("status", "insufficient_reason")):
                self.assertTrue(np.isfinite(float(row[column])), column)
        # The retired fields stay, under their names, with the retired levels in force.
        for column in self.OLD_NUMBERS + ("share", "chance", "chance_corrected_share", "min_overlap_fraction",
                                          "min_arm_overlap"):
            self.assertIn(column, table.columns)
        # Plain values only after the string helper of the final object (anndata 0.12.10).
        plain = STEP5.guide_anndata.plain_frame(table.reset_index())
        for column in ("status", "decision", "d_status", "r_status", "insufficient_reason", "run_best_library",
                       "warning_reasons", "cell_bound_source"):
            self.assertEqual(plain[column].dtype, object, column)
            self.assertTrue(all(type(value) is str for value in plain[column]), column)
        for column in ("d_lift", "r_evidence_log10", "run_level", "cell_bound"):
            self.assertEqual(plain[column].dtype, np.float64, column)

    def test_wrong_pairing_stops_with_one_error_line(self):
        w1, w2 = self.two_libraries()
        other = self.wells(1200, exclude=w1 + w2)
        cells = {"C1": self.keys(w1, 0)}
        detected = {"C1": self.keys(other, 0)}
        with self.assertRaisesRegex(STEP5.Step5Error, "check B4 .*C1: error: .*do not come from the same cells") \
                as caught:
            self.run_b4(cells, detected, guide_libraries=("C1",))
        # One ERROR line per stop: the Step5Error (printed by __main__ as "ERROR: ..."); stdout
        # carries the [B4] status line but no ERROR line of its own (review round 3, code F5).
        self.assertEqual([line for line in self.printed.splitlines() if "ERROR:" in line], [], self.printed)
        stop = str(caught.exception)
        self.assertNotIn("\n", stop)
        for text in ("B4 C1", "1500 GEX cells", "evidence", "libraries[].gex_prefix", "libraries[].grna_prefix",
                     "remedy: "):
            self.assertIn(text, stop)
        # The retired share rule is recorded, not printed in the stop line.
        for text in ("retired", "e_gex", "e_grna"):
            self.assertNotIn(text, stop)
        # allow_small_input never lets an error through.
        with self.assertRaisesRegex(STEP5.Step5Error, "C1: error"):
            self.run_b4(cells, detected, guide_libraries=("C1",), auto_detect={"allow_small_input": True})

    def test_shallow_pairing_stops_unless_allow_small_input(self):
        w1, _ = self.two_libraries()
        cells = {"C1": self.keys(w1, 0)}
        detected = {"C1": cells["C1"][:2]}
        with self.assertRaisesRegex(STEP5.Step5Error, "check B4 .*C1: insufficient: .*could not be verified"):
            self.run_b4(cells, detected, guide_libraries=("C1",))
        table, out = self.run_b4(cells, detected, guide_libraries=("C1",), auto_detect={"allow_small_input": True})
        row = table.loc["C1"]
        self.assertEqual((row["status"], row["insufficient_reason"]), ("insufficient", "evidence_between_levels"))
        warning = [line for line in out.splitlines() if "WARNING: C1" in line]
        self.assertEqual(len(warning), 1, out)
        self.assertIn("could not be verified (1500 GEX cells; set D: 2 barcodes, 2 shared", warning[0])
        # No cell bound: insufficient with its own reason.
        table, _ = self.run_b4(cells, {"C1": cells["C1"][:1200]}, guide_libraries=("C1",),
                            auto_detect={"allow_small_input": True}, bounds={"C1": (None, "none")})
        self.assertEqual(table.loc["C1", "insufficient_reason"], "no_cell_bound")

    def test_swapped_guide_arms_stop_naming_the_partner(self):
        w1, w2 = self.two_libraries()
        cells = {"C1": self.keys(w1, 0), "C2": self.keys(w2, 1)}
        # Guide arms exchanged: C1's guide barcodes are C2's cells and the reverse.
        detected = {"C1": [f"0_{key[2:]}" for key in cells["C2"][:1200]],
                    "C2": [f"1_{key[2:]}" for key in cells["C1"][:1200]]}
        with self.assertRaises(STEP5.Step5Error) as caught:
            self.run_b4(cells, detected)
        self.assertIn("C1: error: B4 C1: the guide arm of C1 matches the GEX arm of C2", str(caught.exception))
        self.assertIn("C2: error: B4 C2: the guide arm of C2 matches the GEX arm of C1", str(caught.exception))
        self.assertIn("libraries[].grna_prefix of C1 and C2", str(caught.exception))
        # Each library named once (B4 sees the partner in both directions; review round 3, code F4).
        self.assertNotIn("C2, C2", str(caught.exception))
        self.assertNotIn("C1, C1", str(caught.exception))
        self.assertEqual([line for line in self.printed.splitlines() if "ERROR:" in line], [], self.printed)

    def test_set_r_ranks_every_guide_barcode_by_guide_umis(self):
        """Set R exists without a detected guide: every barcode of the count matrix, by guide UMIs."""
        w1, _ = self.two_libraries()
        cells = {"C1": self.keys(w1, 0)}
        umis = {key: 3 for key in cells["C1"][:900]} | {key: 1 for key in self.keys(self.wells(200, w1), 0)}
        table, _ = self.run_b4(cells, {"C1": []}, umis, guide_libraries=("C1",))
        row = table.loc["C1"]
        self.assertEqual((row["d_n_b"], row["d_status"]), (0, "insufficient"))
        self.assertEqual((row["r_n_b"], row["r_overlap"], row["r_status"], row["status"]), (1100, 900, "ok", "ok"))

    def test_no_guide_arm_and_library_without_cells(self):
        w1, _ = self.two_libraries()
        cells = {"C1": self.keys(w1, 0)}
        table, _ = self.run_b4(cells, {"C1": cells["C1"][:1000]}, guide_libraries=())
        row = table.loc["C1"]
        self.assertEqual((row["status"], bool(row["guide_arm"]), row["judged_on"], row["decision"]),
                         ("skipped", False, "", ""))
        for column in self.OLD_NUMBERS + ("d_lift", "r_evidence_log10", "run_comparisons"):
            self.assertTrue(np.isnan(row[column]), column)   # the check did not run: no number is invented
        # A guide arm and no GEX cell: insufficient (an empty set), or a recorded skip under
        # --allow-library-without-cells.
        detected = {"C1": cells["C1"][:1000]}
        with self.assertRaisesRegex(STEP5.Step5Error, "check B4 .*C1: insufficient"):
            self.run_b4({}, detected, guide_libraries=("C1",))
        table, _ = self.run_b4({}, detected, guide_libraries=("C1",), allow_library_without_cells=True)
        self.assertEqual((table.loc["C1", "status"], table.loc["C1", "n_gex"], table.loc["C1", "n_grna"]),
                         ("skipped", 0, 1000))


class LegacyExcludedWellsTests(UnitCase):
    """DESIGN.md 18.4 item 8: legacy Step 5 keeps the old cell call and does not
    apply libraries[].excluded_round1_wells; it prints a warning with the cells
    per library in excluded wells and returns the numbers to be recorded."""

    def setUp(self):
        super().setUp()
        # The old cell call was made over A1:A6; the live config now excludes A6 for C1.
        self.layouts = {name: bl.load_layout(self.config, self.path, name, quiet=True) for name in ("C1", "C2", "C3")}
        self.config["barcode_layout"]["samples"] = {"ctrl": "A1:A5", "drug": "A7:A12"}
        self.config["libraries"][0]["excluded_round1_wells"] = {"wells": "A6", "reason": "other cell type"}
        self.path = write_config(self.root, self.config)
        self.plan = STEP5.resolve_plan(self.config, self.path)
        layout = self.layouts["C1"]
        self.wind = {label: wind for wind, label in layout.rounds[1].label_by_wind.items()}

    def adata(self, cells):
        """`cells`: (sublibrary position, library, Round-1 label, Round-2 index)."""
        keys = [f"{position}_{self.layouts[name].cell_key(self.wind[label], w2, 1)}"
                for position, name, label, w2 in cells]
        obs = pd.DataFrame({"sublibrary": [name for _, name, _, _ in cells]}, index=pd.Index(keys, dtype=object))
        return types.SimpleNamespace(obs=obs, n_obs=len(keys), obs_names=obs.index)

    def test_counts_cells_per_library_in_excluded_wells_and_warns(self):
        adata = self.adata([(0, "C1", "A6", 1), (0, "C1", "A6", 2), (0, "C1", "A1", 1),
                            (1, "C2", "A6", 1), (2, "C3", "A2", 1)])
        printed = io.StringIO()
        with contextlib.redirect_stdout(printed):
            counts = STEP5.legacy_cells_in_excluded_wells(self.plan, adata, self.layouts, contract.LEGACY)
        # C2 does not exclude A6: its cell there is not counted.
        self.assertEqual(counts, {"C1": 2, "C2": 0, "C3": 0})
        self.assertIn("WARNING: legacy output directory", printed.getvalue())
        self.assertIn("does not apply libraries[].excluded_round1_wells", printed.getvalue())
        self.assertIn("C1 2 (A6)", printed.getvalue())
        self.assertIn("legacy_cells_in_excluded_wells", printed.getvalue())
        # A renamed duplicate key is not a cell key and is not counted.
        skip = [str(adata.obs_names[0])]
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(STEP5.legacy_cells_in_excluded_wells(self.plan, adata, self.layouts, contract.LEGACY,
                                                                  skip)["C1"], 1)

    def test_native_directory_is_not_counted_and_no_exclusion_is_silent(self):
        adata = self.adata([(0, "C1", "A6", 1)])
        printed = io.StringIO()
        with contextlib.redirect_stdout(printed):
            self.assertIsNone(STEP5.legacy_cells_in_excluded_wells(self.plan, adata, self.layouts, contract.NATIVE))
        self.assertEqual(printed.getvalue(), "")
        plain = copy.deepcopy(self.config)
        plain["libraries"][0].pop("excluded_round1_wells")
        plain["barcode_layout"]["samples"] = {"ctrl": "A1:A6", "drug": "A7:A12"}
        plan = STEP5.resolve_plan(plain, write_config(self.root, plain))
        with contextlib.redirect_stdout(printed):
            counts = STEP5.legacy_cells_in_excluded_wells(plan, adata, self.layouts, contract.LEGACY)
        self.assertEqual(counts, {"C1": 0, "C2": 0, "C3": 0})
        self.assertEqual(printed.getvalue(), "")


class PipelineMetadataTests(UnitCase):
    """uns['ccperturbseq_pipeline'] on a native config (only a barcode_layout block)."""

    def metadata(self, config, legacy_section=None, alignment_options=None):
        plan = STEP5.resolve_plan(config, self.path)
        layouts = {name: bl.load_layout(config, self.path, name, quiet=True) for name in plan.libraries}
        if legacy_section is not None:
            # A kit-style config cannot also carry barcode_layout; only the
            # recorded section is added, after the layouts are resolved.
            plan.cfg = dict(copy.deepcopy(config), splitpipe=legacy_section)
        return layouts, STEP5.pipeline_metadata(
            plan, alignment_options or {"gene_assignment": "unique", "output_level": "gene"}, layouts, contract.NATIVE,
            {"min_umi_threshold": 5}, "symbol", ["human"], STEP5.Overrides())

    def test_kallisto_gene_cap_is_recorded(self):
        fractional = {"backend": "kallisto", "gene_assignment": "fractional", "output_level": "gene",
                      "max_genes_per_molecule": 1000}
        self.assertEqual(self.metadata(self.config, alignment_options=fractional)[1]["gex_max_genes_per_molecule"], 1000)
        off = dict(fractional, max_genes_per_molecule=0)
        self.assertEqual(self.metadata(self.config, alignment_options=off)[1]["gex_max_genes_per_molecule"], 0)
        unique = dict(fractional, gene_assignment="unique")
        self.assertEqual(self.metadata(self.config, alignment_options=unique)[1]["gex_max_genes_per_molecule"], 0)
        star = dict(fractional, backend="star")
        self.assertEqual(self.metadata(self.config, alignment_options=star)[1]["gex_max_genes_per_molecule"], 0)

    def test_native_config_takes_identities_from_the_layout(self):
        self.assertNotIn("splitpipe", self.config)
        self.assertIn("barcode_layout", self.config)
        layouts, metadata = self.metadata(self.config)
        self.assertNotIn("kit", metadata)
        self.assertNotIn("chemistry", metadata)
        self.assertEqual(set(metadata["barcode_layout"]), set(layouts))
        for name, layout in layouts.items():
            self.assertEqual(metadata["barcode_layout"][name]["whitelist_identity"], layout.whitelist_identity)
            self.assertEqual(metadata["barcode_layout"][name]["layout_identity"], layout.layout_identity or "")
        # A config that still carries a splitpipe section keeps its legacy fields.
        _, metadata = self.metadata(self.config, legacy_section={"kit": "WT", "chemistry": "v3"})
        self.assertEqual((metadata["kit"], metadata["chemistry"]), ("WT", "v3"))


class GexHelperTests(UnitCase):
    def test_var_schema_is_the_same_for_native_and_legacy_inputs(self):
        """DESIGN.md 18.2 item 5: var index name `gene` and the same var columns
        whether the GEX products are native (feature_id, feature_type) or legacy."""
        native = pd.DataFrame({"gene_id": ["E1", "E2"], "gene_name": ["A", "B"], "genome": ["hg38"] * 2,
                               "feature_id": ["E1", "E2"], "feature_type": ["gene", "gene"]},
                              index=pd.Index(["A", "B"]))
        legacy = pd.DataFrame({"gene_id": ["E1", "E2"], "gene_name": ["A", "B"], "genome": ["hg38"] * 2},
                              index=pd.Index(["A_hg38", "B_hg38"], name="gene"))
        built = []
        for var in (native, legacy):
            adata = StubAnnData(sparse.csr_matrix((1, 2)), var=var.copy())
            STEP5.apply_gene_names(adata, "symbol")
            STEP5.drop_nonschema_var_columns(adata)
            STEP5.guide_anndata.plain_strings(adata)
            built.append(adata)
        for adata in built:
            self.assertEqual(adata.var.index.name, "gene")
            self.assertEqual(list(adata.var.columns), list(LEGACY_VAR_COLUMNS))
            self.assertEqual(list(adata.var_names), ["A", "B"])
            self.assertIsNone(adata.obs.index.name)
        self.assertEqual(STEP5.drop_nonschema_var_columns(built[0]), [])

    def test_detection_table_records_thresholds_in_force(self):
        """DESIGN.md 18.2 item 6: uns['barcode_detection'] carries auto_detect_overrides."""
        plan = types.SimpleNamespace(libraries=["C1"], cfg={})
        definition = {"detection": {"verdict": "ok", "enabled": True, "on_mismatch": "error", "overrides": [],
                                    "report": "x", "auto_detect_overrides": {"min_contig_fraction": 0.4}},
                      "inputs": {}}
        with mock.patch.object(STEP5.barcode_layout, "read_run_definition", return_value=definition), \
                mock.patch.object(STEP5, "library_process_dir", return_value=self.root / "none"):
            table, _, _ = STEP5.detection_table(plan, contract.NATIVE)
            legacy, _, _ = STEP5.detection_table(plan, "legacy")
        self.assertEqual(json.loads(table.loc["0", "auto_detect_overrides"]), {"min_contig_fraction": 0.4})
        self.assertEqual(table.loc["0", "on_mismatch"], "error")
        self.assertEqual(legacy.loc["0", "auto_detect_overrides"], "{}")
        self.assertEqual(table.loc["0", "step5_auto_detect_overrides"], "{}")

    def test_detection_table_records_overrides_of_a_reused_preprocess_and_of_step5(self):
        """DESIGN.md 18.2 item 6 when preprocessing is reused: the run definition still
        says {} but the STAR and cell-calling records of the rerun carry the loosened
        levels; the levels of the Step 5 config itself (B4) are recorded too."""
        process = self.root / "reused" / "process"
        process.mkdir(parents=True)
        (process / "star_alignment.json").write_text(json.dumps(
            {"status": "ok", "auto_detect_overrides": {"min_contig_fraction": 0.4}}))
        (process / "cell_calling_qc.json").write_text(json.dumps(
            {"status": "warn", "auto_detect_overrides": {"min_contig_fraction": 0.4, "on_cell_bound": "warn"}}))
        (process / "preprocess.complete.json").write_text(json.dumps({"schema": 1}))   # predates the field
        plan = types.SimpleNamespace(libraries=["C1"], cfg={"auto_detect": {
            "min_overlap_fraction": 0.2, "allow_small_input": True}})
        definition = {"detection": {"verdict": "ok", "enabled": False, "on_mismatch": "error", "overrides": [],
                                    "auto_detect_overrides": {}}, "inputs": {}}
        with mock.patch.object(STEP5.barcode_layout, "read_run_definition", return_value=definition), \
                mock.patch.object(STEP5, "library_process_dir", return_value=process):
            table, _, _ = STEP5.detection_table(plan, contract.NATIVE)
            legacy, _, _ = STEP5.detection_table(plan, "legacy")
        row = table.loc["0"]
        self.assertEqual(json.loads(row["auto_detect_overrides"]),
                         {"min_contig_fraction": 0.4, "on_cell_bound": "warn"})
        self.assertEqual(json.loads(row["auto_detect_overrides_by_stage"]), {
            "run_definition": {}, "star_alignment": {"min_contig_fraction": 0.4},
            "cell_calling": {"min_contig_fraction": 0.4, "on_cell_bound": "warn"}})
        for frame in (table, legacy):
            self.assertEqual(json.loads(frame.loc["0", "step5_auto_detect_overrides"]),
                             {"allow_small_input": True, "min_overlap_fraction": 0.2})

    def test_gene_names_final_renaming(self):
        var = pd.DataFrame({"gene_id": ["E1", "E2", "E3"], "gene_name": ["TSPAN6", "TSPAN6", ""],
                            "genome": ["hg38"] * 3}, index=pd.Index(["TSPAN6_hg38", "TSPAN6_hg38-1", "E3_hg38"]))
        adata = StubAnnData(sparse.csr_matrix((1, 3)), var=var)
        self.assertEqual(STEP5.apply_gene_names(adata, "symbol"), ("symbol", ["hg38"]))
        self.assertEqual(list(adata.var_names), ["TSPAN6", "TSPAN6-1", "E3"])
        STEP5.apply_gene_names(adata, "symbol_genome")
        self.assertEqual(list(adata.var_names), ["TSPAN6_hg38", "TSPAN6_hg38-1", "E3_hg38"])
        bare = StubAnnData(sparse.csr_matrix((1, 1)), var=pd.DataFrame(index=["X"]))
        with self.assertRaisesRegex(STEP5.Step5Error, "gex_output.gene_names"):
            STEP5.apply_gene_names(bare, "symbol")
        transcripts = StubAnnData(sparse.csr_matrix((1, 1)), var=pd.DataFrame({"transcript_id": ["t"]}, index=["t"]))
        self.assertEqual(STEP5.apply_gene_names(transcripts, "symbol")[0], "transcript")

    def write_sample(self, names, sublibraries=None, metadata=True):
        base = self.root / "output/gex_combined/Control/DGE_filtered"
        base.mkdir(parents=True, exist_ok=True)
        obs = pd.DataFrame({"bc1_well": ["A1"] * len(names), "bc2_well": ["A2"] * len(names),
                            "bc3_well": ["A3"] * len(names)}, index=pd.Index(names, name="bc_wells"))
        if sublibraries:
            obs["sublibrary"] = sublibraries
        adata = StubAnnData(sparse.csr_matrix(np.ones((len(names), 1))), obs=obs, var=pd.DataFrame(index=["g"]))
        adata.layers["counts"] = adata.X
        adata.write_h5ad(base / "anndata.h5ad")
        if metadata:
            obs.to_csv(base / "cell_metadata.csv")
        else:
            (base / "cell_metadata.csv").unlink(missing_ok=True)

    def load(self, overrides=None):
        layouts = {name: bl.load_layout(self.config, self.path, name, quiet=True) for name in ("C1", "C2")}
        info = [(0, {"sublibrary_name": "C1"}), (1, {"sublibrary_name": "C2"})]
        with contextlib.redirect_stdout(io.StringIO()):
            return STEP5.load_sample_gex(self.root / "output", "Control", info, anndata_module=STUB,
                                         overrides=overrides or STEP5.Overrides(), layouts=layouts)

    def test_loader_keys_sublibrary_and_layer(self):
        self.write_sample(["01_02_03__s1", "01_02_03__s2", "04_05_06__s2"], ["C1", "C2", "C2"])
        adata = self.load()
        self.assertEqual(list(adata.obs_names), ["0_01_02_03", "1_01_02_03", "1_04_05_06"])
        self.assertEqual(adata.obs["sublib_index"].tolist(), [0, 1, 1])
        self.assertEqual(adata.obs["sublibrary"].tolist(), ["C1", "C2", "C2"])
        self.assertNotIn("counts", adata.layers)

    def test_loader_stops_with_named_overrides(self):
        self.write_sample(["01_02_03__s1", "01_02_03__s2"], ["C1", "C1"])
        with self.assertRaisesRegex(STEP5.Step5Error, "--allow-unparsed-keys"):
            self.load()
        overrides = STEP5.Overrides(allow_unparsed_keys=True)
        self.assertEqual(list(self.load(overrides).obs_names), ["0_01_02_03"])
        self.assertTrue(overrides.used[0].startswith("--allow-unparsed-keys"))
        self.write_sample(["01_02_03__s1", "1_2_3__s1", "01_02_03"])
        with self.assertRaisesRegex(STEP5.Step5Error, "do not parse"):
            self.load()
        self.write_sample(["01_02_03__s1"], metadata=False)
        with self.assertRaisesRegex(STEP5.Step5Error, "--allow-missing-cell-metadata"):
            self.load()
        (self.root / "output/gex_combined/Control/DGE_filtered/anndata.h5ad").unlink()
        with self.assertRaisesRegex(STEP5.Step5Error, "--allow-missing-sample"):
            self.load()
        self.assertIsNone(self.load(STEP5.Overrides(allow_missing_sample=True)))


class GrnaRestartTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)

    def test_archive_step1c_moves_record_and_failed_reads(self):
        matches = self.root / "grna_matches"
        matches.mkdir()
        # The record name is grna_io's constant (the name Step 3 and Step 1c write).
        self.assertEqual(grna_restart.STEP1C_SUFFIXES[0], grna_io.MATCH_RECORD_SUFFIX)
        self.assertIn("_grna_failed.tsv.gz", grna_restart.STEP1C_SUFFIXES)
        self.assertEqual(grna_io.match_record_path(matches / "L1_grna_matches.tsv.gz", "L1").name,
                         f"L1{grna_io.MATCH_RECORD_SUFFIX}")
        names = [f"L1{grna_io.MATCH_RECORD_SUFFIX}", "L1_grna_matches.tsv.gz", "L1_grna_failed.tsv.gz",
                 "L1_matching_stats.yaml"]
        for name in names:
            (matches / name).write_text(name)
        (matches / "L2_grna_matches.record.json").write_text("other library")
        with contextlib.redirect_stdout(io.StringIO()):
            archive = grna_restart.archive_step1c(self.root, "L1")
        for name in names:
            self.assertFalse((matches / name).exists(), name)
            self.assertEqual((archive / "grna_matches" / name).read_text(), name)
        self.assertTrue((matches / "L2_grna_matches.record.json").exists())
        moves = json.loads((archive / "relocation.json").read_text())
        # The record moves first, so no record outlives the files it lists.
        self.assertTrue(moves[0]["original"].endswith(f"L1{grna_io.MATCH_RECORD_SUFFIX}"))
        self.assertIsNone(grna_restart.archive_step1c(self.root, "L3"))

    def test_link_then_one_rename(self):
        destination = self.root / "combined_adata.h5ad"
        destination.write_bytes(b"old object")
        old_inode = destination.stat().st_ino
        evidence = self.root / "barcode_evidence"
        evidence.mkdir()
        (evidence / "C1.tsv.gz").write_bytes(b"old C1")
        (evidence / "C9.tsv.gz").write_bytes(b"retired")
        staging = evidence / ".C1.tsv.gz.tok.staging"
        staging.write_bytes(b"new C1")
        obj = types.SimpleNamespace(write_h5ad=lambda path: Path(path).write_bytes(b"new object"))
        with contextlib.redirect_stdout(io.StringIO()):
            archive = grna_restart.write_anndata(obj, destination, staged=[(staging, evidence / "C1.tsv.gz")],
                                                 retire=[evidence / "C9.tsv.gz"],
                                                 archive_files={"combined_adata.record.json": "old record"})
        self.assertEqual(destination.read_bytes(), b"new object")
        self.assertEqual((archive / "combined_adata.h5ad").read_bytes(), b"old object")
        self.assertEqual((archive / "combined_adata.h5ad").stat().st_ino, old_inode)   # hard link, not a copy
        self.assertEqual((archive / "barcode_evidence/C1.tsv.gz").read_bytes(), b"old C1")
        self.assertEqual((archive / "barcode_evidence/C9.tsv.gz").read_bytes(), b"retired")
        self.assertEqual((archive / "combined_adata.record.json").read_text(), "old record")
        self.assertIn("unreadable", json.loads((archive / "annotations.json").read_text()))
        self.assertEqual((evidence / "C1.tsv.gz").read_bytes(), b"new C1")
        self.assertFalse((evidence / "C9.tsv.gz").exists())
        self.assertFalse(staging.exists())
        self.assertEqual([p.name for p in self.root.glob(".*")], [])

    def test_failed_write_leaves_the_old_object(self):
        destination = self.root / "combined_adata.h5ad"
        destination.write_bytes(b"old object")
        staging = self.root / ".x.staging"
        staging.write_bytes(b"s")

        def broken(obj, path):
            Path(path).write_bytes(b"partial")
            raise OSError("disk full")
        with self.assertRaisesRegex(OSError, "disk full"):
            grna_restart.write_anndata(object(), destination, writer=broken,
                                       staged=[(staging, self.root / "x.tsv.gz")])
        self.assertEqual(destination.read_bytes(), b"old object")
        self.assertEqual(sorted(p.name for p in self.root.iterdir()), ["combined_adata.h5ad"])

    def replacement_fixture(self):
        destination = self.root / "combined_adata.h5ad"
        destination.write_bytes(b"old object")
        evidence = self.root / "barcode_evidence"
        evidence.mkdir()
        (evidence / "C1.tsv.gz").write_bytes(b"old C1")
        (evidence / "C9.tsv.gz").write_bytes(b"retired")
        staged = [(evidence / ".C1.tsv.gz.tok.staging", evidence / "C1.tsv.gz"),
                  (evidence / ".C2.tsv.gz.tok.staging", evidence / "C2.tsv.gz")]
        for stage, _ in staged:
            stage.write_bytes(b"new")
        obj = types.SimpleNamespace(write_h5ad=lambda path: Path(path).write_bytes(b"new object"))
        return destination, evidence, staged, obj

    def assert_rolled_back(self, destination, evidence):
        self.assertEqual(destination.read_bytes(), b"old object")
        self.assertEqual(sorted(p.name for p in evidence.iterdir()), ["C1.tsv.gz", "C9.tsv.gz"])
        self.assertEqual((evidence / "C1.tsv.gz").read_bytes(), b"old C1")
        self.assertEqual((evidence / "C9.tsv.gz").read_bytes(), b"retired")
        self.assertEqual(sorted(p.name for p in self.root.iterdir()), ["barcode_evidence", "combined_adata.h5ad",
                                                                       "grna_restarts"])
        self.assertEqual(list((self.root / "grna_restarts").iterdir()), [])

    def test_failed_archive_link_removes_temporary_and_staging(self):
        destination, evidence, staged, obj = self.replacement_fixture()
        with mock.patch.object(grna_restart, "_link_or_copy", side_effect=OSError("quota exceeded")):
            with contextlib.redirect_stdout(io.StringIO()), self.assertRaisesRegex(OSError, "quota"):
                grna_restart.write_anndata(obj, destination, staged=staged, retire=[evidence / "C9.tsv.gz"])
        self.assert_rolled_back(destination, evidence)

    def test_failed_final_rename_restores_companions(self):
        destination, evidence, staged, obj = self.replacement_fixture()
        real_replace = os.replace

        def failing_replace(source, target):
            if Path(target) == destination:
                raise OSError("rename refused")
            return real_replace(source, target)
        with mock.patch.object(grna_restart.os, "replace", failing_replace):
            with contextlib.redirect_stdout(io.StringIO()), self.assertRaisesRegex(OSError, "rename refused"):
                grna_restart.write_anndata(obj, destination, staged=staged, retire=[evidence / "C9.tsv.gz"],
                                           archive_files={"combined_adata.record.json": "old record"})
        self.assert_rolled_back(destination, evidence)

    def test_first_write_needs_no_archive(self):
        obj = types.SimpleNamespace(write_h5ad=lambda path: Path(path).write_bytes(b"new"))
        self.assertIsNone(grna_restart.write_anndata(obj, self.root / "out.h5ad"))
        self.assertFalse((self.root / "grna_restarts").exists())


if __name__ == "__main__":
    unittest.main()
