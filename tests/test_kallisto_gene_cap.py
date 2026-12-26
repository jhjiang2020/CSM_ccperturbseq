"""Cap on molecules with many candidate genes (kallisto fractional route; DESIGN.md D22 ruling).

A molecule with more than N candidate genes (``gex_alignment.kallisto.max_genes_per_molecule``,
default 1000, 0 = off) is written to no gene: no matrix entry and no row in
``tscp_assignment.csv.gz``. Exactly N is kept. The molecule still counts in
``tscp_count`` and in the read support (``mread_count``) of its barcode, so the cell
call does not change; ``tscp_capped`` (next to ``tscp_count``) records it per barcode
and the run statistics record the cap, the number of capped molecules and their share.
With the cap off every product is byte-identical to the route before the cap
(golden hashes below were taken from the code before the change).
"""
import hashlib
import io
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd
from scipy import sparse

from scripts import gex_alignment
from scripts import gex_counting
from scripts import pipeline_config
from scripts.run_kallisto_gex import count_native

try:
    from tests import test_kallisto_backend as backend
except ImportError:
    import test_kallisto_backend as backend


GENES = ["G0", "G1", "G2", "G3", "G4"]
# Equivalence class k covers genes G0..Gk, so a molecule on class k has k + 1 candidate genes.
EC_TEXT = "0\t0\n1\t0,1\n2\t0,1,2\n3\t0,1,2,3\n4\t0,1,2,3,4\n"
LOOKUP = {"AACCGG": ("01_02_03", "1_2_3", "T", "AA_CC_GG"),
          "TTCCGG": ("01_02_03", "4_2_3", "R", "TT_CC_GG"),
          "GGCCAA": ("02_02_03", "1_2_3", "T", "GG_CC_AA")}
# (barcode, UMI, class, reads). UMIs of one barcode differ in at least two positions.
RECORDS = [("AACCGG", "AAAA", 0, 3), ("AACCGG", "CCCC", 1, 2), ("AACCGG", "GGGG", 2, 1),
           ("AACCGG", "TTTT", 3, 2), ("AACCGG", "ACGT", 4, 1),
           ("TTCCGG", "AAAA", 3, 1), ("TTCCGG", "CCCC", 0, 2),
           ("GGCCAA", "AAAA", 4, 2), ("GGCCAA", "CCCC", 3, 1)]
# Molecules per well: (candidate genes, reads).
MOLECULES = {"01_02_03": [(1, 3), (2, 2), (3, 1), (4, 2), (5, 1), (4, 1), (1, 2)],
             "02_02_03": [(5, 2), (4, 1)]}

# Products of the code before the cap (options without the key), threads 1 and 2, min_reads 1.
GOLDEN = {
    "assignment": "16f8ac2e1047d494b001cdec63e876e786de9de92efa75e118d93b6244050436",
    "data": "c385e2cd19df1dc10720755602996e1fd10b92c43a423757db8aed428c268363",
    "indices": "3010e24cc164d74ac8e8d6f57a67de5cc77479f5ce4fe5f4b5c37554444720fe",
    "indptr": "1d9e0e4797ea087399fd6f25cb4f63ead302c92da794c54853c04f21b7d41bc2",
    "obs": "351b14708ec60041b089ffd5aba50677192f7a4a4d1b3679a82e8a35e9be61f8",
}


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def reference_fixture(root):
    reference = root / "reference"
    reference.mkdir()
    (reference / "index.idx").write_bytes(b"test index")
    (reference / "t2g.txt").write_text("".join(f"tx{i}\t{gene}\n" for i, gene in enumerate(GENES)))
    features = pd.DataFrame([[f"tx{i}", gene, f"Name{i}", "human", "transcript"] for i, gene in enumerate(GENES)],
                            columns=["transcript_id", "gene_id", "gene_name", "genome", "feature_type"])
    features.to_csv(reference / "features.tsv", sep="\t", index=False)
    gex_alignment.atomic_json(reference / "reference.json", {
        "schema_version": 1, "complete": True, "workflow": "standard",
        "artifacts": {name: gex_alignment.sha256_file(reference / name)
                      for name in ("index.idx", "t2g.txt", "features.tsv")}})
    return reference


def options(cap=None, **overrides):
    result = {"gene_assignment": "fractional", "output_level": "gene", "transcript_assignment": "fractional",
              "umi_correction": "none", "cell_umi_threshold": None}
    if cap is not None:
        result["max_genes_per_molecule"] = cap
    result.update(overrides)
    return result


def run(root, opts, *, threads=1, min_reads=1, records=RECORDS):
    root.mkdir(parents=True)
    reference = reference_fixture(root)
    backend.write_bus(root / "output.bus", records)
    (root / "transcripts.txt").write_text("".join(f"tx{i}\n" for i in range(len(GENES))))
    (root / "matrix.ec").write_text(EC_TEXT)
    genes = pd.DataFrame([[gene, f"Name{i}", "human"] for i, gene in enumerate(GENES)],
                         columns=["gene_id", "gene_name", "genome"])
    result = count_native(root / "output.bus", root / "transcripts.txt", root / "matrix.ec", reference, genes,
                          dict(LOOKUP), 6, 4, root / "reads.sqlite", root / "tscp_assignment.csv", opts,
                          min_reads=min_reads, threads=threads)
    return result, (root / "tscp_assignment.csv").read_bytes()


def obs_bytes(obs):
    buffer = io.StringIO()
    obs.to_csv(buffer)
    return buffer.getvalue().encode()


def expected_matrix(cap, min_reads=1):
    """Well x gene matrix from MOLECULES: 1/k per candidate gene for molecules kept by the cap."""
    wells = sorted(MOLECULES)
    matrix = np.zeros((len(wells), len(GENES)))
    for row, well in enumerate(wells):
        for k, reads in MOLECULES[well]:
            if reads >= min_reads and (not cap or k <= cap):
                matrix[row, :k] += 1.0 / k
    return wells, matrix


class GeneCapCounterTests(unittest.TestCase):
    def run_case(self, cap, **kwargs):
        with tempfile.TemporaryDirectory() as tmp:
            return run(Path(tmp) / "r", options(cap), **kwargs)

    def test_exactly_n_is_kept_and_n_plus_one_is_capped(self):
        for cap in (3, 4):
            with self.subTest(cap=cap):
                (matrix, _, _, _, obs, stats), text = self.run_case(cap)
                wells, expected = expected_matrix(cap)
                self.assertEqual(obs.index.tolist(), wells)
                np.testing.assert_allclose(matrix.toarray(), expected, rtol=0, atol=1e-12)
                capped = {well: sum(1 for k, _ in MOLECULES[well] if k > cap) for well in wells}
                self.assertEqual(obs["tscp_capped"].tolist(), [capped[well] for well in wells])
                rows = pd.read_csv(io.BytesIO(text))
                k = np.rint(1.0 / rows["assignment_weight"]).astype(int)
                self.assertLessEqual(int(k.max()), cap)
                self.assertIn(cap, set(k))
                self.assertEqual(stats["capped_molecules"], sum(capped.values()))

    def test_cap_of_one_keeps_single_gene_molecules_only(self):
        (matrix, _, _, _, obs, stats), text = self.run_case(1)
        wells, expected = expected_matrix(1)
        np.testing.assert_allclose(matrix.toarray(), expected, rtol=0, atol=1e-12)
        self.assertTrue(np.all(matrix.data == np.rint(matrix.data)))
        rows = pd.read_csv(io.BytesIO(text))
        self.assertTrue((rows["assignment_weight"] == 1.0).all())
        self.assertEqual(len(rows), 2)
        self.assertEqual(obs["tscp_capped"].tolist(), [5, 2])
        self.assertEqual(stats["capped_molecules"], 7)

    def test_off_equals_the_route_before_the_cap(self):
        for cap in (None, 0):
            for threads in (1, 2):
                with self.subTest(cap=cap, threads=threads):
                    (matrix, _, _, _, obs, stats), text = self.run_case(cap, threads=threads)
                    self.assertEqual(sha(text), GOLDEN["assignment"])
                    self.assertEqual(sha(matrix.data.tobytes()), GOLDEN["data"])
                    self.assertEqual(sha(matrix.indices.tobytes()), GOLDEN["indices"])
                    self.assertEqual(sha(matrix.indptr.tobytes()), GOLDEN["indptr"])
                    self.assertEqual(sha(obs_bytes(obs)), GOLDEN["obs"])
                    self.assertNotIn("tscp_capped", obs.columns)
                    self.assertNotIn("capped_molecules", stats)

    def test_a_cap_above_every_molecule_changes_no_count(self):
        (off, _, _, _, obs_off, _), text_off = self.run_case(0)
        (on, _, _, _, obs_on, stats), text_on = self.run_case(1000)
        self.assertEqual(text_on, text_off)
        for name in ("data", "indices", "indptr"):
            self.assertEqual(getattr(on, name).tobytes(), getattr(off, name).tobytes())
        self.assertEqual(obs_on["tscp_capped"].tolist(), [0, 0])
        pd.testing.assert_frame_equal(obs_on.drop(columns="tscp_capped"), obs_off)
        self.assertEqual(stats["capped_molecules"], 0)

    def test_barcode_totals_include_capped_molecules(self):
        (_, _, _, _, obs_off, stats_off), _ = self.run_case(0)
        for cap in (1, 2, 3, 4, 5):
            with self.subTest(cap=cap):
                (matrix, _, _, _, obs, stats), _ = self.run_case(cap)
                self.assertEqual(obs.index.tolist(), obs_off.index.tolist())
                self.assertEqual(obs["tscp_count"].tolist(), obs_off["tscp_count"].tolist())
                self.assertEqual(obs["tscp_count"].tolist(), [7, 2])
                self.assertEqual(obs["mread_count"].tolist(), obs_off["mread_count"].tolist())
                row_sums = np.asarray(matrix.sum(axis=1)).ravel()
                np.testing.assert_allclose(row_sums + obs["tscp_capped"].to_numpy(), obs["tscp_count"], atol=1e-9)
                np.testing.assert_array_equal(obs["gene_count"], np.asarray((matrix > 0).sum(axis=1)).ravel())
                for key in ("molecules", "multigene_molecules", "assigned_read_support",
                            "molecules_below_read_threshold"):
                    self.assertEqual(stats[key], stats_off[key], key)

    def test_a_barcode_with_only_capped_molecules_stays_with_an_empty_row(self):
        (matrix, _, _, _, obs, _), _ = self.run_case(3)
        self.assertEqual(obs.loc["02_02_03", "tscp_count"], 2)
        self.assertEqual(obs.loc["02_02_03", "tscp_capped"], 2)
        self.assertEqual(obs.loc["02_02_03", "gene_count"], 0)
        self.assertEqual(obs.loc["02_02_03", "mread_count"], 3)
        self.assertEqual(matrix[obs.index.get_loc("02_02_03")].nnz, 0)

    def test_read_threshold_applies_before_the_cap_column(self):
        (_, _, _, _, obs_off, stats_off), _ = self.run_case(0, min_reads=2)
        (matrix, _, _, _, obs, stats), text = self.run_case(3, min_reads=2)
        wells, expected = expected_matrix(3, min_reads=2)
        np.testing.assert_allclose(matrix.toarray(), expected, rtol=0, atol=1e-12)
        self.assertEqual(obs["tscp_count"].tolist(), obs_off["tscp_count"].tolist())
        # Capped molecules with at least two reads: 01_02_03 (4,2); 02_02_03 (5,2).
        self.assertEqual(obs["tscp_capped"].tolist(), [1, 1])
        self.assertEqual(stats["capped_molecules"], 5)
        self.assertEqual(stats["capped_molecules_in_tscp"], 2)
        self.assertEqual(stats["molecules_below_read_threshold"], stats_off["molecules_below_read_threshold"])
        self.assertTrue((np.rint(1.0 / pd.read_csv(io.BytesIO(text))["assignment_weight"]) <= 3).all())

    def test_assignment_rows_of_kept_molecules_are_unchanged_and_in_order(self):
        (_, _, _, _, _, _), text_off = self.run_case(0)
        (_, _, _, _, _, stats), text = self.run_case(3)
        lines_off = text_off.decode().splitlines()
        kept = [line for line in lines_off[1:] if round(1.0 / float(line.rsplit(",", 1)[1])) <= 3]
        self.assertEqual(text.decode().splitlines(), [lines_off[0]] + kept)
        self.assertEqual(stats["assignment_rows"], len(kept))

    def test_capped_column_position_and_statistics(self):
        (_, _, _, _, obs, stats), _ = self.run_case(3)
        columns = obs.columns.tolist()
        self.assertEqual(columns.index("tscp_capped"), columns.index("tscp_count") + 1)
        self.assertEqual(obs["tscp_capped"].dtype, np.int64)
        self.assertEqual(stats["max_genes_per_molecule"], 3)
        self.assertEqual(stats["capped_molecules"], 5)
        self.assertEqual(stats["capped_molecules_in_tscp"], 5)
        self.assertAlmostEqual(stats["capped_molecule_share"], 5 / 9)
        (_, _, _, _, _, stats_off), _ = self.run_case(0)
        self.assertEqual(stats_off["max_genes_per_molecule"], 0)
        for key in ("capped_molecules", "capped_molecules_in_tscp", "capped_molecule_share", "assignment_rows"):
            self.assertNotIn(key, stats_off)

    def test_parallel_equals_serial_with_the_cap(self):
        (m1, _, _, _, o1, s1), t1 = self.run_case(3, threads=1)
        (m2, _, _, _, o2, s2), t2 = self.run_case(3, threads=2)
        self.assertEqual(t1, t2)
        self.assertEqual(m1.data.tobytes(), m2.data.tobytes())
        pd.testing.assert_frame_equal(o1, o2)
        self.assertEqual(s1["capped_molecules"], s2["capped_molecules"])

    def test_unique_assignment_ignores_the_cap(self):
        with tempfile.TemporaryDirectory() as tmp:
            (m0, _, _, _, o0, _), t0 = run(Path(tmp) / "a", options(0, gene_assignment="unique"))
            (m1, _, _, _, o1, s1), t1 = run(Path(tmp) / "b", options(1, gene_assignment="unique"))
        self.assertEqual(t0, t1)
        self.assertEqual(m0.data.tobytes(), m1.data.tobytes())
        pd.testing.assert_frame_equal(o0, o1)
        self.assertEqual(s1["max_genes_per_molecule"], 0)

    def test_transcript_level_skips_capped_molecules(self):
        with tempfile.TemporaryDirectory() as tmp:
            (_, _, tx_off, _, _, _), _ = run(Path(tmp) / "a", options(0, output_level="both"))
            (_, _, tx, _, obs, _), _ = run(Path(tmp) / "b", options(3, output_level="both"))
        sums_off = np.asarray(tx_off.sum(axis=1)).ravel()
        sums = np.asarray(tx.sum(axis=1)).ravel()
        np.testing.assert_allclose(sums_off - sums, obs["tscp_capped"].to_numpy(), atol=1e-9)

    # Only molecules of 4 and 5 candidate genes (classes 3 and 4), in two barcodes.
    ALL_CAPPED = [("AACCGG", "AAAA", 3, 2), ("AACCGG", "CCCC", 4, 1), ("GGCCAA", "AAAA", 4, 2)]

    def test_a_library_whose_counted_molecules_are_all_capped_names_the_cap(self):
        # Verification defect D1: the emptiness check ran before the capped barcodes were
        # taken in, so the stop blamed reference/strand/assignment settings.
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(ValueError) as caught:
                run(Path(tmp) / "a", options(2), records=self.ALL_CAPPED)
            message = str(caught.exception)
            self.assertIn("max_genes_per_molecule", message)
            self.assertIn("all 3 counted molecules", message)
            self.assertIn("more than 2 candidate genes", message)
            # The same library without the cap counts normally.
            (matrix, _, _, _, obs, _), _ = run(Path(tmp) / "b", options(0), records=self.ALL_CAPPED)
            self.assertEqual(obs["tscp_count"].tolist(), [2, 1])
            self.assertEqual(matrix.nnz, 10)

    def test_no_counted_molecule_keeps_the_old_message_with_and_without_the_cap(self):
        for cap in (0, 2):
            with self.subTest(cap=cap), tempfile.TemporaryDirectory() as tmp:
                with self.assertRaisesRegex(ValueError,
                                            r"^No gene-resolved molecules; inspect reference/strand/assignment"):
                    run(Path(tmp) / "a", options(cap), records=self.ALL_CAPPED, min_reads=5)


class GeneCapPublishTests(unittest.TestCase):
    def test_species_shares_use_gene_assigned_molecules(self):
        matrix = sparse.csr_matrix(np.array([[3.0, 1.0], [1.0, 1.0]]))
        genes = pd.DataFrame({"genome": ["human", "mouse"]})
        capped = pd.DataFrame({"tscp_count": [8, 2], "tscp_capped": [4, 0]})
        plain = pd.DataFrame({"tscp_count": [4, 2]})
        self.assertEqual(gex_counting._species(matrix, genes, capped, 0.7),
                         gex_counting._species(matrix, genes, plain, 0.7))
        self.assertEqual(gex_counting._species(matrix, genes, plain, 0.7), ["human", "multiplet"])

    def test_product_provenance_carries_the_capped_count_only_with_the_column(self):
        captured = []

        class StubAnnData:
            def __init__(self, X, obs, var):
                self.X, self.obs, self.var = X, obs, var
                self.layers, self.uns = {}, {}

            @property
            def var_names(self):
                return self.var.index

            def var_names_make_unique(self):
                pass

            def write_h5ad(self, path, convert_strings_to_categoricals=False):
                captured.append(self)
                Path(path).write_bytes(b"stub")

        stub = types.ModuleType("anndata")
        stub.AnnData = StubAnnData
        features = pd.DataFrame({"gene_id": ["A", "B"], "gene_name": ["Alpha", "Beta"], "genome": ["h", "h"],
                                 "feature_type": ["gene", "gene"], "feature_id": ["A", "B"]})
        index = pd.Index(["x", "y"], dtype=object, name="bc_wells")
        matrix = sparse.csr_matrix(np.array([[1.0, 0.0], [2.0, 3.0]]))
        with tempfile.TemporaryDirectory() as tmp, mock.patch.dict("sys.modules", {"anndata": stub}):
            gex_counting.write_product(Path(tmp) / "a", matrix, features,
                                       pd.DataFrame({"tscp_count": [3, 7], "tscp_capped": [2, 2]}, index=index),
                                       {"max_genes_per_molecule": 1000})
            gex_counting.write_product(Path(tmp) / "b", matrix, features,
                                       pd.DataFrame({"tscp_count": [1, 5]}, index=index), {"k": 1})
        self.assertEqual(captured[0].uns["gex_quantification"],
                         {"max_genes_per_molecule": 1000, "capped_molecules": 4})
        self.assertEqual(captured[1].uns["gex_quantification"], {"k": 1})


def kallisto_config(**kallisto):
    block = {"reference_dir": "/ref", **kallisto}
    return {"gex_alignment": {"backend": "kallisto", "gene_assignment": "fractional", "kallisto": block}}


class GeneCapConfigTests(unittest.TestCase):
    def test_default_off_and_valid_values(self):
        self.assertEqual(pipeline_config.kallisto_gene_cap({}), 1000)
        self.assertEqual(pipeline_config.kallisto_gene_cap(kallisto_config()), 1000)
        self.assertEqual(pipeline_config.MAX_GENES_PER_MOLECULE_DEFAULT, 1000)
        self.assertEqual(pipeline_config.MAX_GENES_PER_MOLECULE_OFF, 0)
        for value in (0, 1, 2, 100, 1000, 50000):
            with self.subTest(value=value):
                self.assertEqual(pipeline_config.kallisto_gene_cap(kallisto_config(max_genes_per_molecule=value)),
                                 value)

    def test_invalid_values_are_rejected_at_config_validation(self):
        for value in (-1, -1000, 1.5, 1000.0, "1000", "off", True, False, None, [1000], {"n": 1}):
            with self.subTest(value=value):
                config = kallisto_config(max_genes_per_molecule=value)
                with self.assertRaisesRegex(pipeline_config.ConfigError,
                                            r"gex_alignment\.kallisto\.max_genes_per_molecule.*0 to turn"):
                    pipeline_config.validate_blocks(config)
                with self.assertRaises(ValueError):
                    gex_alignment.backend_options(config)

    def test_key_outside_the_kallisto_block_is_rejected(self):
        config = kallisto_config()
        config["gex_alignment"]["max_genes_per_molecule"] = 1000
        with self.assertRaisesRegex(pipeline_config.ConfigError, "gex_alignment.kallisto"):
            pipeline_config.validate_blocks(config)

    def test_compat_v2_1_and_parity_forms_set_the_cap_off(self):
        config = kallisto_config()
        config["grna_matching"] = {"compat": "v2_1"}
        self.assertEqual(pipeline_config.kallisto_gene_cap(config), 0)
        self.assertEqual(gex_alignment.backend_options(config)["max_genes_per_molecule"], 0)
        config["gex_alignment"]["kallisto"]["max_genes_per_molecule"] = 1000
        self.assertEqual(pipeline_config.kallisto_gene_cap(config), 1000)

    def test_backend_options_carry_the_cap_for_kallisto_only(self):
        self.assertEqual(gex_alignment.backend_options(kallisto_config())["max_genes_per_molecule"], 1000)
        star = {"gex_alignment": {"backend": "star", "gene_assignment": "fractional",
                                  "kallisto": {"max_genes_per_molecule": 5}}}
        self.assertNotIn("max_genes_per_molecule", gex_alignment.backend_options(star))
        self.assertEqual(gex_alignment.gene_cap(gex_alignment.backend_options(star)), 0)
        unique = kallisto_config()
        unique["gex_alignment"]["gene_assignment"] = "unique"
        self.assertEqual(gex_alignment.gene_cap(gex_alignment.backend_options(unique)), 0)

    def test_settings_identity_changes_with_the_value_and_off_keeps_the_old_identity(self):
        def identity(config):
            return gex_alignment.canonical_sha256(gex_alignment._normalised_alignment(config))

        def before_the_cap(config):
            # The normalised block as written before the cap existed.
            normalised = gex_alignment._normalised_alignment(config)
            normalised.pop("max_genes_per_molecule", None)
            return gex_alignment.canonical_sha256(normalised)

        values = {value: identity(kallisto_config(max_genes_per_molecule=value)) for value in (0, 1, 100, 1000)}
        self.assertEqual(len(set(values.values())), 4)
        self.assertEqual(identity(kallisto_config()), values[1000])
        off = kallisto_config(max_genes_per_molecule=0)
        self.assertNotIn("max_genes_per_molecule", gex_alignment._normalised_alignment(off))
        self.assertEqual(values[0], before_the_cap(off))
        self.assertEqual(gex_alignment._normalised_alignment(kallisto_config())["max_genes_per_molecule"], 1000)
        for assignment in ("unique",):
            config = kallisto_config(max_genes_per_molecule=5)
            config["gex_alignment"]["gene_assignment"] = assignment
            self.assertNotIn("max_genes_per_molecule", gex_alignment._normalised_alignment(config))
        compat = kallisto_config()
        compat["grna_matching"] = {"compat": "v2_1"}
        self.assertEqual(identity(compat), values[0])

    def test_templates_leave_the_cap_to_its_default_so_compat_turns_it_off(self):
        # Verification defect D4: an explicit 1000 in a template beat the compat default.
        import yaml
        root = Path(__file__).resolve().parents[1]
        for name in ("config_rgupta.yaml", "config_rgupta_single.yaml", "config_rgupta_single_no_ibar.yaml"):
            with self.subTest(template=name):
                text = (root / name).read_text()
                self.assertIn("max_genes_per_molecule", text)  # documented in the template
                config = yaml.safe_load(text)
                config["gex_alignment"]["backend"] = "kallisto"
                config["gex_alignment"]["gene_assignment"] = "fractional"
                self.assertEqual(pipeline_config.kallisto_gene_cap(config), 1000)
                config["grna_matching"] = dict(config.get("grna_matching") or {}, compat="v2_1")
                self.assertEqual(pipeline_config.kallisto_gene_cap(config), 0)


class GeneCapDocumentTests(unittest.TestCase):
    """Verification defects D2 (docs part), D5 and D6."""

    ROOT = Path(__file__).resolve().parents[1]

    def text(self, name):
        return " ".join((self.ROOT / "docs" / name).read_text().split())

    def test_backend_guide_describes_the_cap(self):
        text = self.text("KALLISTO_BACKEND.md")
        self.assertIn("max_genes_per_molecule", text)
        self.assertIn("tscp_capped", text)
        self.assertIn("CONFIGURATION.md#kallisto-fractional-gene-cap", text)

    def test_row_sum_identity_is_stated_up_to_float_roundoff(self):
        for name in ("CONFIGURATION.md", "MIGRATING_TO_V3.md"):
            with self.subTest(doc=name):
                text = self.text(name)
                self.assertIn("tscp_count - tscp_capped", text)
                self.assertIn("up to float roundoff", text)

    def test_configuration_says_which_h5ad_records_the_cap_value(self):
        text = self.text("CONFIGURATION.md")
        self.assertNotIn("the h5ad products record the cap", text)
        self.assertNotIn("does not yet record the cap value", text)
        self.assertIn("gex_max_genes_per_molecule", text)
        self.assertIn("Step 1a and Step 1b h5ad products record the cap", text)


if __name__ == "__main__":
    unittest.main()
