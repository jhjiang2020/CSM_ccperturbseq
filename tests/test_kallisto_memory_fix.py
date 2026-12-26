"""Memory fixes of the native kallisto counting route; every count must stay unchanged.

1. ``matrix_from_database`` builds the matrix from typed buffers and, when the rows
   arrive in CSR order, straight into CSR. The old construction (Python lists and
   ``csr_matrix((values, (rows, columns)))``) is kept here as the reference; data,
   indices, indptr, dtypes and shape must be equal, including scipy's switch to
   64-bit indices.
2. ``count_native(..., release_inputs=True)`` empties the equivalence classes and the
   barcode lookup before the matrix build (nothing later reads them).
3. ``run_kallisto_gex.remove_scratch_files`` deletes the uncompressed kallisto input
   FASTQs after ``kallisto bus``, and refuses anything outside the step's scratch
   directory.
4. Publishing: ``layers["counts"]`` refers to the product matrix instead of a copy,
   and ``_species`` sums a one-genome matrix without a column-slice copy; written
   bytes are unchanged.
"""
import importlib.util
import os
import sqlite3
import tempfile
import types
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd
from scipy import io as sio, sparse

from scripts import gex_counting
from scripts import run_kallisto_gex

try:
    from tests import test_kallisto_backend as backend
except ImportError:
    import test_kallisto_backend as backend


def reference_matrix_from_database(connection, table, cells, n_features, integer=False):
    """The construction used before the fix (test-only reference)."""
    cell_index = {name: index for index, name in enumerate(cells)}
    rows, columns, values = [], [], []
    for well, feature, count in connection.execute(
        f"SELECT well,feature,SUM(n) FROM {table} GROUP BY well,feature ORDER BY well,feature"
    ):
        rows.append(cell_index[well])
        columns.append(feature)
        values.append(count)
    dtype = np.int64 if integer else np.float64
    if integer and any(float(value) != int(value) for value in values):
        raise ValueError("Fractional counts must not be cast to integers")
    return sparse.csr_matrix((np.array(values, dtype=dtype), (rows, columns)),
                             shape=(len(cells), n_features))


class FakeConnection:
    """Returns fixed rows whatever the query (for orders the SQL itself never produces)."""

    def __init__(self, rows):
        self.rows = list(rows)

    def execute(self, query):
        return iter(self.rows)


def counts_database(rows):
    connection = sqlite3.connect(":memory:")
    connection.execute("CREATE TABLE gene_counts (well TEXT, feature INTEGER, n REAL)")
    connection.executemany("INSERT INTO gene_counts VALUES (?,?,?)", rows)
    return connection


def synthetic_rows(seed, n_cells=50, n_features=40, n_rows=600, whole=False):
    rng = np.random.default_rng(seed)
    cells = sorted({f"{rng.integers(0, 96):02d}_{rng.integers(0, 96):02d}_{rng.integers(0, 96):02d}"
                    for _ in range(n_cells)})
    rows = []
    for _ in range(n_rows):
        weight = float(rng.integers(1, 4)) if whole else 1.0 / float(rng.integers(1, 9))
        rows.append((cells[int(rng.integers(0, len(cells)))], int(rng.integers(0, n_features)), weight))
    return cells, rows


class MatrixFromDatabaseTests(unittest.TestCase):
    def assert_same(self, new, old):
        self.assertEqual(new.format, "csr")
        self.assertEqual(type(new), type(old))
        self.assertEqual(new.shape, old.shape)
        for name in ("data", "indices", "indptr"):
            a, b = getattr(new, name), getattr(old, name)
            self.assertEqual(a.dtype, b.dtype, name)
            self.assertEqual(a.shape, b.shape, name)
            self.assertEqual(a.tobytes(), b.tobytes(), name)

    def test_equals_the_old_construction_on_synthetic_input(self):
        for seed in range(6):
            for integer in (False, True):
                with self.subTest(seed=seed, integer=integer):
                    cells, rows = synthetic_rows(seed, whole=integer)
                    connection = counts_database(rows)
                    self.assert_same(
                        gex_counting.matrix_from_database(connection, "gene_counts", cells, 40, integer=integer),
                        reference_matrix_from_database(connection, "gene_counts", cells, 40, integer=integer))

    def test_builds_csr_directly_without_a_coo_step(self):
        cells, rows = synthetic_rows(3)
        connection = counts_database(rows)

        def no_coo(self):
            raise AssertionError("COO step")

        with mock.patch.object(sparse.csr_matrix, "_coo_container", property(no_coo)):
            matrix = gex_counting.matrix_from_database(connection, "gene_counts", cells, 40)
        self.assert_same(matrix, reference_matrix_from_database(connection, "gene_counts", cells, 40))

    def test_fractional_counts_are_refused_for_integer_matrices(self):
        connection = counts_database([("a", 0, 0.5), ("a", 0, 0.25)])
        with self.assertRaisesRegex(ValueError, "Fractional counts"):
            gex_counting.matrix_from_database(connection, "gene_counts", ["a"], 2, integer=True)

    def test_empty_input(self):
        connection = counts_database([])
        for integer in (False, True):
            with self.subTest(integer=integer):
                self.assert_same(
                    gex_counting.matrix_from_database(connection, "gene_counts", ["a", "b"], 5, integer=integer),
                    reference_matrix_from_database(connection, "gene_counts", ["a", "b"], 5, integer=integer))

    def test_one_barcode(self):
        connection = counts_database([("x", 3, 0.5), ("x", 1, 1.0), ("x", 3, 0.25)])
        self.assert_same(gex_counting.matrix_from_database(connection, "gene_counts", ["x"], 4),
                         reference_matrix_from_database(connection, "gene_counts", ["x"], 4))

    def test_duplicate_table_rows_are_summed_by_the_query(self):
        rows = [("b", 1, 0.5), ("a", 2, 0.25), ("b", 1, 0.5), ("a", 0, 1.0), ("a", 2, 0.125)]
        connection = counts_database(rows)
        self.assert_same(gex_counting.matrix_from_database(connection, "gene_counts", ["a", "b"], 3),
                         reference_matrix_from_database(connection, "gene_counts", ["a", "b"], 3))

    def test_unordered_or_duplicate_result_rows_behave_as_before(self):
        cases = {
            "rows out of order": [("b", 0, 1.0), ("a", 1, 0.5), ("a", 0, 0.25)],
            "columns out of order": [("a", 2, 1.0), ("a", 0, 0.5), ("b", 1, 0.25)],
            "duplicate pair": [("a", 1, 0.5), ("a", 1, 0.25), ("b", 0, 1.0)],
            "duplicate integer pair": [("a", 1, 2.0), ("a", 1, 3.0)],
        }
        for name, rows in cases.items():
            with self.subTest(case=name):
                integer = "integer" in name
                connection = FakeConnection(rows)
                self.assert_same(
                    gex_counting.matrix_from_database(connection, "t", ["a", "b"], 3, integer=integer),
                    reference_matrix_from_database(connection, "t", ["a", "b"], 3, integer=integer))

    def test_invalid_rows_fail_as_before(self):
        for name, rows, error in [("negative column", [("a", -1, 1.0)], ValueError),
                                  ("column beyond shape", [("a", 7, 1.0)], ValueError),
                                  ("unknown barcode", [("z", 0, 1.0)], KeyError)]:
            with self.subTest(case=name):
                with self.assertRaises(error):
                    reference_matrix_from_database(FakeConnection(rows), "t", ["a"], 3)
                with self.assertRaises(error):
                    gex_counting.matrix_from_database(FakeConnection(rows), "t", ["a"], 3)

    def test_index_dtype_rule_switches_to_64_bit_above_int32(self):
        limit = np.iinfo(np.int32).max
        self.assertEqual(gex_counting._csr_index_dtype(10, 10, limit), np.int32)
        self.assertEqual(gex_counting._csr_index_dtype(10, 10, limit + 1), np.int64)
        self.assertEqual(gex_counting._csr_index_dtype(10, limit + 1, 3), np.int64)
        self.assertEqual(gex_counting._csr_index_dtype(limit + 1, 10, 3), np.int64)

    def test_64_bit_indices_match_scipy_when_the_shape_needs_them(self):
        # More than 2**31 - 1 columns makes scipy choose int64 without a huge matrix.
        n_features = 2 ** 31 + 5
        rows = [("a", 0, 0.5), ("a", n_features - 1, 0.25), ("c", 7, 1.0)]
        connection = counts_database(rows)
        new = gex_counting.matrix_from_database(connection, "gene_counts", ["a", "b", "c"], n_features)
        old = reference_matrix_from_database(connection, "gene_counts", ["a", "b", "c"], n_features)
        self.assertEqual(old.indices.dtype, np.int64)
        self.assert_same(new, old)

    def test_forced_64_bit_path_keeps_values_and_int64_dtypes(self):
        # The entry-count trigger (more than 2**31 - 1 entries) forced on a small matrix.
        cells, rows = synthetic_rows(9)
        connection = counts_database(rows)
        old = reference_matrix_from_database(connection, "gene_counts", cells, 40)
        with mock.patch.object(gex_counting, "_csr_index_dtype", return_value=np.int64):
            new = gex_counting.matrix_from_database(connection, "gene_counts", cells, 40)
        self.assertEqual(new.indices.dtype, np.int64)
        self.assertEqual(new.indptr.dtype, np.int64)
        self.assertEqual(new.shape, old.shape)
        self.assertEqual(new.data.tobytes(), old.data.tobytes())
        np.testing.assert_array_equal(new.indices, old.indices.astype(np.int64))
        np.testing.assert_array_equal(new.indptr, old.indptr.astype(np.int64))
        new.check_format(full_check=True)


class ReleaseInputsTests(unittest.TestCase):
    def run_fixture(self, root, release):
        root.mkdir()
        reference = backend.reference_fixture(root)
        bus = root / "output.bus"
        backend.write_bus(bus, backend.DEFAULT_RECORDS)
        (root / "transcripts.txt").write_text("tx1\ntx2\ntx3\n")
        (root / "matrix.ec").write_text("0\t0\n1\t0,1\n2\t0,2\n")
        lookup = {"AACCGG": ("01_02_03", "1_2_3", "T", "AA_CC_GG"),
                  "TTCCGG": ("01_02_03", "4_2_3", "R", "TT_CC_GG")}
        genes = pd.DataFrame([["A", '"Alpha"', "human"], ["B", '"Beta"', "human"]],
                             columns=["gene_id", "gene_name", "genome"])
        options = backend.NativeBusTests.options(None, gene_assignment="fractional")
        seen = []
        original = gex_counting.matrix_from_database
        read_classes = run_kallisto_gex.read_equivalence_classes
        holder = {}

        def capture_classes(*args, **kwargs):
            holder["classes"] = read_classes(*args, **kwargs)
            return holder["classes"]

        def spy(*args, **kwargs):
            seen.append((len(lookup), len(holder["classes"])))
            return original(*args, **kwargs)

        kwargs = {"release_inputs": True} if release else {}
        with mock.patch.object(gex_counting, "matrix_from_database", side_effect=spy), \
                mock.patch.object(run_kallisto_gex, "read_equivalence_classes", side_effect=capture_classes):
            result = run_kallisto_gex.count_native(
                bus, root / "transcripts.txt", root / "matrix.ec", reference, genes, lookup, 6, 4,
                root / "reads.sqlite", root / "tscp_assignment.csv", options, threads=2, **kwargs)
        return result, seen, lookup, (root / "tscp_assignment.csv").read_bytes()

    def test_classes_and_lookup_are_released_before_the_matrix_build(self):
        with tempfile.TemporaryDirectory() as tmp:
            kept, seen_kept, lookup_kept, text_kept = self.run_fixture(Path(tmp) / "kept", release=False)
            released, seen, lookup, text = self.run_fixture(Path(tmp) / "released", release=True)
        self.assertTrue(all(sizes != (0, 0) for sizes in seen_kept))
        self.assertTrue(seen and all(sizes == (0, 0) for sizes in seen), seen)
        self.assertEqual(lookup, {})
        self.assertEqual(len(lookup_kept), 2)
        self.assertEqual(text, text_kept)
        for index in (0,):
            self.assertEqual(released[index].data.tobytes(), kept[index].data.tobytes())
            self.assertEqual(released[index].indices.tobytes(), kept[index].indices.tobytes())
            self.assertEqual(released[index].indptr.tobytes(), kept[index].indptr.tobytes())
        for index in (1, 3, 4):
            pd.testing.assert_frame_equal(released[index], kept[index])
        self.assertEqual(released[5], kept[5])


class ScratchCleanupTests(unittest.TestCase):
    def test_removes_files_the_step_wrote_to_its_scratch(self):
        with tempfile.TemporaryDirectory() as scratch:
            scratch = Path(scratch)
            files = [scratch / "cdna.fastq", scratch / "tags.fastq"]
            for path in files:
                path.write_text("@r\nACGT\n+\nIIII\n")
            removed = run_kallisto_gex.remove_scratch_files(scratch, files)
            self.assertEqual(removed, 2 * len("@r\nACGT\n+\nIIII\n"))
            self.assertFalse(any(path.exists() for path in files))

    def test_refuses_paths_outside_the_scratch_directory(self):
        with tempfile.TemporaryDirectory() as scratch, tempfile.TemporaryDirectory() as other:
            scratch, other = Path(scratch), Path(other)
            outside = other / "input.fastq"
            outside.write_text("keep")
            inside = scratch / "cdna.fastq"
            inside.write_text("x")
            (scratch / "sub").mkdir()
            nested = scratch / "sub" / "tags.fastq"
            nested.write_text("x")
            link = scratch / "link.fastq"
            link.symlink_to(outside)
            hard = scratch / "hard.fastq"
            os.link(outside, hard)
            for path in (outside, scratch / ".." / other.name / "input.fastq", nested, link, hard,
                         scratch / "missing.fastq", scratch):
                with self.subTest(path=str(path)):
                    with self.assertRaisesRegex(ValueError, "refusing to delete"):
                        run_kallisto_gex.remove_scratch_files(scratch, [inside, path])
                    # Nothing is deleted when one path is refused.
                    self.assertTrue(inside.exists())
            with self.assertRaisesRegex(ValueError, "refusing to delete"):
                run_kallisto_gex.remove_scratch_files(scratch, [inside], protected=[inside])
            self.assertTrue(outside.exists() and inside.exists() and link.is_symlink())

    def test_run_counting_removes_the_kallisto_fastqs_after_bus(self):
        case = backend.DgeContractTests("test_native_kallisto_route_seals_and_combines")
        observed = []
        original = run_kallisto_gex.count_native

        def spy(bus_path, *args, **kwargs):
            scratch = Path(bus_path).parents[1]
            observed.append((sorted(p.name for p in scratch.iterdir()), kwargs.get("release_inputs")))
            return original(bus_path, *args, **kwargs)

        case.setUp()
        try:
            with mock.patch.object(run_kallisto_gex, "count_native", side_effect=spy):
                case.test_native_kallisto_route_seals_and_combines()
        finally:
            case.tearDown()
            case.doCleanups()
        self.assertEqual(len(observed), 2)
        for names, release in observed:
            self.assertNotIn("cdna.fastq", names)
            self.assertNotIn("tags.fastq", names)
            self.assertIn("bus", names)
            self.assertTrue(release)


def reference_species(gene_matrix, genes, obs, purity):
    """``_species`` before the fix (test-only reference)."""
    genomes = sorted(genes["genome"].unique())
    species_counts = np.column_stack([
        np.asarray(gene_matrix[:, genes["genome"].eq(genome).to_numpy()].sum(axis=1)).ravel()
        for genome in genomes
    ])
    fractions = species_counts / np.maximum(obs["tscp_count"].to_numpy()[:, None], 1)
    return [genomes[int(np.argmax(row))] if len(genomes) == 1 or max(row) > purity
            else "multiplet" for row in fractions]


def reference_write_product(directory, matrix, features, obs, provenance, level="gene", gene_names="symbol"):
    """``write_product`` before the fix (test-only reference; ``layers["counts"]`` is a copy)."""
    import anndata as ad

    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    matrix = matrix.tocsr()
    if matrix.shape != (len(obs), len(features)):
        raise ValueError("Matrix dimensions disagree with ordered feature/cell metadata")
    obs = obs.copy()
    obs["matrix_count"] = np.asarray(matrix.sum(axis=1)).ravel()
    obs["matrix_feature_count"] = np.asarray((matrix > 0).sum(axis=1)).ravel()
    (directory / ("all_transcripts.csv" if level == "gene" else "all_genes.csv")).unlink(missing_ok=True)
    sio.mmwrite(directory / "count_matrix.mtx", matrix)
    obs.to_csv(directory / "cell_metadata.csv")
    features.to_csv(directory / "features.csv", index=False)
    features.to_csv(directory / ("all_genes.csv" if level == "gene" else "all_transcripts.csv"),
                    index=(level == "gene"))
    var = features.copy()
    if level == "gene":
        var.index = pd.Index(np.asarray(gex_counting.gene_var_names(features, gene_names), dtype=object),
                             dtype=object, name="gene")
    else:
        var.index = pd.Index(np.asarray(var["transcript_id"], dtype=object), dtype=object, name="transcript")
    adata = ad.AnnData(X=matrix, obs=obs.copy(), var=var)
    before = list(adata.var_names)
    adata.var_names_make_unique()
    if list(adata.var_names) != before:
        raise ValueError(f"{directory}: var names were not unique after gene naming")
    gex_counting.legacy_string_frames(adata)
    adata.layers["counts"] = matrix.copy()
    adata.uns["gex_quantification"] = provenance
    adata.write_h5ad(directory / "anndata.h5ad", convert_strings_to_categoricals=False)


class NoColumnSlice(sparse.csr_matrix):
    def __getitem__(self, key):
        raise AssertionError("column-slice copy of the gene matrix")


class PublishCopiesTests(unittest.TestCase):
    def random_matrix(self, seed, shape=(300, 50)):
        rng = np.random.default_rng(seed)
        matrix = sparse.random(*shape, density=0.2, random_state=seed, format="csr")
        matrix.data = 1.0 / rng.integers(1, 1000, size=matrix.nnz)
        return matrix

    def test_one_genome_species_without_a_column_slice(self):
        matrix = self.random_matrix(4)
        genes = pd.DataFrame({"genome": ["human"] * matrix.shape[1]})
        obs = pd.DataFrame({"tscp_count": np.rint(np.asarray(matrix.sum(axis=1)).ravel()).astype(np.int64)})
        expected = reference_species(matrix, genes, obs, 0.9)
        self.assertEqual(gex_counting._species(NoColumnSlice(matrix), genes, obs, 0.9), expected)

    def test_species_sums_are_bit_identical_to_the_slice(self):
        for seed in range(5):
            matrix = self.random_matrix(seed)
            whole = np.asarray(matrix.sum(axis=1)).ravel()
            sliced = np.asarray(matrix[:, np.ones(matrix.shape[1], dtype=bool)].sum(axis=1)).ravel()
            self.assertEqual(whole.tobytes(), sliced.tobytes())
            self.assertEqual(gex_counting._genome_sums(matrix, np.ones(matrix.shape[1], dtype=bool)).tobytes(),
                             sliced.tobytes())

    def test_two_genomes_species_unchanged(self):
        matrix = self.random_matrix(7)
        genes = pd.DataFrame({"genome": ["human"] * 30 + ["mouse"] * 20})
        obs = pd.DataFrame({"tscp_count": np.rint(np.asarray(matrix.sum(axis=1)).ravel()).astype(np.int64)})
        for purity in (0.5, 0.6, 0.9):
            self.assertEqual(gex_counting._species(matrix, genes, obs, purity),
                             reference_species(matrix, genes, obs, purity))

    def test_counts_layer_refers_to_the_product_matrix(self):
        captured = {}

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
                captured["adata"] = self
                Path(path).write_bytes(b"stub")

        stub = types.ModuleType("anndata")
        stub.AnnData = StubAnnData
        features = pd.DataFrame({"gene_id": ["A", "B"], "gene_name": ["Alpha", "Beta"], "genome": ["h", "h"],
                                 "feature_type": ["gene", "gene"], "feature_id": ["A", "B"]})
        obs = pd.DataFrame({"tscp_count": [1, 5]}, index=pd.Index(["x", "y"], dtype=object, name="bc_wells"))
        matrix = sparse.csr_matrix(np.array([[1.0, 0.0], [2.0, 3.0]]))
        with tempfile.TemporaryDirectory() as tmp, mock.patch.dict("sys.modules", {"anndata": stub}):
            gex_counting.write_product(Path(tmp) / "p", matrix, features, obs, {"k": 1})
        adata = captured["adata"]
        self.assertIs(adata.layers["counts"], adata.X)

    @unittest.skipUnless(importlib.util.find_spec("anndata"), "anndata is required for the H5AD bytes")
    def test_written_files_are_byte_identical_to_the_old_writer(self):
        matrix = self.random_matrix(11, shape=(40, 6))
        features = pd.DataFrame({"gene_id": list("ABCDEF"), "gene_name": list("abcdef"), "genome": ["h"] * 6,
                                 "feature_type": ["gene"] * 6, "feature_id": list("ABCDEF")})
        obs = pd.DataFrame({"tscp_count": np.arange(40), "sample": ["S"] * 40},
                           index=pd.Index([f"bc{i:02d}" for i in range(40)], dtype=object, name="bc_wells"))
        with tempfile.TemporaryDirectory() as tmp:
            gex_counting.write_product(Path(tmp) / "new", matrix, features, obs, {"k": 1})
            reference_write_product(Path(tmp) / "old", matrix, features, obs, {"k": 1})
            for name in ("anndata.h5ad", "count_matrix.mtx", "cell_metadata.csv", "features.csv", "all_genes.csv"):
                self.assertEqual((Path(tmp) / "new" / name).read_bytes(), (Path(tmp) / "old" / name).read_bytes(),
                                 name)

    @unittest.skipUnless(importlib.util.find_spec("anndata"), "anndata is required")
    def test_real_anndata_holds_one_matrix_for_x_and_counts(self):
        import anndata
        captured = {}
        original = anndata.AnnData.write_h5ad

        def capture(self, *args, **kwargs):
            captured["adata"] = self
            return original(self, *args, **kwargs)

        matrix = self.random_matrix(12, shape=(10, 6))
        features = pd.DataFrame({"gene_id": list("ABCDEF"), "gene_name": list("abcdef"), "genome": ["h"] * 6,
                                 "feature_type": ["gene"] * 6, "feature_id": list("ABCDEF")})
        obs = pd.DataFrame({"tscp_count": np.arange(10)},
                           index=pd.Index([f"bc{i}" for i in range(10)], dtype=object, name="bc_wells"))
        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(anndata.AnnData, "write_h5ad", capture):
            gex_counting.write_product(Path(tmp) / "p", matrix, features, obs, {"k": 1})
        adata = captured["adata"]
        self.assertTrue(np.shares_memory(adata.layers["counts"].data, adata.X.data))

if __name__ == "__main__":
    unittest.main()
