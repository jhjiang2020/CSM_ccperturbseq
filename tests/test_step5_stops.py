"""Negative tests for Step 5 stops that had none (B2C section 8 item 8; section 6.3).

* missing well metadata stops, naming --allow-missing-well-metadata, and the
  override builds the sample and is recorded;
* samples that do not share one gene table (var index or var['gene_id']) stop;
* a Step 1b combined marker whose (position, sublibrary) list differs from the
  config's libraries[] order stops (gex_alignment.validate_combined, called by
  Step 5's validate_gex).
"""

import contextlib
import io
import json
import unittest
from unittest import mock

import numpy as np
import pandas as pd
from scipy import sparse

from scripts import barcode_layout as bl
from scripts import gex_alignment as contract

try:
    from tests.test_step5_build import STEP5, STUB, StubAnnData, UnitCase
except ImportError:
    from test_step5_build import STEP5, STUB, StubAnnData, UnitCase


class WellMetadataStopTests(UnitCase):
    def write_sample_without_wells(self, names):
        base = self.root / "output/gex_combined/Control/DGE_filtered"
        base.mkdir(parents=True, exist_ok=True)
        obs = pd.DataFrame({"tscp_count": [10] * len(names)}, index=pd.Index(names, name="bc_wells"))
        adata = StubAnnData(sparse.csr_matrix(np.ones((len(names), 1))), obs=obs, var=pd.DataFrame(index=["g"]))
        adata.write_h5ad(base / "anndata.h5ad")
        obs.to_csv(base / "cell_metadata.csv")

    def load(self, overrides):
        layouts = {name: bl.load_layout(self.config, self.path, name, quiet=True) for name in ("C1", "C2")}
        info = [(0, {"sublibrary_name": "C1"}), (1, {"sublibrary_name": "C2"})]
        with contextlib.redirect_stdout(io.StringIO()):
            return STEP5.load_sample_gex(self.root / "output", "Control", info, anndata_module=STUB,
                                         overrides=overrides, layouts=layouts)

    def test_missing_well_columns_stop_with_named_override(self):
        self.write_sample_without_wells(["01_02_03__s1"])
        with self.assertRaisesRegex(STEP5.Step5Error, "--allow-missing-well-metadata"):
            self.load(STEP5.Overrides())
        overrides = STEP5.Overrides(allow_missing_well_metadata=True)
        adata = self.load(overrides)
        self.assertEqual(list(adata.obs_names), ["0_01_02_03"])
        self.assertTrue(overrides.used[0].startswith("--allow-missing-well-metadata"))


class GeneTableStopTests(unittest.TestCase):
    @staticmethod
    def sample(names, gene_ids):
        var = pd.DataFrame({"gene_id": gene_ids}, index=pd.Index(names))
        return StubAnnData(sparse.csr_matrix((1, len(names))), var=var)

    def test_samples_must_share_one_gene_table(self):
        first = self.sample(["A", "B"], ["E1", "E2"])
        STEP5.check_gene_tables([("Control", first), ("Treatment", self.sample(["A", "B"], ["E1", "E2"]))])
        with self.assertRaisesRegex(STEP5.Step5Error, "share one gene table"):
            STEP5.check_gene_tables([("Control", first), ("Treatment", self.sample(["B", "A"], ["E2", "E1"]))])
        with self.assertRaisesRegex(STEP5.Step5Error, r"var\['gene_id'\] of sample Treatment differs"):
            STEP5.check_gene_tables([("Control", first), ("Treatment", self.sample(["A", "B"], ["E1", "E9"]))])


class Step1bOrderStopTests(UnitCase):
    def test_marker_with_another_sublibrary_order_stops(self):
        options = contract.backend_options(self.config)
        destination = self.root / "output" / "gex_combined"
        destination.mkdir(parents=True, exist_ok=True)
        marker = destination / contract.completion_name(options)
        positions = contract.sublibrary_positions(self.config)
        self.assertEqual([name for _, name in positions], ["C1", "C2", "C3"])
        payload = {"schema_version": contract.SCHEMA, "complete": True, "backend": options["backend"],
                   "sublibraries": [[0, "C2"], [1, "C1"], [2, "C3"]]}
        marker.write_text(json.dumps(payload))
        with mock.patch.object(contract, "output_vintage", return_value=contract.NATIVE):
            with self.assertRaisesRegex(ValueError, "sublibrary order of libraries\\[\\] differs from the Step 1b marker"):
                contract.validate_combined(self.config, self.path)


class Step1bMissingMarkerTests(UnitCase):
    """DESIGN.md 18.4 item 13: a missing Step 1b marker is a Step5Error, which the
    command line prints as one ERROR line (exit 1), not a ValueError traceback."""

    def test_missing_marker_is_a_step5_error(self):
        with mock.patch.object(contract, "output_vintage", return_value=contract.NATIVE):
            with self.assertRaisesRegex(STEP5.Step5Error, "Missing GEX Step 1b marker .*rerun Step 1b"):
                STEP5.validate_gex(self.plan)
            with mock.patch.dict("sys.modules", {"anndata": STUB}), contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(STEP5.Step5Error, "Missing GEX Step 1b marker"):
                    STEP5.main(["--config", str(self.path)])

    def test_command_line_prints_an_error_line(self):
        import runpy
        import sys
        err = io.StringIO()
        with mock.patch.object(contract, "output_vintage", return_value=contract.NATIVE), \
                mock.patch.dict("sys.modules", {"anndata": STUB}), \
                mock.patch.object(sys, "argv", ["05_build_anndata.py", "--config", str(self.path)]), \
                contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(err):
            with self.assertRaises(SystemExit) as caught:
                runpy.run_path(STEP5.__file__, run_name="__main__")
        self.assertEqual(caught.exception.code, 1)
        self.assertRegex(err.getvalue(), r"^ERROR: Step 1b products under .*Missing GEX Step 1b marker")
        self.assertNotIn("Traceback", err.getvalue())


class RelaxedAssignmentMarkerTests(UnitCase):
    """A stale relaxed-structure completion marker of Step 4 is a Step5Error naming the
    config blocks of its identity, not a ValueError traceback (ops:step5, OPS run:
    a v2.1 marker made with gex_prefix "*_GEX_1_" read under the migrated "_GEX_1_")."""

    def marker(self, identity):
        from scripts import relaxed_structure as relaxed
        directory = self.plan.output_dir / "grna_assignment"
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "grna_dedicated.complete.json").write_text(json.dumps(
            {"complete": True, "identity": identity if identity is not None else
             relaxed.assignment_identity(self.config, None), "relaxed": False, "inputs": [], "outputs": []}))
        return relaxed

    def test_stale_marker_is_a_step5_error_naming_the_identity_blocks(self):
        relaxed = self.marker("made-under-other-settings")
        with self.assertRaises(ValueError):    # the module's own exception, unchanged
            relaxed.validate_assignment(self.config, self.plan.output_dir / "grna_assignment", "dedicated")
        with self.assertRaisesRegex(STEP5.Step5Error, r"Stale dedicated guide assignment .*grna_dedicated\.complete"
                                                      r"\.json.*libraries \(all keys, gex_prefix included\)"):
            STEP5.validate_relaxed_assignments(self.plan, self.config, relaxed, None)

    def test_matching_marker_passes(self):
        relaxed = self.marker(None)
        STEP5.validate_relaxed_assignments(self.plan, self.config, relaxed, None)


class B4LibrarySkippedByStep4Tests(UnitCase):
    """A configured guide library that Step 4 skipped (--allow-missing-library) is exempt from
    B4 as before, but the message names Step 4's reason, not "no guide arm configured"
    (ops:step5, OPS run E6: sub8 has a grna_prefix and its Step 3 files were absent)."""

    def test_message_names_the_step4_skip(self):
        import types
        layouts = {name: bl.load_layout(self.config, self.path, name, quiet=True) for name in ("C1", "C2", "C3")}
        layout = layouts["C1"]
        # Cells spread over the space (DESIGN.md 18.6: the pairing statistic needs a cell bound
        # below the space the cells occupy); C2's cells in other wells than C1's.
        cells = [f"0_{layout.cell_key(1 + i % 6, 1 + (7 * i) % 96, 1 + (31 * i) % 96)}" for i in range(150)]
        cells2 = [f"1_{layout.cell_key(7 + i % 6, 1 + (7 * i) % 96, 1 + (31 * i) % 96)}" for i in range(150)]
        obs = pd.DataFrame({"sublibrary": ["C1"] * 150 + ["C2"] * 150}, index=pd.Index(cells + cells2, dtype=object))
        adata = types.SimpleNamespace(obs=obs, n_obs=300)
        reason = "missing input allowed: dedicated match file x/C2_grna_matches.tsv.gz"
        step4 = STEP5.Step4(guide_libraries=["C1"], skipped=[{"position": 1, "sublibrary": "C2", "reason": reason}])
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            table = STEP5.arm_overlap(self.plan, adata, layouts, step4, set(cells), set(cells),
                                      cell_bounds={name: (300, "loaded_cells") for name in ("C1", "C2", "C3")})
        rows = table.set_index("sublibrary")
        self.assertEqual(rows["status"].to_dict(), {"C1": "ok", "C2": "skipped", "C3": "skipped"})
        self.assertIn(f"Step 4 skipped C2 ({reason})", rows.loc["C2", "message"])
        self.assertNotIn("no guide arm configured", rows.loc["C2", "message"])
        self.assertIn("no guide arm configured", rows.loc["C3", "message"])    # not in the Step 4 skip list
        self.assertIn("[B4] C2: skipped: no guide arm in the Step 4 product", out.getvalue())


if __name__ == "__main__":
    unittest.main()
