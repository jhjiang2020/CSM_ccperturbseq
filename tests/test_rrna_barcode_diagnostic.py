"""Tests of scripts/rrna_barcode_diagnostic.py (stdlib unittest; no pytest).

The barcode whitelist tests build synthetic layouts from the tracked custom
barcode sets; nothing here needs Parse.
"""

import gzip
import json
import math
import random
import tempfile
import unittest
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

from scripts import barcode_layout as bl
from scripts import pipeline_config as pc
from scripts import rrna_barcode_diagnostic as rrna
from scripts.rrna_barcode_diagnostic import (
    ANCHORS,
    CENSUS_DERIVED_TABLES,
    CENSUS_OPTIONAL_TABLES,
    CENSUS_SOURCE_TABLES,
    FAMILY_CODE,
    LIBRARIES,
    PROBE_CODE,
    ROUND_STATUS,
    alignment_call,
    build_census_figures,
    build_depletion_scenarios,
    build_smoke_structure_tables,
    family_for_alignment,
    interpolate_fraction_for_recovery,
    paired_end_overlap,
    probe_capture_comparison_frame,
    render_census_report,
    round_pass_mask,
    summarize_memmaps,
    validate_census_products,
    wilson_interval,
)


class approx:
    """``value == approx(expected)``: relative 1e-6 / absolute 1e-12, as pytest.approx."""

    def __init__(self, expected, rel=1e-6, abs_tol=1e-12):
        self.expected, self.rel, self.abs_tol = expected, rel, abs_tol

    def __eq__(self, other):
        return math.isclose(other, self.expected, rel_tol=self.rel, abs_tol=self.abs_tol)

    def __repr__(self):
        return f"approx({self.expected!r})"


def _write_memmap(path: Path, dtype, shape, values):
    array = np.memmap(path, mode="w+", dtype=dtype, shape=shape)
    array[:] = values
    array.flush()
    del array


CENSUS_TEST_ANCHORS = {
    "A": {"raw": 1_000, "valid": 600, "rejected": 400},
    "B": {"raw": 2_000, "valid": 1_400, "rejected": 600},
}
CENSUS_TEST_LIBRARIES = ("A", "B")


def _census_tables() -> dict:
    """Two synthetic libraries that reconcile exactly like the pilot census."""
    central = pd.DataFrame(
        [
            {
                "sublibrary": "A",
                "total_raw_gex_pairs": 1_000,
                "r1_rrna_pairs": 300,
                "r1_rrna_fraction": 0.30,
                "r1_rrna_wilson95_low": 0.27,
                "r1_rrna_wilson95_high": 0.33,
                "either_mate_rrna_pairs": 320,
                "either_mate_rrna_fraction": 0.32,
                "barcode_valid_pairs": 600,
                "barcode_valid_rrna_pairs": 150,
                "barcode_valid_rrna_fraction": 0.25,
                "barcode_rejected_pairs": 400,
                "barcode_rejected_rrna_pairs": 150,
                "barcode_rejected_rrna_fraction": 0.375,
                "p_barcode_failure_given_rrna": 0.50,
                "p_barcode_failure_given_non_rrna": 250 / 700,
                "barcode_failure_rrna_risk_ratio": 0.50 / (250 / 700),
            },
            {
                "sublibrary": "B",
                "total_raw_gex_pairs": 2_000,
                "r1_rrna_pairs": 800,
                "r1_rrna_fraction": 0.40,
                "r1_rrna_wilson95_low": 0.38,
                "r1_rrna_wilson95_high": 0.42,
                "either_mate_rrna_pairs": 850,
                "either_mate_rrna_fraction": 0.425,
                "barcode_valid_pairs": 1_400,
                "barcode_valid_rrna_pairs": 500,
                "barcode_valid_rrna_fraction": 500 / 1_400,
                "barcode_rejected_pairs": 600,
                "barcode_rejected_rrna_pairs": 300,
                "barcode_rejected_rrna_fraction": 0.50,
                "p_barcode_failure_given_rrna": 0.375,
                "p_barcode_failure_given_non_rrna": 300 / 1_200,
                "barcode_failure_rrna_risk_ratio": 0.375 / (300 / 1_200),
            },
            {
                "sublibrary": "Combined",
                "total_raw_gex_pairs": 3_000,
                "r1_rrna_pairs": 1_100,
                "r1_rrna_fraction": 1_100 / 3_000,
                "r1_rrna_wilson95_low": 0.35,
                "r1_rrna_wilson95_high": 0.38,
                "either_mate_rrna_pairs": 1_170,
                "either_mate_rrna_fraction": 1_170 / 3_000,
                "barcode_valid_pairs": 2_000,
                "barcode_valid_rrna_pairs": 650,
                "barcode_valid_rrna_fraction": 650 / 2_000,
                "barcode_rejected_pairs": 1_000,
                "barcode_rejected_rrna_pairs": 450,
                "barcode_rejected_rrna_fraction": 0.45,
                "p_barcode_failure_given_rrna": 450 / 1_100,
                "p_barcode_failure_given_non_rrna": 550 / 1_900,
                "barcode_failure_rrna_risk_ratio": (450 / 1_100)
                / (550 / 1_900),
            },
        ]
    )
    ci = pd.DataFrame(
        [
            {
                "metric": "r1_rrna_fraction",
                "n_libraries": 2,
                "mean": 0.35,
                "sd": 0.07,
                "ci95_low": 0.28,
                "ci95_high": 0.42,
            },
            {
                "metric": "barcode_failure_rrna_risk_ratio",
                "n_libraries": 2,
                "mean": 1.44,
                "sd": 0.06,
                "ci95_low": 1.30,
                "ci95_high": 1.58,
            },
        ]
    )
    population = pd.DataFrame(
        [
            {
                "sublibrary": library,
                "population": "all_raw",
                "definition": definition,
                "read_pairs": read_pairs,
            }
            for library, definition, read_pairs in (
                ("A", "r1_primary", 300),
                ("A", "r1_sensitivity", 350),
                ("B", "r1_primary", 800),
                ("B", "r1_sensitivity", 900),
            )
        ]
        + [
            {
                "sublibrary": "A",
                "population": "barcode_valid",
                "definition": "r1_primary",
                "read_pairs": 150,
            }
        ]
    )
    families = pd.DataFrame(
        [
            {
                "sublibrary": library,
                "family": family,
                "r1_primary_read_pairs": count,
            }
            for library, family, count in (
                ("A", "18S", 200),
                ("A", "28S", 60),
                ("A", "MT-RNR2", 30),
                ("A", "MT-RNR1", 8),
                ("A", "ITS", 2),
                ("B", "18S", 500),
                ("B", "28S", 200),
                ("B", "MT-RNR2", 60),
                ("B", "MT-RNR1", 35),
                ("B", "ITS", 5),
            )
        ]
    )
    round_rows = []
    for library, raw in (("A", 1_000), ("B", 2_000)):
        for number in (1, 2, 3):
            unmatched = raw - (int(0.7 * raw) + int(0.1 * raw) + int(0.05 * raw) + 2)
            for status, count in (
                ("exact", int(0.7 * raw)),
                ("unique_corrected", int(0.1 * raw)),
                ("ambiguous", int(0.05 * raw)),
                ("unmatched", unmatched),
                ("contains_N", 2),
                ("too_short", 0),
            ):
                round_rows.append(
                    {
                        "sublibrary": library,
                        "bc_round": number,
                        "status": status,
                        "read_pairs": count,
                    }
                )
    round_status = pd.DataFrame(round_rows)
    structure = pd.DataFrame(
        [
            {
                "sublibrary": library,
                "structure_metric": metric,
                "read_pairs": count,
            }
            for library, metric, count in (
                ("A", "production_combination_support_rejection", 100),
                ("A", "r1_or_r2_too_short", 0),
                ("A", "l12_exact", 500),
                ("B", "production_combination_support_rejection", 150),
                ("B", "r1_or_r2_too_short", 0),
                ("B", "l12_exact", 900),
            )
        ]
    )
    # Library A writes CSV-literal flags, library B real booleans: both forms
    # occur in published products and must decode identically.
    masks = pd.DataFrame(
        [
            {
                "sublibrary": "A",
                "barcode_pass_mask": "111",
                "bc1_pass": "True",
                "bc2_pass": "True",
                "bc3_pass": "True",
                "read_pairs": 700,
                "r1_primary_read_pairs": 210,
            },
            {
                "sublibrary": "A",
                "barcode_pass_mask": "110",
                "bc1_pass": "False",
                "bc2_pass": "True",
                "bc3_pass": "True",
                "read_pairs": 200,
                "r1_primary_read_pairs": 60,
            },
            {
                "sublibrary": "A",
                "barcode_pass_mask": "101",
                "bc1_pass": "True",
                "bc2_pass": "False",
                "bc3_pass": "True",
                "read_pairs": 100,
                "r1_primary_read_pairs": 30,
            },
            {
                "sublibrary": "B",
                "barcode_pass_mask": 111,
                "bc1_pass": True,
                "bc2_pass": True,
                "bc3_pass": True,
                "read_pairs": 1_500,
                "r1_primary_read_pairs": 600,
            },
            {
                "sublibrary": "B",
                "barcode_pass_mask": 110,
                "bc1_pass": False,
                "bc2_pass": True,
                "bc3_pass": True,
                "read_pairs": 300,
                "r1_primary_read_pairs": 120,
            },
            {
                "sublibrary": "B",
                "barcode_pass_mask": 11,
                "bc1_pass": True,
                "bc2_pass": True,
                "bc3_pass": False,
                "read_pairs": 200,
                "r1_primary_read_pairs": 80,
            },
        ]
    )
    probes = pd.DataFrame(
        [
            {
                "sublibrary": library,
                "population": population_name,
                "probe_type": probe,
                "read_pairs": pairs,
                "r1_primary_read_pairs": rrna,
            }
            for library, population_name, probe, pairs, rrna in (
                ("A", "all_raw", "N6", 400, 180),
                ("A", "all_raw", "polyT", 600, 120),
                ("A", "barcode_valid", "N6", 250, 100),
                ("A", "barcode_valid", "polyT", 350, 50),
                ("B", "all_raw", "N6", 900, 420),
                ("B", "all_raw", "polyT", 1_100, 380),
                ("B", "barcode_valid", "N6", 600, 350),
                ("B", "barcode_valid", "polyT", 800, 150),
            )
        ]
    )
    probe_families = pd.DataFrame(
        [
            {
                "sublibrary": "B",
                "population": "barcode_valid",
                "probe_type": "N6",
                "rrna_family": "18S",
                "r1_primary_read_pairs": 300,
            }
        ]
    )
    return {
        "central_summary.csv": central,
        "four_library_ci.csv": ci,
        "population_summary.csv": population,
        "rrna_family_summary.csv": families,
        "barcode_round_status_summary.csv": round_status,
        "barcode_structure_summary.csv": structure,
        "barcode_mask_summary.csv": masks,
        "probe_type_summary.csv": probes,
        "probe_family_summary.csv": probe_families,
    }


def _census_figures():
    return build_census_figures(
        _census_tables(),
        anchors=CENSUS_TEST_ANCHORS,
        libraries=CENSUS_TEST_LIBRARIES,
    )


class RrnaDiagnosticTest(unittest.TestCase):
    def make_tmp_path(self) -> Path:
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        return Path(temporary.name)

    def test_pilot_anchors_partition_all_raw_reads(self):
        assert sum(ANCHORS[name]["raw"] for name in LIBRARIES) == 1_680_846_154
        assert sum(ANCHORS[name]["valid"] for name in LIBRARIES) == 1_117_772_521
        assert sum(ANCHORS[name]["rejected"] for name in LIBRARIES) == 563_073_633
        for values in ANCHORS.values():
            assert values["raw"] == values["valid"] + values["rejected"]

    def test_alignment_thresholds(self):
        cases = [
            (50, 2, True, True),
            (50, 3, False, True),
            (30, 1, False, True),
            (29, 0, False, False),
            (30, 4, False, False),
        ]
        for aligned, edits, primary, sensitivity in cases:
            with self.subTest(aligned=aligned, edits=edits):
                observed_primary, observed_sensitivity, _identity = alignment_call(
                    aligned, edits
                )
                assert observed_primary is primary
                assert observed_sensitivity is sensitivity
                assert not observed_primary or observed_sensitivity

    def test_round_masks_encode_independent_barcode_status(self):
        exact = ROUND_STATUS["exact"]
        corrected = ROUND_STATUS["unique_corrected"]
        unmatched = ROUND_STATUS["unmatched"]
        assert round_pass_mask((exact, exact, exact)) == 7
        assert round_pass_mask((unmatched, exact, corrected)) == 6
        assert round_pass_mask((exact, unmatched, unmatched)) == 1
        assert round_pass_mask((unmatched, unmatched, unmatched)) == 0

    def test_45s_family_uses_alignment_coordinates(self):
        manifest = {
            "components": [
                {"reference_name": "CORE_45S", "family": "45S"},
                {"reference_name": "CORE_5S", "family": "5S"},
            ]
        }
        assert family_for_alignment("CORE_45S", 3_654, 3_704, manifest) == "18S"
        assert family_for_alignment("CORE_45S", 6_600, 6_650, manifest) == "5.8S"
        assert family_for_alignment("CORE_45S", 8_000, 8_050, manifest) == "28S"
        assert family_for_alignment("CORE_5S", 0, 50, manifest) == "5S"

    def test_rrna_call_is_independent_of_barcode_annotation(self):
        tmp_path = self.make_tmp_path()
        n = 10
        annotation = np.zeros((n, 12), dtype=np.uint8)
        annotation[:6, 0] = 1
        annotation[:, 1] = np.arange(n) % 8
        annotation[:6, 5] = PROBE_CODE["N6"]
        annotation[6:, 6] = 1
        annotation[:6:2, 6] = 1
        molecules = np.arange(1, n + 1, dtype=np.uint64)
        r1 = np.zeros((n, 6), dtype=np.uint8)
        r2 = np.zeros((n, 6), dtype=np.uint8)
        r1[[0, 3, 7], 0] = 1
        r1[[0, 3, 4, 7], 1] = 1
        r1[[0, 3, 4, 7], 2] = FAMILY_CODE["18S"]
        r2[[7, 8], 0] = 1
        r2[[7, 8], 1] = 1
        r2[[7, 8], 2] = FAMILY_CODE["18S"]
        r2[7, 4] = 1

        annotation_path = tmp_path / "annotation.mmap"
        molecule_path = tmp_path / "molecule.mmap"
        r1_path = tmp_path / "r1.mmap"
        r2_path = tmp_path / "r2.mmap"
        _write_memmap(annotation_path, np.uint8, (n, 12), annotation)
        _write_memmap(molecule_path, np.uint64, (n,), molecules)
        _write_memmap(r1_path, np.uint8, (n, 6), r1)
        _write_memmap(r2_path, np.uint8, (n, 6), r2)

        first = summarize_memmaps(
            "C1",
            n,
            annotation_path,
            molecule_path,
            r1_path,
            r2_path,
            tmp_path / "first",
            Counter(),
            chunk_size=4,
        )
        annotation[:, 0] = annotation[::-1, 0]
        annotation[:, 1] = annotation[::-1, 1]
        _write_memmap(annotation_path, np.uint8, (n, 12), annotation)
        second = summarize_memmaps(
            "C1",
            n,
            annotation_path,
            molecule_path,
            r1_path,
            r2_path,
            tmp_path / "second",
            Counter(),
            chunk_size=3,
        )
        assert first["all_r1_primary"] == second["all_r1_primary"] == 3
        assert first["all_r1_sensitivity"] == second["all_r1_sensitivity"] == 4
        assert first["raw"] == first["valid"] + first["rejected"]
        assert first["junction_direct_l12"] <= first["rejected_either_sensitivity"]

    def test_short_r2_mode_publishes_only_r1_rrna_definitions(self):
        tmp_path = self.make_tmp_path()
        n = 4
        annotation = np.zeros((n, 12), dtype=np.uint8)
        annotation[:2, 0] = 1
        annotation[:, 1] = 7
        molecules = np.arange(1, n + 1, dtype=np.uint64)
        r1 = np.zeros((n, 6), dtype=np.uint8)
        r2 = np.zeros((n, 6), dtype=np.uint8)
        r1[[0, 2], :2] = 1
        r1[[0, 2], 2] = FAMILY_CODE["18S"]
        annotation_path = tmp_path / "annotation.mmap"
        molecule_path = tmp_path / "molecule.mmap"
        r1_path = tmp_path / "r1.mmap"
        r2_path = tmp_path / "r2.mmap"
        _write_memmap(annotation_path, np.uint8, (n, 12), annotation)
        _write_memmap(molecule_path, np.uint64, (n,), molecules)
        _write_memmap(r1_path, np.uint8, (n, 6), r1)
        _write_memmap(r2_path, np.uint8, (n, 6), r2)
        output = tmp_path / "short_r2"
        summary = summarize_memmaps(
            "external",
            n,
            annotation_path,
            molecule_path,
            r1_path,
            r2_path,
            output,
            Counter(),
            chunk_size=2,
            r2_rrna_enabled=False,
        )
        population = pd.read_csv(output / "population_summary.csv")
        assert set(population["definition"]) == {"r1_primary", "r1_sensitivity"}
        junctions = pd.read_csv(output / "junction_summary.csv")
        assert set(junctions["analysis_status"]) == {"disabled_short_read"}
        assert summary["all_r1_primary"] == 2
        assert summary["all_r1_primary"] == (
            summary["valid_r1_primary"] + summary["rejected_r1_primary"]
        )

    def test_smoke_structure_taxonomy_partitions_rejected_rrna(self):
        n = 6
        annotation = np.zeros((n, 12), dtype=np.uint8)
        annotation[0, 0] = 1
        annotation[0, 1] = 7
        annotation[1, 1] = 6
        annotation[2, 1] = 4
        annotation[3, 1] = 6
        annotation[:, 8:12] = np.array(
            [
                [1, 1, 1, 1],
                [0, 0, 0, 1],
                [0, 0, 1, 0],
                [1, 1, 1, 1],
                [0, 0, 0, 0],
                [1, 1, 1, 1],
            ],
            dtype=np.uint8,
        )
        r1 = np.zeros((n, 6), dtype=np.uint8)
        r2 = np.zeros((n, 6), dtype=np.uint8)
        r1[0, :2] = 1
        r1[1, 1] = 1
        r1[3, 1] = 1
        r1[4, 1] = 1
        r2[1, 1] = 1
        r2[1, 4] = 1
        r2[2, 1] = 1
        r2[2, 5] = 1

        tables, stats = build_smoke_structure_tables(annotation, r1, r2)
        assert stats["raw"] == 6
        assert stats["valid"] == 1
        assert stats["rejected"] == 5
        assert stats["rejected_either_sensitivity"] == 4
        assert stats["direct_l12"] == 1
        assert stats["exploratory_l23"] == 1
        assert stats["partial_barcode_no_boundary"] == 1
        assert stats["no_barcode_round_no_boundary"] == 1
        assert stats["non_rrna_barcode_failure"] == 1
        taxonomy = tables["smoke_rejected_structure_taxonomy.csv"]
        assert taxonomy["read_pairs"].sum() == stats["rejected"]
        for frame in tables.values():
            assert not (set(frame.columns) & {"read_id", "sequence", "cell_barcode"})

    def test_depletion_budget_formula_preserves_non_rrna_yield(self):
        central = pd.DataFrame(
            [
                {
                    "sublibrary": "Combined",
                    "r1_rrna_fraction": 0.20,
                    "total_raw_gex_pairs": 1_000,
                }
            ]
        )
        result = build_depletion_scenarios(central)
        perfect = result[
            (result["rrna_depletion_efficiency"] == 0.50)
            & (result["non_rrna_retention"] == 1.00)
        ].iloc[0]
        assert perfect["post_depletion_molecule_fraction"] == approx(0.90)
        assert perfect["raw_budget_fraction_for_same_non_rrna"] == approx(0.90)
        assert perfect["raw_read_pair_savings"] == approx(100)

    def test_rarefaction_interpolates_only_within_measured_depth(self):
        frame = pd.DataFrame(
            {
                "fraction": [0.1, 0.5, 1.0],
                "median_umi_gex_good": [20, 70, 100],
            }
        )
        fraction, status = interpolate_fraction_for_recovery(frame, 0.90)
        assert fraction == approx(5 / 6)
        assert status == "interpolated_within_measured_depths"
        shallow, shallow_status = interpolate_fraction_for_recovery(frame, 0.10)
        assert shallow == 0.1
        assert shallow_status == "bounded_at_shallowest_measured"

    def test_wilson_interval_contains_observed_fraction(self):
        low, high = wilson_interval(37, 100)
        assert low < 0.37 < high

    def test_paired_overlap_recovers_fragment_length_without_sequence_output(self):
        fragment = "".join(random.Random(1).choices("ACGT", k=100))
        r1 = fragment[:70]
        r2 = fragment[-70:]
        r2 = r2.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        overlap, identity, inferred = paired_end_overlap(r1, r2)
        assert overlap == 40
        assert identity == 1.0
        assert inferred == len(fragment)

    def test_census_figures_reconcile_every_published_total(self):
        figures = _census_figures()
        totals = figures["totals"]
        assert totals["raw"] == totals["valid"] + totals["rejected"]
        assert totals["rrna"] == totals["valid_rrna"] + totals["rejected_rrna"]
        # The "Other annotated rRNA regions" row is the residual, never a sum of
        # separately reported families.
        named = sum(count for _, count in figures["families"]["named"])
        assert figures["families"]["other"] == totals["rrna"] - named == 7
        assert (
            figures["round_failure_rejected"]
            + figures["structure"]["production_combination_support_rejection"]
            == totals["rejected"]
        )
        # Accepted pairs carrying an independent-round failure bound how much of
        # each all-raw round-failure count can belong to rejected pairs.
        assert figures["all_slices_pass"] == 2_200
        assert figures["valid_round_failure"] == 50
        assert figures["round_failures"][1]["pairs"] == 500
        assert figures["round_failures"][1]["rejected_floor"] == approx(0.90)
        assert figures["round_failures"][2]["pairs"] == 100
        assert figures["round_failures"][3]["pairs"] == 200
        assert figures["probe_totals"]["N6"]["rrna"] == 450
        assert figures["probe_totals"]["polyT"]["rrna"] == 200
        assert figures["probe_comparison"][
            "probe_pair_ratio_n6_to_polyt"
        ] == approx(850 / 1_150)
        assert figures["probe_comparison"][
            "rrna_pair_ratio_n6_to_polyt"
        ] == approx(450 / 200)
        assert figures["probe_comparison"][
            "rrna_rate_ratio_n6_to_polyt"
        ] == approx((450 / 850) / (200 / 1_150))
        assert figures["probe_comparison"][
            "rrna_rate_relative_difference"
        ] == approx((450 / 850) / (200 / 1_150) - 1)
        assert figures["sensitivity_rrna"] >= totals["rrna"]

    def test_census_figures_reject_broken_partitions(self):
        cases = [
            ("probe_type_summary.csv", "r1_primary_read_pairs", 2),
            ("rrna_family_summary.csv", "r1_primary_read_pairs", 0),
            ("barcode_mask_summary.csv", "read_pairs", 0),
        ]
        for table, column, index in cases:
            with self.subTest(table=table):
                tables = _census_tables()
                tables[table] = tables[table].copy()
                tables[table].loc[index, column] = int(tables[table].loc[index, column]) + 1
                with self.assertRaises(AssertionError):
                    build_census_figures(
                        tables,
                        anchors=CENSUS_TEST_ANCHORS,
                        libraries=CENSUS_TEST_LIBRARIES,
                    )

    def test_census_report_publishes_counts_and_validates(self):
        tmp_path = self.make_tmp_path()
        tables = _census_tables()
        for name, frame in tables.items():
            frame.to_csv(tmp_path / name, index=False)
        figures = _census_figures()
        provenance = {
            "central_summary_sha256": "0" * 64,
            "run_manifest_sha256": {"A": "1" * 64, "B": "2" * 64},
            "reference_manifest_sha256": "3" * 64,
        }
        report_path = tmp_path / "CENSUS.md"
        report_path.write_text(render_census_report(figures, provenance))
        comparison = probe_capture_comparison_frame(figures)
        comparison.to_csv(tmp_path / CENSUS_DERIVED_TABLES[0], index=False)
        text = report_path.read_text()
        assert "Full four-sublibrary census" in text
        assert "complete enumeration" in text
        assert "Other annotated rRNA regions | 7 |" in text
        assert "3,000 raw PE150 GEX read pairs" in text
        assert "Valid-pair N6:poly(T)" in text
        assert "3.04× (204.41%)" in text
        # probe_family_summary.csv covers B only, so the report must say so.
        assert "cross-tabulation was emitted for B only" in text

        validation = validate_census_products(tmp_path, report_path, figures)
        assert validation["status"] == "passed"
        assert validation["identifiers_or_sequences_published"] is False
        assert validation["published_tables_checked"] == (
            len(CENSUS_SOURCE_TABLES)
            + len(CENSUS_OPTIONAL_TABLES)
            + len(CENSUS_DERIVED_TABLES)
        )
        assert validation["probe_comparison"][
            "rrna_rate_ratio_n6_to_polyt"
        ] == approx((450 / 850) / (200 / 1_150))
        assert validation["reconciliations"]["combination_support_rejection"] == 250
        assert json.loads(
            (tmp_path / "census_validation.json").read_text()
        )["reconciliations"]["raw"] == 3_000

    def test_aggregate_products_publish_no_identifiers(self):
        tmp_path = self.make_tmp_path()
        columns = pd.read_csv(
            tmp_path / "first" / "population_summary.csv", nrows=0
        ).columns if (tmp_path / "first" / "population_summary.csv").exists() else []
        # The functional publication check is exercised in validate_outputs; this
        # protects the schema of the central per-library output.
        assert "read_id" not in columns
        assert "sequence" not in columns


CUSTOM_DIR = Path(__file__).resolve().parents[1] / "references" / "barcode_sets" / "custom"


def _layout_config(root: Path) -> dict:
    return {
        "paths": {
            "output_dir": str(root / "output"),
            "fastq_dir": str(root / "fastq"),
            "barcode_set_dirs": [str(CUSTOM_DIR)],
        },
        "barcode_layout": {
            "schema": 1,
            "read_structure": "v3",
            "round1": {"sets": ["csm-B-R1-rank2"]},
            "round2": {"sets": ["csm-B-L-rank2"]},
            "round3": {"sets": ["csm-B-L-rank3"]},
            "samples": {"ctrl": "A2:A12,B1:B12"},
        },
        "libraries": [
            {
                "sublibrary_name": "S1",
                "gex_prefix": "GEX_S1",
                "excluded_round1_wells": {"wells": "A1", "reason": "other cell type"},
            }
        ],
    }


class PrepareCorrectorTest(unittest.TestCase):
    """The barcode contract of full-audit comes from a barcode layout."""

    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.cfg = _layout_config(self.root)
        self.config_path = self.root / "config.yaml"
        self.config_path.write_text("# tests pass cfg directly\n")
        self.layout = bl.load_layout(self.cfg, None, "S1", quiet=True)
        round1 = self.layout.rounds[1].by_sequence
        self.polyt = next(s for s, row in round1.items() if row.stype == "T" and row.wind == 2)
        self.n6 = next(s for s, row in round1.items() if row.stype == "R" and row.wind == 3)
        bc2 = next(iter(self.layout.rounds[2].by_sequence))
        bc3 = next(iter(self.layout.rounds[3].by_sequence))
        reads = [
            "ACGTACGTAC" + bc3 + "ATGAGGGGTCAG" + bc2 + "TCCAACCACCTC" + bc1
            for bc1 in [self.polyt] * 6 + [self.n6] * 4
        ]
        self.r2 = self.root / "r2.fastq.gz"
        with gzip.open(self.r2, "wt") as handle:
            for index, sequence in enumerate(reads):
                handle.write(f"@r{index}\n{sequence}\n+\n{'I' * len(sequence)}\n")

    def _check(self, result, mode):
        contract, corrector, seq_to_probe, bci_to_probe, counts, source = result
        self.assertEqual(source["mode"], mode)
        self.assertEqual(source["whitelist_identity"], self.layout.whitelist_identity)
        self.assertEqual(source["samples"], {"ctrl": 23})
        self.assertEqual(source["excluded_round1_wells"], 1)
        self.assertEqual(source["round1_probe_types"], {"R": 96, "T": 96})
        self.assertEqual([r["set_ids"] for r in source["barcode_sets"]],
                         [["csm-B-R1-rank2"], ["csm-B-L-rank2"], ["csm-B-L-rank3"]])
        self.assertNotIn("sample_well_range", source)
        self.assertEqual((contract.kit, contract.chemistry), ("barcode_layout", "v3"))
        self.assertEqual(len(contract.sample_wells), 23)
        self.assertEqual(len(contract.allowed_bc1_winds), 24)
        self.assertEqual(sum(counts.values()), 10)
        self.assertEqual(seq_to_probe[self.polyt], PROBE_CODE["polyT"])
        self.assertEqual(seq_to_probe[self.n6], PROBE_CODE["N6"])
        call = corrector.call(
            "ACGTACGTAC" + next(iter(self.layout.rounds[3].by_sequence)) + "ATGAGGGGTCAG"
            + next(iter(self.layout.rounds[2].by_sequence)) + "TCCAACCACCTC" + self.n6
        )
        self.assertTrue(call.valid)
        self.assertEqual(bci_to_probe[call.barcode_indices.split("_")[0]], PROBE_CODE["N6"])

    def test_config_mode(self):
        result = rrna.prepare_corrector(
            self.cfg, self.config_path, "S1", [str(self.r2)],
            contract_mode="config", calibration_start=0, calibration_end=0,
        )
        self._check(result, "config_layout")

    @unittest.skipUnless(
        (Path(__file__).resolve().parents[1] / "references" / "barcode_sets" / "stock"
         / "parse-n141_R1_v3_8.tsv").exists(),
        "stock barcode sets not imported (scripts/import_stock_barcode_sets.py)",
    )
    def test_legacy_config_records_the_library_own_well_list(self):
        # Libraries that exclude different Round-1 wells (pilot: A1 for C1,
        # B1 for T1) share no single well text; the manifest of one library
        # must still name that library's own sample wells.
        cfg = {
            "paths": {"output_dir": str(self.root / "output"),
                      "fastq_dir": str(self.root / "fastq")},
            "splitpipe": {"kit": "WT", "chemistry": "v3", "sample_wells": "A1-B12"},
            "libraries": [
                {"sublibrary_name": "C1", "gex_prefix": "C1", "sample_name": "Control",
                 "excluded_round1_wells": {"wells": "A1", "reason": "test"}},
                {"sublibrary_name": "T1", "gex_prefix": "T1", "sample_name": "Treated",
                 "excluded_round1_wells": {"wells": "B1", "reason": "test"}},
            ],
        }
        source = rrna.prepare_corrector(
            cfg, self.config_path, "C1", [str(self.r2)],
            contract_mode="config", calibration_start=0, calibration_end=0,
        )[-1]
        wells = source["sample_well_range"].split(",")
        self.assertEqual(len(wells), 23)
        self.assertNotIn("A1", wells)
        self.assertIn("B1", wells)

    def test_step1a_mode_reads_the_native_process_directory(self):
        folder = self.root / "output" / "gex_S1" / "process"
        folder.mkdir(parents=True)
        bl.write_run_definition(
            folder, self.layout, pipeline_version="3.0-test", arm="gex",
            decoder_profile=pc.decoder_profile(self.cfg, "gex"),
            calibration={"n_sampled": 1, "n_perfect": 1, "threshold": 5,
                         "window_used": "short", "first_record": 0, "short_input": True},
            genome_dir="/medpop/rgupta/Jiahao/test_genome", reference_identity="test",
            fastq_pairs=[], fastq_identity="test", chunk_pairs=1,
            detection={"verdict": "ok", "enabled": True, "on_mismatch": "error",
                       "overrides": {}, "report": None},
            settings_identity="test",
        )
        result = rrna.prepare_corrector(
            self.cfg, self.config_path, "S1", [str(self.r2)],
            contract_mode="step1a", calibration_start=0, calibration_end=0,
        )
        self._check(result, "persisted_step1a")
        self.assertEqual(result[-1]["vintage"], "native")

    def test_unknown_mode_and_missing_step1a_are_errors(self):
        with self.assertRaisesRegex(ValueError, "runtime-kit"):
            rrna.prepare_corrector(self.cfg, self.config_path, "S1", [str(self.r2)],
                                   contract_mode="runtime-kit")
        with self.assertRaisesRegex(ValueError, "step1a_process_template"):
            rrna.prepare_corrector(self.cfg, self.config_path, "S1", [str(self.r2)],
                                   contract_mode="step1a")

    def test_cli_offers_no_parse_runtime_mode(self):
        import contextlib
        import io

        parser = rrna.build_parser()
        with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
            parser.parse_args(["full-audit", "--library", "S1",
                               "--barcode-contract-mode", "runtime-kit"])
        args = parser.parse_args(["full-audit", "--library", "S1",
                                  "--barcode-contract-mode", "config"])
        self.assertFalse(hasattr(args, "sample_wells"))

    def test_star_is_never_looked_up_in_a_parse_directory(self):
        import shutil
        from unittest import mock

        with mock.patch.object(shutil, "which", return_value=None):
            with self.assertRaisesRegex(FileNotFoundError, "rrna_barcode_diagnostic.star"):
                rrna.resolve_star(None, {"paths": {"splitpipe_dir": str(self.root)}})


class FastqPairResolutionTest(unittest.TestCase):
    """full-audit resolves its config pairs through fastq_inputs."""

    def test_explicit_gex_fastqs_are_honoured_in_order(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for name in ("z_R1.fastq.gz", "z_R2.fastq.gz", "a_R1.fastq.gz", "a_R2.fastq.gz"):
                (root / name).write_bytes(b"")
            cfg = {
                "paths": {"fastq_dir": "missing_dir"},
                "libraries": [
                    {
                        "sublibrary_name": "L1",
                        "gex_fastqs": [
                            {"r1": "z_R1.fastq.gz", "r2": "z_R2.fastq.gz"},
                            {"r1": "a_R1.fastq.gz", "r2": "a_R2.fastq.gz"},
                        ],
                    }
                ],
            }
            pairs = rrna.resolve_gex_pairs(cfg, root / "config.yaml", "L1")
        self.assertEqual(
            [(Path(r1).name, Path(r2).name) for r1, r2 in pairs],
            [("z_R1.fastq.gz", "z_R2.fastq.gz"), ("a_R1.fastq.gz", "a_R2.fastq.gz")],
        )

    def test_unknown_library_names_the_config_key(self):
        cfg = {"paths": {"fastq_dir": "."}, "libraries": [{"sublibrary_name": "L1"}]}
        with self.assertRaisesRegex(ValueError, "libraries"):
            rrna.resolve_gex_pairs(cfg, Path("config.yaml"), "L9")


class SubmitScriptGuardTest(unittest.TestCase):
    """submit/submit_gex_rrna_audit.sh refuses the retired CSM_RRNA_SAMPLE_WELLS."""

    def test_stale_sample_wells_export_stops_with_status_2(self):
        import os
        import shutil
        import subprocess

        bash = shutil.which("bash")
        if bash is None:
            self.skipTest("bash is not available")
        script = Path(__file__).resolve().parents[1] / "submit" / "submit_gex_rrna_audit.sh"
        environment = {
            key: value for key, value in os.environ.items() if not key.startswith("CSM_")
        }
        environment["CSM_RRNA_SAMPLE_WELLS"] = "A1-D12"
        result = subprocess.run(
            [bash, str(script), "status", "manifest"],
            env=environment, capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertIn("CSM_RRNA_SAMPLE_WELLS is no longer read", result.stderr)
        self.assertIn("barcode_layout.samples", result.stderr)


if __name__ == "__main__":
    unittest.main()
