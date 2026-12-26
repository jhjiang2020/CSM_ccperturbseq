"""Focused tests for the four-sublibrary pilot audit."""

import math
import gzip
import json
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from scripts.pilot_screen_audit import (
    barcode_space,
    barcode_validity_diagnostic,
    build_capacity_tables,
    build_barcode_crossover_report,
    build_pair_calls,
    build_sequencing_depth_analysis,
    count_fastq_records,
    cross_library_target_summary,
    directional_umi_collapse,
    downsample_gex,
    downsample_grna,
    global_barcode,
    four_library_mean_ci,
    library_layout,
    load_gex_good_cells,
    load_sample_summary,
    loaded_cell_collision_fraction,
    occupied_barcode_multiplet_fraction,
    parse_fractions,
    parse_named_ints,
    resolve_fastqs,
    split_combined_barcode,
    threshold_table,
)
from scripts import barcode_layout as bl
from scripts.pilot_cell_guide_diagnostic import (
    build_cell_diagnostic,
    build_typical_run_flow,
    select_raw_diagnostic_cells,
    wilson_interval,
)


class PilotAuditParsingTest(unittest.TestCase):
    def test_loaded_cells_and_fractions_are_strict(self):
        self.assertEqual(
            parse_named_ints("C1=16_250,C2=16250"),
            {"C1": 16250, "C2": 16250},
        )
        self.assertEqual(parse_fractions("0.5,1.0"), (0.5, 1.0))
        with self.assertRaisesRegex(ValueError, "end at 1.0"):
            parse_fractions("0.1,0.5")
        with self.assertRaisesRegex(ValueError, "unique and increasing"):
            parse_fractions("0.5,0.1,1.0")

    def test_config_order_maps_combined_suffixes_to_global_barcodes(self):
        cfg = {
            "splitpipe": {"kit": "WT_mega", "chemistry": "v3", "sample_wells": "A1-B12"},
            "libraries": [
                {"sublibrary_name": "C1", "sample_name": "Control"},
                {"sublibrary_name": "C2", "sample_name": "Control"},
                {"sublibrary_name": "T1", "sample_name": "Treatment"},
                {"sublibrary_name": "T2", "sample_name": "Treatment"},
            ]
        }
        layout = library_layout(cfg)
        self.assertEqual(
            [
                (row["global_index"], row["sample_sublib_index"])
                for row in layout
            ],
            [(0, 1), (1, 2), (2, 1), (3, 2)],
        )
        self.assertEqual(split_combined_barcode("01_02_03__s2", 2), "01_02_03")
        self.assertIsNone(split_combined_barcode("01_02_03__s1", 2))
        self.assertEqual(global_barcode("01_02_03", 3), "3_01_02_03")

    def test_barcode_layout_samples_without_sample_name(self):
        """Samples come from pipeline_config.library_samples (DESIGN.md section 9)."""
        cfg = {
            "barcode_layout": {
                "schema": 1,
                "read_structure": "v3",
                "round1": {"sets": ["csm-B-R1-rank2"]},
                "round2": {"sets": ["csm-B-L-rank2"]},
                "round3": {"sets": ["csm-B-L-rank3"]},
                "samples": {"Control": "A1:A6", "Treatment": "A7:A12"},
            },
            "libraries": [
                {"sublibrary_name": "L1"},
                {"sublibrary_name": "L2", "samples": {"Treatment": "A1:A12"}},
            ],
        }
        layout = library_layout(cfg)
        self.assertEqual(layout[0]["sample_indices"], {"Control": 1, "Treatment": 1})
        self.assertNotIn("sample_name", layout[0])
        self.assertEqual(layout[1]["sample_indices"], {"Treatment": 2})
        self.assertEqual(layout[1]["sample_name"], "Treatment")
        self.assertEqual(layout[1]["sample_sublib_index"], 2)
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary)
            cells = {
                "Control": ["c1__s1"],
                "Treatment": ["t1__s1", "t2__s2"],
            }
            for sample, barcodes in cells.items():
                directory = output / "gex_combined" / sample / "DGE_filtered"
                directory.mkdir(parents=True)
                pd.DataFrame(
                    {
                        "bc_wells": barcodes,
                        "species": "hg38",
                        "tscp_count": 10,
                        "mread_count": 20,
                    }
                ).to_csv(directory / "cell_metadata.csv", index=False)
            good = load_gex_good_cells(output, layout)
        self.assertEqual(
            sorted(zip(good["bc_wells"], good["sublibrary"], good["sample_name"])),
            [
                ("0_c1", "L1", "Control"),
                ("0_t1", "L1", "Treatment"),
                ("1_t2", "L2", "Treatment"),
            ],
        )

    def test_fastqs_resolve_through_fastq_inputs(self):
        """Explicit libraries[].gex_fastqs lists are honoured, in listed order."""
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            names = ["b_R1.fastq.gz", "b_R2.fastq.gz", "a_R1.fastq.gz", "a_R2.fastq.gz"]
            for name in names:
                (root / name).write_bytes(b"")
            cfg = {
                "paths": {"fastq_dir": str(root / "unused")},
                "libraries": [
                    {
                        "sublibrary_name": "L1",
                        "gex_fastqs": [
                            {"r1": "b_R1.fastq.gz", "r2": "b_R2.fastq.gz"},
                            {"r1": "a_R1.fastq.gz", "r2": "a_R2.fastq.gz"},
                        ],
                    }
                ],
            }
            r1, r2 = resolve_fastqs(cfg, "L1", "GEX", root / "config.yaml")
        self.assertEqual([path.name for path in r1], ["b_R1.fastq.gz", "a_R1.fastq.gz"])
        self.assertEqual([path.name for path in r2], ["b_R2.fastq.gz", "a_R2.fastq.gz"])

    def test_fastq_counter_validates_four_line_records(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "reads.fastq.gz"
            with gzip.open(path, "wt") as handle:
                handle.write("@r1\nACGT\n+\nIIII\n@r2\nTGCA\n+\nIIII\n")
            self.assertEqual(count_fastq_records(path, threads=1), 2)

    def test_barcode_diagnostic_uses_arm_specific_raw_denominators(self):
        raw = pd.DataFrame(
            [
                {
                    "sublibrary": "C1",
                    "gex_raw_read_pairs": 100,
                    "gex_valid_barcode_reads": 60,
                    "gex_ambiguous_barcode_reads": 1,
                    "gex_too_short_reads": 0,
                    "gex_bc_edit_dist_0": 50,
                    "gex_bc_edit_dist_1": 10,
                    "gex_bc_edit_dist_2": 20,
                    "gex_bc_edit_dist_NA": 20,
                    "gex_bc1_perfect_fraction": 0.6,
                    "gex_bc2_perfect_fraction": 0.8,
                    "gex_bc3_perfect_fraction": 0.9,
                    "gex_bc1_q30": 0.94,
                    "gex_bc2_q30": 0.95,
                    "gex_bc3_q30": 0.96,
                    "grna_raw_read_pairs": 50,
                    "grna_valid_barcode_reads": 45,
                    "grna_ambiguous_barcode_reads": 0,
                    "grna_too_short_reads": 0,
                    "grna_bc_edit_dist_0": 40,
                    "grna_bc_edit_dist_1": 5,
                    "grna_bc_edit_dist_2": math.nan,
                    "grna_bc_edit_dist_NA": 5,
                }
            ]
        )
        diagnostic = barcode_validity_diagnostic(raw).set_index("arm")
        self.assertEqual(diagnostic.loc["GEX", "valid_barcode_fraction"], 0.6)
        self.assertEqual(diagnostic.loc["gRNA", "valid_barcode_fraction"], 0.9)
        self.assertAlmostEqual(diagnostic.loc["GEX", "barcode_q30_mean"], 0.95)
        self.assertTrue(
            math.isnan(diagnostic.loc["gRNA", "barcode_edit_dist_2_fraction"])
        )


class PilotAuditPairCallingTest(unittest.TestCase):
    def setUp(self):
        self.counts = pd.DataFrame(
            [
                # Complete pair that passes at T=5 (2 + 3).
                ("0_A", "C1", "pair_a", "1.0", 2),
                ("0_A", "C1", "pair_a", "2.0", 3),
                # Half-detected pair that passes at T=5.
                ("0_B", "C1", "pair_b", 1, 5),
                # Half-detected pair that fails at T=5.
                ("0_C", "C1", "pair_c", 2, 4),
                # Two complete combinations in one multiplet cell.
                ("0_D", "C1", "pair_d", 1, 3),
                ("0_D", "C1", "pair_d", 2, 2),
                ("0_D", "C1", "pair_e", 1, 4),
                ("0_D", "C1", "pair_e", 2, 1),
            ],
            columns=["bc_wells", "sublibrary", "pair_id", "position", "umi_count"],
        )

    def test_exact_complete_inferred_and_multiplet_rules(self):
        calls = build_pair_calls(self.counts, threshold=5)
        self.assertEqual(len(calls), 4)
        self.assertEqual(calls["bc_wells"].nunique(), 3)
        statuses = calls.groupby("bc_wells")["detection_status"].apply(list)
        self.assertEqual(statuses["0_A"], ["complete"])
        self.assertEqual(statuses["0_B"], ["inferred"])
        self.assertNotIn("0_C", statuses.index)
        self.assertEqual(set(calls.loc[calls["bc_wells"] == "0_D", "combo_type"]), {"multiplet"})

    def test_threshold_counts_are_monotone(self):
        calls = {value: build_pair_calls(self.counts, value) for value in (1, 3, 5, 10)}
        gex = pd.DataFrame(
            {
                "bc_wells": ["0_A", "0_B", "0_C", "0_D"],
                "sublibrary": ["C1"] * 4,
            }
        )
        layout = [{"sublibrary_name": "C1"}]
        table = threshold_table(gex, calls, layout)
        observed = table[table["sublibrary"] == "C1"]["gex_grna_good_cells"].tolist()
        self.assertEqual(observed, sorted(observed, reverse=True))


class PilotAuditCapacityTest(unittest.TestCase):
    def test_barcode_spaces_and_operational_caps(self):
        self.assertEqual(barcode_space(24), 221_184)
        self.assertEqual(barcode_space(96), 884_736)
        metrics = pd.DataFrame(
            [
                {
                    "sublibrary": "C1",
                    "final_recovery_from_loaded": 6205 / 16250,
                    "gex_raw_pairs_per_loaded_cell": 100,
                    "grna_raw_pairs_per_loaded_cell": 10,
                },
                {
                    "sublibrary": "Combined",
                    "final_recovery_from_loaded": 0.4,
                    "gex_raw_pairs_per_loaded_cell": 100,
                    "grna_raw_pairs_per_loaded_cell": 10,
                },
            ]
        )
        capacity, scenarios = build_capacity_tables(
            metrics,
            cell_targets=[10_000],
            first_round_wells=[24, 96],
            min_barcode_ratio=10,
            reserve_fraction=0.2,
        )
        self.assertEqual(
            capacity["operational_max_loaded_cells"].tolist(), [22_118, 88_473]
        )
        row24 = scenarios[scenarios["first_round_wells"] == 24].iloc[0]
        self.assertEqual(row24["required_loaded_cells_point"], 26_189)
        self.assertEqual(row24["namespaces_point"], 2)
        row96 = scenarios[scenarios["first_round_wells"] == 96].iloc[0]
        self.assertEqual(row96["namespaces_point"], 1)

    def test_occupancy_at_ten_barcodes_per_loaded_cell(self):
        space = barcode_space(24)
        loaded = math.floor(space / 10)
        self.assertAlmostEqual(
            loaded_cell_collision_fraction(loaded, space), 0.09516, places=4
        )
        self.assertAlmostEqual(
            occupied_barcode_multiplet_fraction(loaded, space), 0.04917, places=4
        )


class PilotAuditSequencingPlanningTest(unittest.TestCase):
    def test_four_library_student_t_ci_and_physical_bound(self):
        observed = four_library_mean_ci([1, 2, 3, 4])
        self.assertAlmostEqual(observed["mean"], 2.5)
        self.assertAlmostEqual(observed["ci95_lower"], 0.4457397, places=6)
        self.assertAlmostEqual(observed["ci95_upper"], 4.5542603, places=6)
        bounded = four_library_mean_ci([0, 0, 0, 4], lower_bound=0)
        self.assertLess(bounded["ci95_lower_unbounded"], 0)
        self.assertEqual(bounded["ci95_lower"], 0)

    def test_input_and_final_cell_projections_use_library_level_rates(self):
        rows = []
        recommendations = []
        for library in ("C1", "C2", "T1", "T2"):
            rows.append(
                {
                    "sublibrary": library,
                    "loaded_cells": 100,
                    "gex_good_cells": 50,
                    "gex_grna_good_cells_t5": 40,
                    "gex_recovery_from_loaded": 0.5,
                    "final_recovery_from_loaded": 0.4,
                    "guide_positive_fraction_of_gex": 0.8,
                    "gex_raw_read_pairs": 1_000,
                    "grna_raw_read_pairs": 100,
                    "gex_raw_pairs_per_loaded_cell": 10,
                    "grna_raw_pairs_per_loaded_cell": 1,
                    "gex_pipeline_saturation": 0.5,
                    "grna_saturation_in_gex_cells": 0.9,
                    "gex_umi_final_good_total": 400,
                    "gex_umi_final_good_mean": 10,
                    "gex_umi_final_good_median": 9,
                    "grna_umi_final_good_total": 80,
                    "grna_umi_final_good_mean": 2,
                    "grna_umi_final_good_median": 2,
                    "grna_assignment_support_umi_final_good_median": 1,
                }
            )
            recommendations.append(
                {
                    "sublibrary": library,
                    "recommended_gex_fraction": 0.8,
                    "recommended_grna_fraction": 0.5,
                    "target_gex_median_umi": 8,
                    "target_grna_assignment_support_median_umi": 1,
                    "recommended_gex_read_pairs_per_loaded_cell": 8,
                    "recommended_grna_read_pairs_per_loaded_cell": 0.5,
                }
            )
        depth, summary, by_input, by_final = build_sequencing_depth_analysis(
            pd.DataFrame(rows),
            pd.DataFrame(recommendations),
            input_cell_scenarios=[1_000],
            final_cell_targets=[1_000],
        )
        self.assertEqual(len(depth), 4)
        self.assertEqual(len(summary), 29)
        self.assertEqual(by_input.iloc[0]["expected_gex_good_cells"], 500)
        self.assertEqual(by_input.iloc[0]["expected_gex_grna_good_cells"], 400)
        self.assertEqual(by_input.iloc[0]["recommended_gex_read_pairs"], 8_000)
        self.assertEqual(by_final.iloc[0]["expected_loaded_cells"], 2_500)
        self.assertEqual(by_final.iloc[0]["recommended_grna_read_pairs"], 1_250)

    def test_cross_library_target_ci_requires_all_four_libraries(self):
        grid = pd.DataFrame(
            [
                (library, "GEX", 3000, "supported", 100 + index)
                for index, library in enumerate(("C1", "C2", "T1", "T2"))
            ]
            + [
                (library, "GEX", 5000, "supported", 200 + index)
                for index, library in enumerate(("C1", "C2", "T1"))
            ]
            + [("T2", "GEX", 5000, "above_pilot_supported_range", math.nan)],
            columns=[
                "sublibrary",
                "arm",
                "target_median_umi",
                "status",
                "read_pairs_per_loaded_cell",
            ],
        )
        summary = cross_library_target_summary(grid).set_index("target_median_umi")
        self.assertTrue(summary.loc[3000, "all_four_supported"])
        self.assertAlmostEqual(
            summary.loc[3000, "mean_read_pairs_per_loaded_cell"], 101.5
        )
        self.assertFalse(summary.loc[5000, "all_four_supported"])
        self.assertTrue(
            math.isnan(summary.loc[5000, "mean_read_pairs_per_loaded_cell"])
        )
        self.assertEqual(summary.loc[5000, "unsupported_sublibraries"], "T2")

    def test_barcode_crossover_report_renders_paired_products(self):
        libraries = ("C1", "C2", "T1", "T2")
        arms = ("GEX", "gRNA")
        decoders = (
            "step1a_native",
            "step2_historical",
            "step2_future_contract_aligned",
        )
        decoder_rows = []
        decoder_round_rows = []
        concordance_rows = []
        round_rows = []
        reference_rows = []
        linker_rows = []
        rescue_rows = []
        quality_rows = []
        policy_rows = []
        pairs = (
            ("step1a_native", "step2_historical"),
            ("step1a_native", "step2_future_contract_aligned"),
            ("step2_historical", "step2_future_contract_aligned"),
        )
        for library_index, library in enumerate(libraries):
            for arm in arms:
                base = 0.65 + 0.08 * (arm == "gRNA") + library_index / 100
                for decoder_index, decoder in enumerate(decoders):
                    rate = base + decoder_index / 100
                    decoder_rows.append(
                        {
                            "sublibrary": library,
                            "input_arm": arm,
                            "decoder": decoder,
                            "accepted_fraction": rate,
                            "accepted_wilson_lower": rate - 0.001,
                            "accepted_wilson_upper": rate + 0.001,
                            "replay_warning_over_3pp": False,
                        }
                    )
                    for round_number in (1, 2, 3):
                        decoder_round_rows.extend(
                            [
                                {
                                    "sublibrary": library,
                                    "input_arm": arm,
                                    "decoder": decoder,
                                    "bc_round": round_number,
                                    "mapping_category": "unique_d0",
                                    "read_count": 450,
                                },
                                {
                                    "sublibrary": library,
                                    "input_arm": arm,
                                    "decoder": decoder,
                                    "bc_round": round_number,
                                    "mapping_category": "no_neighbor_within_profile",
                                    "read_count": 50,
                                },
                            ]
                        )
                for left, right in pairs:
                    concordance_rows.extend(
                        [
                            {
                                "sublibrary": library,
                                "input_arm": arm,
                                "left_decoder": left,
                                "right_decoder": right,
                                "concordance_state": "both_same_call",
                                "read_count": 480,
                            },
                            {
                                "sublibrary": library,
                                "input_arm": arm,
                                "left_decoder": left,
                                "right_decoder": right,
                                "concordance_state": "right_only",
                                "read_count": 20,
                            },
                        ]
                    )
                for round_number in (1, 2, 3):
                    round_rows.extend(
                        [
                            {
                                "sublibrary": library,
                                "input_arm": arm,
                                "bc_round": round_number,
                                "mapping_category": "unique_d0",
                                "fraction": 0.8,
                            },
                            {
                                "sublibrary": library,
                                "input_arm": arm,
                                "bc_round": round_number,
                                "mapping_category": "no_neighbor_d2",
                                "fraction": 0.2,
                            },
                        ]
                    )
                reference_rows.extend(
                    [
                        {
                            "sublibrary": library,
                            "input_arm": arm,
                            "reference_category": "intended_a1_b12_d0",
                            "fraction": 0.8,
                        },
                        {
                            "sublibrary": library,
                            "input_arm": arm,
                            "reference_category": "no_neighbor_d2",
                            "fraction": 0.2,
                        },
                    ]
                )
                linker_rows.extend(
                    [
                        {
                            "sublibrary": library,
                            "input_arm": arm,
                            "linker_status": "unique_pair",
                            "offset_pattern": "intact_position",
                            "fraction": 0.9,
                        },
                        {
                            "sublibrary": library,
                            "input_arm": arm,
                            "linker_status": "no_pair",
                            "offset_pattern": "unresolved",
                            "fraction": 0.1,
                        },
                    ]
                )
                rescue_rows.extend(
                    [
                        {
                            "sublibrary": library,
                            "input_arm": arm,
                            "rescue_state": "fixed_intended",
                            "read_count": 400,
                        },
                        {
                            "sublibrary": library,
                            "input_arm": arm,
                            "rescue_state": "not_rescued",
                            "read_count": 100,
                        },
                    ]
                )
                quality_rows.extend(
                    [
                        {
                            "sublibrary": library,
                            "input_arm": arm,
                            "segment": "BC1",
                            "category": "unique_d0",
                            "bases": 3_200,
                            "q30_fraction": 0.97,
                        },
                        {
                            "sublibrary": library,
                            "input_arm": arm,
                            "segment": "BC1",
                            "category": "no_neighbor_d2",
                            "bases": 800,
                            "q30_fraction": 0.90,
                        },
                    ]
                )
                for calibration in ("GEX", "gRNA"):
                    for distance in (0, 1, 2):
                        policy_rows.append(
                            {
                                "sublibrary": library,
                                "input_arm": arm,
                                "calibration_arm": calibration,
                                "maximum_edit_distance": distance,
                                "namespace_enforced": True,
                                "accepted_fraction": base + distance / 100,
                            }
                        )
        section = build_barcode_crossover_report(
            {
                "decoder_summary.csv": pd.DataFrame(decoder_rows),
                "decoder_round_summary.csv": pd.DataFrame(decoder_round_rows),
                "decoder_concordance.csv": pd.DataFrame(concordance_rows),
                "round_mapping_summary.csv": pd.DataFrame(round_rows),
                "bc1_reference_summary.csv": pd.DataFrame(reference_rows),
                "linker_summary.csv": pd.DataFrame(linker_rows),
                "linker_rescue_summary.csv": pd.DataFrame(rescue_rows),
                "quality_by_round_outcome.csv": pd.DataFrame(quality_rows),
                "policy_grid.csv": pd.DataFrame(policy_rows),
            },
            {"status": "passed"},
        )
        self.assertIn("Paired decoder-crossover", section)
        self.assertIn("Independent reconciliation status: **passed**", section)
        self.assertIn("500,000", section)


class PilotAuditDownsamplingTest(unittest.TestCase):
    def test_gex_molecule_family_rarefaction_reaches_exact_full_depth(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "output/gex_L1/process"
            source.mkdir(parents=True)
            pd.DataFrame(
                [
                    ("A", "hg38", "gene1", 1, "UMI1"),
                    ("A", "hg38", "gene2", 3, "UMI2"),
                    ("B", "hg38", "gene1", 2, "UMI3"),
                    ("C", "hg38", "gene1", 1, "UMI4"),
                ],
                columns=["bc_wells", "genome", "gene", "count", "polyN"],
            ).to_csv(source / "tscp_assignment.csv.gz", index=False)
            work = root / "work"
            work.mkdir()
            (work / "cohort_manifest.json").write_text(
                json.dumps(
                    {
                        "libraries": {
                            "L1": {
                                "global_index": 0,
                                "gex_good_base_barcodes": ["A", "B"],
                                "t5_good_base_barcodes": ["A"],
                                "expected_gex_good_umi_total": 3,
                                "expected_t5_good_cells": 1,
                            }
                        }
                    }
                )
            )
            destination = downsample_gex(
                root / "output",
                work,
                root / "report",
                "L1",
                fractions=(0.5, 1.0),
                chunk_size=2,
            )
            curve = pd.read_csv(destination)
            full = curve[curve["fraction"] == 1].iloc[0]
            self.assertEqual(full["molecules_retained"], 3)
            self.assertEqual(full["molecules_retained_all_barcodes"], 4)
            self.assertEqual(full["molecules_retained_t5_good"], 2)
            self.assertEqual(full["median_umi_t5_good"], 2)

    def _grna_fixture(self, root, ledger_umi_count=None):
        """Matches, ledger and cohort manifest of one library (L1, one cell)."""
        match_dir = root / "output/grna_matches"
        assign_dir = root / "output/grna_assignment"
        match_dir.mkdir(parents=True)
        assign_dir.mkdir()
        guide_rows = [
            ("g1", "target1", "IBAR1", 1, "pair1", umi)
            for umi in ("AAAAAAAAAA", "CCCCCCCCCC", "GGGGGGGGGG")
        ] + [
            ("g2", "target2", "IBAR2", 2, "pair1", umi)
            for umi in ("TTTTTTTTTT", "ACACACACAC")
        ]
        matches = []
        annotations = {}
        for index, (guide, target, ibar, position, pair, umi) in enumerate(
            guide_rows
        ):
            matches.append(
                {
                    "read_id": f"read{index}",
                    "bc_wells": "A",
                    "grna_name": guide,
                    "target_gene": target,
                    "ibar_seq_corrected": ibar,
                    "ibar_seq": ibar,
                    "umi": umi,
                }
            )
            annotations[guide] = {
                "bc_wells": "0_A",
                "grna_name": guide,
                "target_gene": target,
                "ibar_seq_corrected": ibar,
                "ibar_seq_unresolved": "",
                "sublibrary": "L1",
                "position": position,
                "pair_id": pair,
            }
        ledger = pd.DataFrame(list(annotations.values()))
        if ledger_umi_count is not None:
            ledger["umi_count"] = [ledger_umi_count[g] for g in ledger["grna_name"]]
        pd.DataFrame(matches).to_csv(
            match_dir / "L1_grna_matches.tsv.gz", sep="\t", index=False
        )
        ledger.to_csv(assign_dir / "grna_umi_counts.csv.gz", index=False)
        work = root / "work"
        work.mkdir()
        (work / "cohort_manifest.json").write_text(
            json.dumps(
                {
                    "libraries": {
                        "L1": {
                            "global_index": 0,
                            "gex_good_base_barcodes": ["A"],
                            "t5_good_base_barcodes": ["A"],
                            "expected_gex_good_umi_total": 0,
                            "expected_t5_good_cells": 1,
                        }
                    }
                }
            )
        )
        return work

    def _run_grna(self, root, work):
        return downsample_grna(
            root / "output",
            work,
            root / "report",
            "L1",
            fractions=(0.5, 1.0),
            chunk_size=2,
            max_umi_edits=1,
        )

    def test_grna_rarefaction_reproduces_full_depth_pair_call(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            work = self._grna_fixture(root)
            destination = self._run_grna(root, work)
            curve = pd.read_csv(destination)
            full = curve[curve["fraction"] == 1].iloc[0]
            self.assertEqual(full["gex_grna_good_cells_t5"], 1)
            self.assertEqual(full["median_assignment_support_umi"], 5)
            self.assertEqual(full["precollapse_umis_all_barcodes"], 5)
            self.assertEqual(full["collapsed_umis_all_barcodes"], 5)
            self.assertEqual(full["collapsed_umis_t5_full_cohort"], 5)
            parity = json.loads(
                (root / "report/downsampling/grna_L1_ledger_parity.json").read_text()
            )
            self.assertEqual(parity["ledger_vintage"], "pre_v3_no_step4_record")
            self.assertEqual(parity["mismatches"], [])

    def test_pre_v3_ledger_difference_is_reported_not_asserted(self):
        """A ledger without the Step 4 record may differ by the old tie rule."""
        import contextlib
        import io

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            work = self._grna_fixture(root, ledger_umi_count={"g1": 4, "g2": 2})
            stderr = io.StringIO()
            with contextlib.redirect_stderr(stderr):
                destination = self._run_grna(root, work)
            self.assertTrue(destination.exists())
            parity = json.loads(
                (root / "report/downsampling/grna_L1_ledger_parity.json").read_text()
            )
            self.assertEqual(parity["ledger_vintage"], "pre_v3_no_step4_record")
            self.assertEqual(parity["ledger_collapsed_umis_all_barcodes"], 6)
            self.assertEqual(parity["downsample_collapsed_umis_all_barcodes"], 5)
            self.assertEqual(len(parity["mismatches"]), 1)
            self.assertIn("pre-v3 Step 4", stderr.getvalue())
            self.assertIn("Re-run Step 4", stderr.getvalue())

    def test_v3_ledger_difference_stops_the_downsample(self):
        from scripts import grna_io

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            work = self._grna_fixture(root, ledger_umi_count={"g1": 4, "g2": 2})
            assign_dir = root / "output/grna_assignment"
            grna_io.write_step_record(
                assign_dir / "grna_dedicated.record.json",
                step="step4", library=None, settings={}, inputs={},
                outputs={"counts": assign_dir / "grna_umi_counts.csv.gz"},
            )
            with self.assertRaisesRegex(AssertionError, "differs from the Step 4 ledger"):
                self._run_grna(root, work)

    def test_v3_ledger_in_parity_passes(self):
        from scripts import grna_io

        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            work = self._grna_fixture(root, ledger_umi_count={"g1": 3, "g2": 2})
            assign_dir = root / "output/grna_assignment"
            grna_io.write_step_record(
                assign_dir / "grna_dedicated.record.json",
                step="step4", library=None, settings={}, inputs={},
                outputs={"counts": assign_dir / "grna_umi_counts.csv.gz"},
            )
            self._run_grna(root, work)
            parity = json.loads(
                (root / "report/downsampling/grna_L1_ledger_parity.json").read_text()
            )
            self.assertEqual(parity["ledger_vintage"], "v3_step4_record")
            self.assertEqual(parity["mismatches"], [])


class PilotCellGuideDiagnosticTest(unittest.TestCase):
    def _synthetic_cells(self):
        gex = pd.DataFrame(
            {
                "bc_wells": [f"0_{value}" for value in "ABCDEF"],
                "base_barcode": list("ABCDEF"),
                "sublibrary": ["C1"] * 6,
                "mread_count": [100, 80, 70, 60, 50, 120],
                "tscp_count": [50, 40, 35, 30, 25, 60],
                "gene_count": [20, 18, 17, 16, 15, 22],
            }
        )
        guide_rows = []
        for barcode, position, umi in (
            ("0_A", 1, 3),
            ("0_A", 2, 2),
            ("0_B", 2, 5),
            ("0_C", 1, 5),
            ("0_D", 1, 2),
            ("0_F", 1, 5),
            ("0_F", 2, 5),
        ):
            guide_rows.append(
                {
                    "bc_wells": barcode,
                    "sublibrary": "C1",
                    "position": position,
                    "umi_count": umi,
                    "umi_count_raw": umi + 1,
                    "read_count": umi * 3,
                    "grna_name": f"g{position}",
                    "ibar_seq_corrected": f"I{position}",
                    "pair_id": "pair1",
                }
            )
        assignments = pd.DataFrame(
            [
                ("0_A", "complete", 3, 2, "singlet", 1, "pair1", "g1", "g2", None, None, 5),
                ("0_B", "inferred", 0, 5, "singlet", 1, "pair1", None, "g2", "g1", None, 5),
                ("0_C", "inferred", 5, 0, "singlet", 1, "pair1", "g1", None, None, "g2", 5),
                ("0_F", "complete", 5, 5, "multiplet", 2, "pair1", "g1", "g2", None, None, 10),
                ("0_F", "complete", 5, 5, "multiplet", 2, "pair2", "g1", "g2", None, None, 10),
            ],
            columns=[
                "bc_wells",
                "detection_status",
                "pos1_umi",
                "pos2_umi",
                "combo_type",
                "n_combos",
                "pair_id",
                "pos1_grna",
                "pos2_grna",
                "inferred_pos1_grna",
                "inferred_pos2_grna",
                "pair_umi_total",
            ],
        )
        return gex, pd.DataFrame(guide_rows), assignments

    def test_position_and_production_categories_partition_cells(self):
        gex, guides, assignments = self._synthetic_cells()
        cells = build_cell_diagnostic(gex, guides, assignments)
        self.assertEqual(len(cells), 6)
        observed = cells.set_index("bc_wells")
        self.assertEqual(
            observed.loc["0_A", "guide_evidence_category"],
            "both_positions_detected",
        )
        self.assertEqual(
            observed.loc["0_B", "production_call_category"],
            "inferred_pos1_missing_singlet",
        )
        self.assertEqual(
            observed.loc["0_C", "production_call_category"],
            "inferred_pos2_missing_singlet",
        )
        self.assertEqual(
            observed.loc["0_D", "production_call_category"],
            "subthreshold_evidence",
        )
        self.assertEqual(observed.loc["0_E", "production_call_category"], "no_guide_call")
        self.assertEqual(observed.loc["0_F", "production_call_category"], "multiplet")
        self.assertEqual(int(cells["is_t5_final_good"].sum()), 4)

    def test_raw_selection_is_deterministic_and_private_to_work_manifest(self):
        gex, guides, assignments = self._synthetic_cells()
        cells = build_cell_diagnostic(gex, guides, assignments)
        first = select_raw_diagnostic_cells(cells, maximum_per_category=1)
        second = select_raw_diagnostic_cells(cells, maximum_per_category=1)
        self.assertEqual(first, second)
        self.assertLessEqual(
            max(
                len(values)
                for values in first["libraries"]["C1"].values()
            ),
            1,
        )

    def test_wilson_interval_bounds_rate(self):
        lower, upper = wilson_interval(5, 20)
        self.assertLess(lower, 0.25)
        self.assertGreater(upper, 0.25)

    def test_absolute_depth_interpolation_and_c1_plateau_cap(self):
        libraries = ("C1", "C2", "T1", "T2")
        raw_rows = []
        metric_rows = []
        cell_rows = []
        curve_rows = []
        for library in libraries:
            gex_full = 30_000_000
            grna_full = 850_000 if library == "C1" else 1_200_000
            raw_rows.append(
                {
                    "sublibrary": library,
                    "gex_raw_read_pairs": gex_full,
                    "gex_valid_barcode_fraction": 0.8,
                    "gex_transcriptome_map_fraction": 0.5,
                    "grna_raw_read_pairs": grna_full,
                    "grna_valid_barcode_fraction": 0.9,
                    "grna_structure_extracted_reads": int(0.7 * grna_full),
                    "grna_exact_match_reads": int(0.6 * grna_full),
                    "grna_fuzzy_match_reads": 0,
                }
            )
            metric_rows.append(
                {
                    "sublibrary": library,
                    "gex_recovery_from_loaded": 0.5,
                    "final_recovery_from_loaded": 0.4,
                }
            )
            cell_rows.append(
                {
                    "sublibrary": library,
                    "mread_count": 6_000_000,
                }
            )
            for fraction in (0.5, 1.0):
                curve_rows.append(
                    {
                        "arm": "GEX",
                        "sublibrary": library,
                        "fraction": fraction,
                        "molecules_retained_all_barcodes": 1000 * fraction,
                        "molecules_retained": 800 * fraction,
                        "molecules_retained_t5_good": 600 * fraction,
                    }
                )
                curve_rows.append(
                    {
                        "arm": "gRNA",
                        "sublibrary": library,
                        "fraction": fraction,
                        "precollapse_umis_all_barcodes": 1000 * fraction,
                        "collapsed_umis_all_barcodes": 900 * fraction,
                        "matched_reads_gex_good": 5000 * fraction,
                        "precollapse_umis_gex_good": 800 * fraction,
                        "collapsed_umis_gex_good": 700 * fraction,
                        "collapsed_umis_t5_full_cohort": 600 * fraction,
                        "assignment_support_umis": 500 * fraction,
                        "gex_grna_good_cells_t5": 400 * fraction,
                    }
                )
        flow = build_typical_run_flow(
            pd.DataFrame(raw_rows),
            pd.DataFrame(metric_rows),
            pd.DataFrame(curve_rows),
            pd.DataFrame(cell_rows),
            {library: 1000 for library in libraries},
            example_loaded_cells=1000,
            example_gex_read_pairs=20_000_000,
            example_grna_read_pairs=1_000_000,
        )
        c1 = flow[
            (flow["sublibrary"] == "C1")
            & (flow["arm"] == "gRNA")
            & (flow["stage"] == "pilot_supported_raw_read_pairs_used")
        ].iloc[0]
        self.assertEqual(c1["library_estimate"], 850_000)
        self.assertEqual(c1["interpolation_status"], "capped_at_full_depth")
        c2 = flow[
            (flow["sublibrary"] == "C2")
            & (flow["arm"] == "gRNA")
            & (flow["stage"] == "pilot_supported_raw_read_pairs_used")
        ].iloc[0]
        self.assertEqual(c2["library_estimate"], 1_000_000)
        self.assertEqual(
            c2["interpolation_status"], "interpolated_within_measured_depth"
        )
        zero = build_typical_run_flow(
            pd.DataFrame(raw_rows),
            pd.DataFrame(metric_rows),
            pd.DataFrame(curve_rows),
            pd.DataFrame(cell_rows),
            {library: 1000 for library in libraries},
            example_loaded_cells=1000,
            example_gex_read_pairs=0,
            example_grna_read_pairs=0,
        )
        molecule_stages = zero[
            zero["unit"].isin(["umis", "read_pairs", "reads"])
            & ~zero["stage"].str.contains("fixed_cohort")
        ]
        self.assertTrue((molecule_stages["library_estimate"] == 0).all())


class PilotAuditSampleSummaryTest(unittest.TestCase):
    """agg_sample_summary.csv rows are selected by the sample column."""

    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.library = Path(temporary.name) / "gex_C1"
        (self.library / "process").mkdir(parents=True)

    def _native(self, samples):
        definition = {key: {} for key in bl.RUN_DEFINITION_KEYS}
        definition["schema"] = bl.RUN_DEFINITION_SCHEMA
        definition["samples"] = {name: {"wells": [], "winds": []} for name in samples}
        (self.library / "process" / bl.RUN_DEFINITION_NAME).write_text(json.dumps(definition))

    def _legacy(self, name):
        run = {"sample": {"samples": [{"name": name, "well_list": [["A1"]], "meta": False}]}}
        (self.library / "process" / bl.LEGACY_RUN_DEFINITION_NAME).write_text(json.dumps(run))

    def _summary(self, rows):
        pd.DataFrame(rows).to_csv(self.library / "agg_sample_summary.csv", index=False)

    def test_native_row_is_chosen_by_sample_not_position(self):
        self._native(["ctrl"])
        self._summary([
            {"sample": "other", "valid_barcode_fraction": 0.1, "sequencing_saturation": 0.1,
             "transcriptome_map_fraction": 0.1},
            {"sample": "ctrl", "valid_barcode_fraction": 0.7, "sequencing_saturation": 0.4,
             "transcriptome_map_fraction": 0.8, "loaded_cells": 16250},
        ])
        self.assertEqual(
            load_sample_summary(self.library, {"sublibrary_name": "C1"}),
            {"valid_barcode_fraction": 0.7, "sequencing_saturation": 0.4,
             "transcriptome_map_fraction": 0.8},
        )

    def test_native_samples_are_combined(self):
        self._native(["a", "b"])
        common = {"valid_barcode_fraction": 0.7, "transcriptome_map_fraction": 0.8}
        self._summary([
            {"sample": "a", "sequencing_saturation": 0.5, "number_of_tscp": 50,
             "number_of_mreads": 100, **common},
            {"sample": "b", "sequencing_saturation": 0.0, "number_of_tscp": 100,
             "number_of_mreads": 100, **common},
        ])
        result = load_sample_summary(self.library, {"sublibrary_name": "C1"})
        self.assertAlmostEqual(result["sequencing_saturation"], 0.25)
        self.assertEqual(result["valid_barcode_fraction"], 0.7)
        self._summary([
            {"sample": "a", "sequencing_saturation": 0.5, "number_of_tscp": 50,
             "number_of_mreads": 100, "valid_barcode_fraction": 0.7,
             "transcriptome_map_fraction": 0.8},
            {"sample": "b", "sequencing_saturation": 0.0, "number_of_tscp": 100,
             "number_of_mreads": 100, "valid_barcode_fraction": 0.6,
             "transcriptome_map_fraction": 0.8},
        ])
        with self.assertRaisesRegex(ValueError, "valid_barcode_fraction differs"):
            load_sample_summary(self.library, {"sublibrary_name": "C1"})

    def test_parse_made_library_uses_the_combine_spelling(self):
        self._legacy("Control")
        self._summary([
            {"sample": "Control_2", "valid_barcode_fraction": 0.679,
             "sequencing_saturation": 0.466, "transcriptome_map_fraction": 0.9},
        ])
        entry = {"sublibrary_name": "C2", "sample_name": "Control", "sample_sublib_index": 2}
        self.assertEqual(load_sample_summary(self.library, entry)["valid_barcode_fraction"], 0.679)
        with self.assertRaisesRegex(ValueError, "no row for the samples"):
            load_sample_summary(self.library, {**entry, "sample_sublib_index": 1})


class PilotAuditGuideUmiTest(unittest.TestCase):
    """The audit's UMI collapse is the shared rule of scripts/guide_umi.py."""

    def test_ties_are_broken_by_sequence_not_input_order(self):
        # Three one-read UMIs in a chain A-B-C: the parent of the tie is the
        # smaller sequence, whatever the input order.
        forward = {"AAAA": 1, "AAAC": 1, "AACC": 1}
        backward = dict(reversed(list(forward.items())))
        self.assertEqual(directional_umi_collapse(forward), 2)
        self.assertEqual(directional_umi_collapse(backward), 2)
        middle_first = {"AAAC": 1, "AAAA": 1, "AACC": 1}
        self.assertEqual(directional_umi_collapse(middle_first), 2)

    def test_count_condition_and_zero_edits(self):
        self.assertEqual(directional_umi_collapse({"AAAA": 3, "AAAC": 2}), 1)
        self.assertEqual(directional_umi_collapse({"AAAA": 2, "AAAC": 2}), 2)
        self.assertEqual(directional_umi_collapse({"AAAA": 3, "AAAC": 1}, max_edits=0), 2)
        self.assertEqual(directional_umi_collapse({}), 0)


if __name__ == "__main__":
    unittest.main()
