"""Tests of scripts/pipeline_config.py.

Covers DESIGN.md section 10 (loading, legacy translation, accessors) with the
config keys of sections 4.2, 5.1, 7.5, 7.6 and 8.
"""

import copy
import dataclasses
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
import warnings
from pathlib import Path

import yaml

from scripts import pipeline_config as pc

ROOT = Path(__file__).resolve().parents[1]
TRACKED_CONFIGS = (
    "config.yaml",
    "config_dual.yaml",
    "config_single.yaml",
    "config_rgupta.yaml",
    "config_rgupta_single.yaml",
    "config_rgupta_single_no_ibar.yaml",
)


def legacy_config():
    """A config in the pre-v3 form (the shape of the repository's config.yaml)."""
    return {
        "paths": {"genome_dir": "/medpop/rgupta/Jiahao/reference_genome/genome"},
        "splitpipe": {"kit": "WT", "chemistry": "v3", "sample_wells": "A1-B12", "threads": 16},
        "barcode_extraction": {"bc_max_edit_dist": 1, "min_r1_length": 20, "min_r2_length": 50},
        "libraries": [
            {"sublibrary_name": "C1", "gex_prefix": "GEX_C1", "grna_prefix": "GUIDE_C1",
             "sample_name": "Control"},
            {"sublibrary_name": "T1", "gex_prefix": "GEX_T1", "grna_prefix": "GUIDE_T1",
             "sample_name": "Treatment"},
        ],
    }


def layout_config():
    """A config in the v3 form."""
    return {
        "barcode_layout": {
            "schema": 1,
            "read_structure": "v3",
            "round1": {"sets": ["csm-B-R1-rank2"]},
            "round2": {"sets": ["csm-B-L-rank2"]},
            "round3": {"sets": ["csm-B-L-rank3"]},
            "samples": {"ctrl": "A1:H6", "drugA": "A7:H12"},
        },
        "libraries": [
            {"sublibrary_name": "S1", "gex_prefix": "GEX_S1", "grna_prefix": "GUIDE_S1"},
            {"sublibrary_name": "S2", "gex_prefix": "GEX_S2", "grna_prefix": "GUIDE_S2",
             "samples": {"solo": "all"}},
        ],
    }


class ConfigCase(unittest.TestCase):
    def setUp(self):
        pc.reset_legacy_warnings()
        self.addCleanup(pc.reset_legacy_warnings)
        caught = warnings.catch_warnings()
        caught.__enter__()
        self.addCleanup(caught.__exit__, None, None, None)
        warnings.simplefilter("ignore", pc.LegacyConfigWarning)

    def assert_error(self, function, *arguments, fragment):
        with self.assertRaises(pc.ConfigError) as caught:
            function(*arguments)
        self.assertIn(fragment, str(caught.exception))
        return str(caught.exception)


class LoadConfigTest(ConfigCase):
    def write(self, cfg):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        path = Path(folder.name) / "config.yaml"
        path.write_text(yaml.safe_dump(cfg) if not isinstance(cfg, str) else cfg)
        return path

    def test_returns_the_raw_config_untranslated(self):
        cfg = legacy_config()
        loaded = pc.load_config(self.write(cfg))
        self.assertEqual(loaded, cfg)
        self.assertNotIn("barcode_layout", loaded)
        self.assertNotIn(pc.TRANSLATION_KEY, loaded)

    def test_loading_emits_no_deprecation_warning(self):
        path = self.write(legacy_config())
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            pc.load_config(path)
        self.assertEqual(caught, [])

    def test_errors_carry_the_file_name(self):
        cfg = layout_config()
        cfg["barcode_layout"]["sample"] = {}
        path = self.write(cfg)
        message = self.assert_error(pc.load_config, path, fragment="barcode_layout.sample is not recognised")
        self.assertTrue(message.startswith(f"{path}: "))
        self.assertIn("Did you mean 'samples'?", message)

    def test_non_mapping_and_reserved_key(self):
        self.assert_error(pc.load_config, self.write("- a\n- b\n"), fragment="must be a YAML mapping")
        cfg = legacy_config()
        cfg[pc.TRANSLATION_KEY] = {"layout": None}
        self.assert_error(pc.load_config, self.write(cfg), fragment="is reserved for the pipeline")

    def test_both_layout_forms_are_rejected_at_load(self):
        cfg = layout_config()
        cfg["splitpipe"] = {"kit": "WT", "threads": 4}
        message = self.assert_error(pc.load_config, self.write(cfg), fragment="both a barcode_layout block")
        self.assertIn("splitpipe.kit", message)
        self.assertIn("docs/MIGRATING_TO_V3.md", message)

    def test_tracked_configs_load_and_translate(self):
        for name in TRACKED_CONFIGS:
            path = ROOT / name
            if not path.exists():
                continue
            with self.subTest(config=name):
                cfg = pc.load_config(path)
                translated = pc.translate_legacy(cfg, path)
                self.assertEqual(
                    translated[pc.TRANSLATION_KEY]["layout"],
                    {"kit": "WT", "chemistry": 3, "sample_wells": "A1-B12"},
                )
                self.assertEqual(pc.decoder_profile(cfg, "gex").min_barcode_read_length, 58)


class ValidateBlocksTest(ConfigCase):
    def test_valid_configs_pass(self):
        pc.validate_blocks(legacy_config())
        pc.validate_blocks(layout_config())
        pc.validate_blocks(pc.translate_legacy(legacy_config()))
        pc.validate_blocks({})

    def test_unknown_keys_in_every_block(self):
        def with_block(name, value, base=layout_config):
            cfg = base()
            cfg[name] = value
            return cfg

        def with_layout(**updates):
            cfg = layout_config()
            cfg["barcode_layout"].update(updates)
            return cfg

        def with_library(**updates):
            cfg = layout_config()
            cfg["libraries"][0].update(updates)
            return cfg

        cases = {
            "barcode_layout.rounds is not recognised": with_layout(rounds={}),
            "barcode_layout.round2.set is not recognised": with_layout(round2={"set": ["x"]}),
            "barcode_layout.round1.wells is not accepted": with_layout(
                round1={"sets": ["x"], "wells": "all"}
            ),
            "barcode_layout.read_structure.bc4 is not recognised": with_layout(
                read_structure={"umi": [0, 10], "bc4": [1, 2]}
            ),
            "barcode_layout.read_structure.linkers[0].seq is not recognised": with_layout(
                read_structure={"linkers": [{"span": [18, 30], "seq": "ACGT"}]}
            ),
            "barcode_decoding.rna is not recognised": with_block("barcode_decoding", {"rna": {}}),
            "barcode_decoding.gex.max_dist is not recognised": with_block(
                "barcode_decoding", {"gex": {"max_dist": 1}}
            ),
            "barcode_decoding.grna.calibration.first is not recognised": with_block(
                "barcode_decoding", {"grna": {"calibration": {"first": 0}}}
            ),
            "auto_detect.on_mismach is not recognised": with_block(
                "auto_detect", {"on_mismach": "warn"}
            ),
            "auto_detect.min_valid_fraction.rna is not recognised": with_block(
                "auto_detect", {"min_valid_fraction": {"rna": 0.5}}
            ),
            "cell_calling.max_cells is not recognised": with_block("cell_calling", {"max_cells": 5}),
            "gex_output.gene_name is not recognised": with_block("gex_output", {"gene_name": "symbol"}),
            "libraries[0].sample is not recognised": with_library(sample="ctrl"),
            "libraries[0].gex_fastqs[0].R1 is not recognised": with_library(
                gex_fastqs=[{"R1": "a", "r2": "b"}]
            ),
        }
        for fragment, cfg in cases.items():
            with self.subTest(fragment=fragment):
                self.assert_error(pc.validate_blocks, cfg, fragment=fragment)

    def test_typos_get_a_suggestion(self):
        cfg = layout_config()
        cfg["auto_detect"] = {"on_mismach": "warn"}
        message = self.assert_error(pc.validate_blocks, cfg, fragment="not recognised")
        self.assertIn("Did you mean 'on_mismatch'?", message)

    def test_blocks_must_be_mappings(self):
        for name in ("barcode_layout", "barcode_decoding", "auto_detect", "cell_calling", "gex_output"):
            cfg = layout_config()
            cfg[name] = ["a"]
            with self.subTest(block=name):
                self.assert_error(pc.validate_blocks, cfg, fragment=f"{name} must be a mapping")
        cfg = layout_config()
        cfg["barcode_layout"] = None
        self.assert_error(pc.validate_blocks, cfg, fragment="barcode_layout must be a mapping")
        cfg = layout_config()
        cfg["barcode_layout"]["samples"] = "A1:H12"
        self.assert_error(pc.validate_blocks, cfg, fragment="barcode_layout.samples must be a mapping")
        cfg = layout_config()
        cfg["barcode_layout"][1] = "x"
        self.assert_error(pc.validate_blocks, cfg, fragment="non-string key 1")

    def test_library_entries(self):
        cfg = layout_config()
        cfg["libraries"][1]["sublibrary_name"] = "S1"
        self.assert_error(
            pc.validate_blocks, cfg,
            fragment="libraries[1].sublibrary_name repeats libraries[0].sublibrary_name",
        )
        cfg = layout_config()
        cfg["libraries"][1]["gex_prefix"] = "GEX_S1"
        self.assert_error(pc.validate_blocks, cfg, fragment="libraries[1].gex_prefix repeats")
        cfg = layout_config()
        cfg["libraries"][1]["grna_prefix"] = "GUIDE_S1"
        self.assert_error(pc.validate_blocks, cfg, fragment="libraries[1].grna_prefix repeats")
        cfg = layout_config()
        cfg["libraries"] = []
        self.assert_error(pc.validate_blocks, cfg, fragment="libraries must be a non-empty list")
        cfg = layout_config()
        del cfg["libraries"][0]["sublibrary_name"]
        self.assert_error(
            pc.validate_blocks, cfg, fragment="libraries[0].sublibrary_name must be a non-empty string"
        )
        cfg = layout_config()
        cfg["libraries"][0]["samples"] = "A1"
        self.assert_error(pc.validate_blocks, cfg, fragment="libraries[0].samples must be a mapping")

    def test_prefix_must_be_a_string(self):
        # A list or mapping used to escape as "TypeError: unhashable type".
        for field, explicit in (("gex_prefix", "gex_fastqs"), ("grna_prefix", "grna_fastqs")):
            for value in (["GEX_A", "GEX_B"], {"lane1": "GEX_A"}, 470677036, True):
                cfg = layout_config()
                cfg["libraries"][0][field] = value
                with self.subTest(field=field, value=value):
                    message = self.assert_error(
                        pc.validate_blocks, cfg, fragment=f"libraries[0].{field} must be"
                    )
                    self.assertIn(f"libraries[0].{explicit}", message)

    def test_explicit_fastq_lists(self):
        cfg = layout_config()
        cfg["libraries"][0]["gex_fastqs"] = [{"r1": "a_R1.fastq.gz", "r2": "a_R2.fastq.gz"}]
        cfg["libraries"][0]["grna_fastqs"] = [{"r1": "g_R1.fastq.gz", "r2": "g_R2.fastq.gz"}]
        pc.validate_blocks(cfg)
        cfg["libraries"][0]["gex_fastqs"] = []
        self.assert_error(pc.validate_blocks, cfg, fragment="gex_fastqs must be a non-empty list")
        cfg["libraries"][0]["gex_fastqs"] = [{"r1": "a_R1.fastq.gz"}]
        self.assert_error(pc.validate_blocks, cfg, fragment="gex_fastqs[0].r2 must be a path")

    def test_library_helpers(self):
        cfg = layout_config()
        self.assertEqual(pc.library_names(cfg), ["S1", "S2"])
        self.assertEqual(pc.library_entry(cfg, "S2")["gex_prefix"], "GEX_S2")
        message = self.assert_error(pc.library_entry, cfg, "S3", fragment="library 'S3' is not in")
        self.assertIn("S1, S2", message)


class TranslateLegacyTest(ConfigCase):
    def test_fills_the_v3_blocks(self):
        translated = pc.translate_legacy(legacy_config())
        self.assertEqual(
            translated["barcode_layout"],
            {
                "schema": 1,
                "read_structure": "v3",
                "round1": {"sets": ["parse-n141_R1_v3_8"]},
                "round2": {"sets": ["parse-v1"]},
                "round3": {"sets": ["parse-R3_v3"]},
            },
        )
        wells = translated["libraries"][0]["samples"]["Control"].split(",")
        self.assertEqual(len(wells), 24)
        self.assertEqual((wells[0], wells[11], wells[12], wells[-1]), ("A1", "A12", "B1", "B12"))
        self.assertEqual(list(translated["libraries"][1]["samples"]), ["Treatment"])
        self.assertEqual(
            translated["barcode_decoding"],
            {"grna": {"max_distance": 1, "min_cdna_length": 20, "min_barcode_read_length": 50}},
        )
        # DESIGN.md section 15.1: the kit never yields a cell bound.
        self.assertNotIn("cell_calling", translated)
        self.assertEqual(
            translated[pc.TRANSLATION_KEY],
            {
                "layout": {"kit": "WT", "chemistry": 3, "sample_wells": "A1-B12"},
                "barcode_decoding": ["bc_max_edit_dist", "min_r1_length", "min_r2_length"],
                "cell_calling": [],
            },
        )

    def test_legacy_keys_stay_and_the_input_is_not_modified(self):
        cfg = legacy_config()
        before = copy.deepcopy(cfg)
        translated = pc.translate_legacy(cfg)
        self.assertEqual(cfg, before)
        self.assertEqual(translated["splitpipe"], before["splitpipe"])
        self.assertEqual(translated["barcode_extraction"], before["barcode_extraction"])
        self.assertEqual(translated["libraries"][0]["sample_name"], "Control")
        self.assertEqual(translated["paths"], before["paths"])
        translated["libraries"][0]["gex_prefix"] = "changed"
        self.assertEqual(cfg["libraries"][0]["gex_prefix"], "GEX_C1")

    def test_translation_is_idempotent(self):
        once = pc.translate_legacy(legacy_config())
        self.assertIs(pc.translate_legacy(once), once)
        self.assertEqual(pc.translate_legacy(copy.deepcopy(once)), once)
        self.assertEqual(pc.decoder_profile(once, "grna"), pc.decoder_profile(legacy_config(), "grna"))

    def test_legacy_dash_spec_is_expanded_with_parse_semantics(self):
        cfg = legacy_config()
        cfg["splitpipe"]["sample_wells"] = "A1-B6"  # a row-major run of 18 wells for Parse
        wells = pc.translate_legacy(cfg)["libraries"][0]["samples"]["Control"].split(",")
        self.assertEqual(len(wells), 18)
        self.assertEqual(wells[-1], "B6")
        self.assertIn("A12", wells)
        cfg["splitpipe"]["sample_wells"] = "A1:B6"
        wells = pc.translate_legacy(cfg)["libraries"][0]["samples"]["Control"].split(",")
        self.assertEqual(len(wells), 12)

    def test_each_legacy_key_warns_once_per_process(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            pc.translate_legacy(legacy_config())
            pc.translate_legacy(legacy_config())
            pc.decoder_profile(legacy_config(), "grna")
        messages = [str(item.message) for item in caught]
        self.assertTrue(all(item.category is pc.LegacyConfigWarning for item in caught))
        self.assertEqual(len(messages), 7)
        for key in (
            "splitpipe.kit", "splitpipe.chemistry", "splitpipe.sample_wells",
            "libraries[].sample_name", "barcode_extraction.bc_max_edit_dist",
            "barcode_extraction.min_r1_length", "barcode_extraction.min_r2_length",
        ):
            self.assertEqual(sum(f"config key {key} is deprecated" in m for m in messages), 1, key)
        self.assertTrue(all("docs/MIGRATING_TO_V3.md" in m for m in messages))
        pc.reset_legacy_warnings()
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            pc.translate_legacy(legacy_config())
        self.assertEqual(len(caught), 7)

    def test_layout_config_is_left_alone_and_warns_nothing(self):
        cfg = layout_config()
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            translated = pc.translate_legacy(cfg)
        self.assertEqual(caught, [])
        self.assertEqual(
            translated[pc.TRANSLATION_KEY],
            {"layout": None, "barcode_decoding": [], "cell_calling": []},
        )
        self.assertEqual({k: v for k, v in translated.items() if k != pc.TRANSLATION_KEY}, cfg)
        self.assertFalse(pc.is_legacy_layout(cfg))
        self.assertTrue(pc.is_legacy_layout(legacy_config()))
        self.assertTrue(pc.is_legacy_layout(pc.translate_legacy(legacy_config())))

    def test_both_layout_forms(self):
        cfg = layout_config()
        cfg["splitpipe"] = {"kit": "WT", "chemistry": "v3", "sample_wells": "A1-B12"}
        message = self.assert_error(pc.translate_legacy, cfg, "my.yaml", fragment="both a barcode_layout block")
        self.assertTrue(message.startswith("my.yaml: "))
        self.assertIn("splitpipe.kit, splitpipe.chemistry, splitpipe.sample_wells", message)
        cfg = layout_config()
        cfg["libraries"][0]["sample_name"] = "Control"
        message = self.assert_error(pc.translate_legacy, cfg, fragment="both a barcode_layout block")
        self.assertIn("libraries[0].sample_name", message)
        cfg = layout_config()
        cfg["splitpipe"] = {"threads": 16, "memory_gb": 64}  # not layout keys
        self.assertIsNone(pc.translate_legacy(cfg)[pc.TRANSLATION_KEY]["layout"])

    def test_legacy_key_with_its_replacement(self):
        cfg = legacy_config()
        cfg["barcode_decoding"] = {"grna": {"max_distance": 1}}
        message = self.assert_error(pc.translate_legacy, cfg, fragment="both barcode_extraction.bc_max_edit_dist")
        self.assertIn("barcode_decoding.grna.max_distance", message)
        cfg["barcode_decoding"] = {"grna": {"mode": "parity"}, "gex": {"max_distance": 1}}
        translated = pc.translate_legacy(cfg)
        self.assertEqual(
            translated["barcode_decoding"]["grna"],
            {"mode": "parity", "max_distance": 1, "min_cdna_length": 20, "min_barcode_read_length": 50},
        )
        self.assertEqual(translated["barcode_decoding"]["gex"], {"max_distance": 1})
        self.assertEqual(cfg["barcode_decoding"]["grna"], {"mode": "parity"})

    def test_incomplete_legacy_layout(self):
        for missing in ("kit", "chemistry", "sample_wells"):
            cfg = legacy_config()
            del cfg["splitpipe"][missing]
            with self.subTest(missing=missing):
                self.assert_error(pc.translate_legacy, cfg, fragment=f"splitpipe.{missing} is missing")
        cfg = legacy_config()
        del cfg["libraries"][1]["sample_name"]
        self.assert_error(pc.translate_legacy, cfg, fragment="libraries[1].sample_name must be a non-empty string")
        cfg = legacy_config()
        cfg["libraries"][0]["samples"] = {"x": "A1"}
        self.assert_error(pc.translate_legacy, cfg, fragment="libraries[0].samples needs a barcode_layout block")

    def test_config_without_any_layout_key_translates_to_no_layout(self):
        cfg = {"libraries": [{"sublibrary_name": "S1"}], "barcode_extraction": {"min_r1_length": 30}}
        translated = pc.translate_legacy(cfg)
        self.assertNotIn("barcode_layout", translated)
        self.assertIsNone(translated[pc.TRANSLATION_KEY]["layout"])
        self.assertNotIn("cell_calling", translated)
        self.assertEqual(pc.decoder_profile(cfg, "grna").min_cdna_length, 30)
        self.assert_error(pc.library_samples, cfg, "S1", fragment="has no samples")

    def test_chemistry_spellings(self):
        for value, number in (("v3", 3), ("V3", 3), (3, 3), ("3", 3), ("v2", 2), (2, 2), ("v1", 1), (1, 1)):
            self.assertEqual(pc.chemistry_number(value), number)
        for value in ("v4", 0, "three", None, True, 3.0):
            with self.subTest(value=value):
                self.assert_error(pc.chemistry_number, value, fragment="chemistry must be one of")

    def test_kits_and_chemistries(self):
        expected = {
            ("WT", "v3"): (["parse-n141_R1_v3_8"], ["parse-v1"], ["parse-R3_v3"], "v3"),
            ("WT", "v2"): (["parse-n99_v5"], ["parse-v1"], ["parse-v1"], "v2"),
            ("WT", 1): (["parse-v2"], ["parse-v1"], ["parse-v1"], "v2"),
            ("WT_mini", "v3"): (["parse-n38_R1_v3_8"], ["parse-v1"], ["parse-R3_v3"], "v3"),
            ("wt-mega", 3): (["parse-n302_R1_v3_8"], ["parse-v1"], ["parse-R3_v3"], "v3"),
            ("WT_mega", "v2"): (["parse-n198_v5"], ["parse-v1"], ["parse-v1"], "v2"),
            ("WT_mini", "v2"): (["parse-n24_v4"], ["parse-v1"], ["parse-v1"], "v2"),
            ("WT_penta", "v3"): (
                ["parse-n302_R1_v3_8"], ["parse-r2_megaPlus"], ["parse-r3_megaPlus"], "v3",
            ),
        }
        for (kit, chemistry), (round1, round2, round3, structure) in expected.items():
            cfg = legacy_config()
            cfg["splitpipe"].update(kit=kit, chemistry=chemistry)
            with self.subTest(kit=kit, chemistry=chemistry):
                translated = pc.translate_legacy(cfg)
                layout = translated["barcode_layout"]
                self.assertEqual(
                    (layout["round1"]["sets"], layout["round2"]["sets"], layout["round3"]["sets"]),
                    (round1, round2, round3),
                )
                self.assertEqual(layout["read_structure"], structure)
                self.assertNotIn("cell_calling", translated)

    def test_unsupported_kits(self):
        cfg = legacy_config()
        cfg["splitpipe"]["kit"] = "WT_mega_384"
        self.assert_error(pc.translate_legacy, cfg, fragment="defines samples by two barcode rounds")
        cfg["splitpipe"]["kit"] = "WT_penta_384"
        self.assert_error(pc.translate_legacy, cfg, fragment="defines samples by two barcode rounds")
        cfg["splitpipe"]["kit"] = "custom_1"
        message = self.assert_error(pc.translate_legacy, cfg, fragment="is not a known kit")
        self.assertIn("WT v3", message)
        cfg["splitpipe"].update(kit="WT_penta", chemistry="v2")
        self.assert_error(pc.translate_legacy, cfg, fragment="is not a known kit")

    def test_invalid_legacy_well_spec_names_the_key(self):
        cfg = legacy_config()
        cfg["splitpipe"]["sample_wells"] = "A1-Z9"
        self.assert_error(pc.translate_legacy, cfg, "c.yaml", fragment="c.yaml: config key splitpipe.sample_wells:")


class CellCallingTest(ConfigCase):
    def test_defaults(self):
        self.assertEqual(
            pc.cell_calling_options(layout_config()),
            {
                "input_min_tscp": 1,
                "expected_cells_per_sublibrary": None,
                "max_cells_per_sublibrary": None,
                "loaded_cells_per_sublibrary": None,
                "scale_by_sample_wells": True,
                "cell_umi_threshold": None,
            },
        )

    def test_legacy_config_gets_no_bound_from_the_kit(self):
        options = pc.cell_calling_options(legacy_config())
        self.assertIsNone(options["max_cells_per_sublibrary"])
        self.assertIsNone(options["expected_cells_per_sublibrary"])
        self.assertIsNone(options["loaded_cells_per_sublibrary"])

    def test_configured_bound_is_kept_for_a_legacy_config(self):
        cfg = legacy_config()
        cfg["cell_calling"] = {"expected_cells_per_sublibrary": 20_000}
        options = pc.cell_calling_options(cfg)
        self.assertEqual(options["expected_cells_per_sublibrary"], 20_000)
        self.assertIsNone(options["max_cells_per_sublibrary"])
        cfg["cell_calling"] = {"max_cells_per_sublibrary": 80_000, "scale_by_sample_wells": False}
        options = pc.cell_calling_options(cfg)
        self.assertEqual(options["max_cells_per_sublibrary"], 80_000)
        self.assertFalse(options["scale_by_sample_wells"])

    def test_kallisto_threshold_is_translated(self):
        cfg = layout_config()
        cfg["gex_alignment"] = {"backend": "kallisto", "kallisto": {"cell_umi_threshold": 500}}
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            options = pc.cell_calling_options(cfg)
        self.assertEqual(options["cell_umi_threshold"], 500)
        self.assertEqual(len(caught), 1)
        self.assertIn("gex_alignment.kallisto.cell_umi_threshold is deprecated", str(caught[0].message))
        self.assertEqual(pc.translate_legacy(cfg)[pc.TRANSLATION_KEY]["cell_calling"], ["cell_umi_threshold"])
        cfg["cell_calling"] = {"cell_umi_threshold": 500}
        self.assertEqual(pc.cell_calling_options(cfg)["cell_umi_threshold"], 500)
        cfg["cell_calling"] = {"cell_umi_threshold": 300}
        self.assert_error(pc.cell_calling_options, cfg, fragment="differ; keep cell_calling.cell_umi_threshold only")

    def test_invalid_values(self):
        cases = {
            "are both set": {"expected_cells_per_sublibrary": 100, "max_cells_per_sublibrary": 300},
            "expected_cells_per_sublibrary must be a positive number": {"expected_cells_per_sublibrary": 0},
            "max_cells_per_sublibrary must be an integer of at least 1": {"max_cells_per_sublibrary": 0},
            "input_min_tscp must be an integer of at least 1": {"input_min_tscp": 0},
            "scale_by_sample_wells must be true or false": {"scale_by_sample_wells": "yes"},
            "cell_umi_threshold must be an integer of at least 1": {"cell_umi_threshold": 1.5},
        }
        for fragment, block in cases.items():
            cfg = layout_config()
            cfg["cell_calling"] = block
            with self.subTest(fragment=fragment):
                self.assert_error(pc.cell_calling_options, cfg, fragment=fragment)
                self.assert_error(pc.validate_blocks, cfg, fragment=fragment)


class DecoderProfileTest(ConfigCase):
    def test_gex_defaults_reproduce_parse_preprocess(self):
        profile = pc.decoder_profile(layout_config(), "gex")
        self.assertEqual(
            profile,
            pc.DecoderProfile(
                arm="gex", mode="parity", max_distance=2,
                calibration_first_record=2_999_999, calibration_n_records=1_000_000,
                calibration_fallback_head=True, min_cdna_length=45, min_barcode_read_length=58,
                min_posterior=0.99, e_chem=(0.004, 0.004, 0.004), junk_rate=0.15, alpha=0.0,
                prior_min_count=None,
            ),
        )

    def test_grna_defaults_reproduce_step2(self):
        profile = pc.decoder_profile(layout_config(), "grna")
        self.assertEqual(
            (profile.arm, profile.mode, profile.max_distance, profile.calibration_first_record,
             profile.calibration_n_records, profile.calibration_fallback_head,
             profile.min_cdna_length, profile.min_barcode_read_length),
            ("grna", "parity", 1, 0, 200_000, False, 20, 50),
        )

    def test_gex_barcode_read_length_follows_the_read_structure(self):
        cfg = layout_config()
        cfg["barcode_layout"]["read_structure"] = "v2"
        self.assertEqual(pc.decoder_profile(cfg, "gex").min_barcode_read_length, 86)
        cfg["barcode_decoding"] = {"gex": {"min_barcode_read_length": 60}}
        self.assertEqual(pc.decoder_profile(cfg, "gex").min_barcode_read_length, 60)
        legacy = legacy_config()
        self.assertEqual(pc.decoder_profile(legacy, "gex").min_barcode_read_length, 58)
        legacy["splitpipe"]["chemistry"] = "v2"
        self.assertEqual(pc.decoder_profile(legacy, "gex").min_barcode_read_length, 86)
        bare = {"libraries": [{"sublibrary_name": "S1"}]}
        self.assert_error(pc.decoder_profile, bare, "gex", fragment="defaults to the read-structure length")
        self.assertEqual(pc.decoder_profile(bare, "grna").min_barcode_read_length, 50)

    def test_legacy_values_reach_the_grna_profile_only(self):
        cfg = legacy_config()
        cfg["barcode_extraction"] = {"bc_max_edit_dist": 2, "min_r1_length": 25, "min_r2_length": 58}
        grna = pc.decoder_profile(cfg, "grna")
        self.assertEqual((grna.max_distance, grna.min_cdna_length, grna.min_barcode_read_length), (2, 25, 58))
        gex = pc.decoder_profile(cfg, "gex")
        self.assertEqual((gex.max_distance, gex.min_cdna_length, gex.min_barcode_read_length), (2, 45, 58))

    def test_overrides(self):
        cfg = layout_config()
        cfg["barcode_decoding"] = {
            "gex": {
                "mode": "quality", "max_distance": 1, "min_cdna_length": 30,
                "calibration": {"n_records": 5000},
                "min_posterior": 0.95, "e_chem": [0.001, 0.002, 0.003], "junk_rate": 0.2,
                "alpha": 1, "prior_min_count": 10,
            },
            "grna": {"calibration": {"first_record": 100, "fallback_head": True}, "e_chem": 0.01},
        }
        gex = pc.decoder_profile(cfg, "gex")
        self.assertEqual((gex.mode, gex.max_distance, gex.min_cdna_length), ("quality", 1, 30))
        self.assertEqual(
            (gex.calibration_first_record, gex.calibration_n_records, gex.calibration_fallback_head),
            (2_999_999, 5000, True),
        )
        self.assertEqual(
            (gex.min_posterior, gex.e_chem, gex.junk_rate, gex.alpha, gex.prior_min_count),
            (0.95, (0.001, 0.002, 0.003), 0.2, 1.0, 10),
        )
        self.assertIsInstance(gex.alpha, float)
        grna = pc.decoder_profile(cfg, "grna")
        self.assertEqual(
            (grna.calibration_first_record, grna.calibration_n_records, grna.calibration_fallback_head),
            (100, 200_000, True),
        )
        self.assertEqual(grna.e_chem, (0.01, 0.01, 0.01))

    def test_profile_is_frozen_and_serialises(self):
        profile = pc.decoder_profile(layout_config(), "gex")
        with self.assertRaises(dataclasses.FrozenInstanceError):
            profile.max_distance = 0
        as_dict = profile.to_dict()
        self.assertEqual(list(as_dict), [field.name for field in dataclasses.fields(pc.DecoderProfile)])
        self.assertEqual(as_dict["e_chem"], [0.004, 0.004, 0.004])
        self.assertEqual(as_dict["calibration_first_record"], 2_999_999)
        self.assertEqual(yaml.safe_load(yaml.safe_dump(as_dict)), as_dict)
        self.assertEqual({profile: 1}[pc.decoder_profile(layout_config(), "gex")], 1)

    def test_invalid_values(self):
        cases = {
            "mode must be one of parity, quality": {"mode": "bayes"},
            "max_distance must be 0, 1 or 2": {"max_distance": 3},
            "max_distance must be 0, 1 or 2 (got True)": {"max_distance": True},
            "min_cdna_length must be an integer of at least 0": {"min_cdna_length": -1},
            "min_barcode_read_length must be an integer of at least 0": {"min_barcode_read_length": "58"},
            "calibration must be a mapping": {"calibration": 1000},
            "calibration.first_record must be an integer of at least 0": {"calibration": {"first_record": -1}},
            "calibration.n_records must be an integer of at least 1": {"calibration": {"n_records": 0}},
            "calibration.fallback_head must be true or false": {"calibration": {"fallback_head": 1}},
            "min_posterior must be a number between 0 and 1": {"min_posterior": 1.5},
            "min_posterior must be above 0": {"min_posterior": 0},
            "junk_rate below 1": {"junk_rate": 1},
            "e_chem must be one number or three": {"e_chem": [0.1, 0.2]},
            "each at least 0 and below 1": {"e_chem": 1.0},
            "alpha must be a number of at least 0": {"alpha": -0.5},
            "prior_min_count must be an integer of at least 0": {"prior_min_count": 2.5},
        }
        for fragment, block in cases.items():
            for arm in pc.ARMS:
                cfg = layout_config()
                cfg["barcode_decoding"] = {arm: block}
                with self.subTest(fragment=fragment, arm=arm):
                    message = self.assert_error(pc.decoder_profile, cfg, arm, fragment=fragment)
                    self.assertIn(f"barcode_decoding.{arm}", message)
                    self.assert_error(pc.validate_blocks, cfg, fragment=fragment)

    def test_unknown_arm(self):
        self.assert_error(pc.decoder_profile, layout_config(), "rna", fragment="arm must be one of gex, grna")


class AutoDetectTest(ConfigCase):
    def test_defaults(self):
        options = pc.auto_detect_options(layout_config())
        self.assertEqual(set(options), set(pc.AUTO_DETECT_SPEC))
        self.assertIs(options["enabled"], True)
        self.assertEqual(options["on_mismatch"], "error")
        self.assertIs(options["allow_small_input"], False)
        self.assertEqual(options["on_missing_cell_bound"], "error")
        self.assertEqual(options["on_cell_bound"], "error")
        self.assertEqual(options["min_valid_fraction"], {"gex": 0.30, "grna": 0.60})
        self.assertEqual(options["sample_head_records"], 100_000)
        self.assertEqual(options["sample_window_first_record"], 3_000_000)
        self.assertEqual(options["max_offlayout_fraction"], 0.01)
        self.assertEqual(options["min_linker_ratio"], 3.0)
        for name, (default, _) in pc.AUTO_DETECT_SPEC.items():
            self.assertEqual(options[name], default, name)

    def test_detector_constants_are_config_keys(self):
        """A1b, A8b, A9 and B3 settings that wave 1 held as module constants."""
        options = pc.auto_detect_options(layout_config())
        expected = {
            "grna_tso_offset": 7, "grna_tso_offset_tolerance": 1, "grna_tso_max_edit": 3,
            "cells_per_well_gross_factor": 3.0, "lane_noise_factor": 2.0,
            "lane_min_dispersion": 3.0, "warn_arm_concordance": 0.50,
            "min_arm_concordance": 0.30, "min_overlap_fraction": 0.30, "min_arm_overlap": 0.5,
        }
        for name, value in expected.items():
            self.assertEqual(options[name], value, name)
        self.assertIsInstance(options["grna_tso_offset"], int)
        # The withdrawn raw-share-times-chance keys are no longer accepted.
        for name in ("min_arm_concordance_ratio", "min_overlap_chance_ratio"):
            self.assertNotIn(name, pc.AUTO_DETECT_SPEC)
            cfg = layout_config()
            cfg["auto_detect"] = {name: 3.0}
            with self.assertRaises(pc.ConfigError) as caught:
                pc.auto_detect_options(cfg)
            self.assertIn(name, str(caught.exception))
        cfg = layout_config()
        cfg["auto_detect"] = {"grna_tso_offset": 9, "grna_tso_max_edit": 2,
                              "cells_per_well_gross_factor": 2.5, "lane_noise_factor": 1.5}
        options = pc.auto_detect_options(cfg)
        self.assertEqual((options["grna_tso_offset"], options["grna_tso_max_edit"]), (9, 2))
        self.assertEqual(options["cells_per_well_gross_factor"], 2.5)
        self.assertEqual(options["lane_noise_factor"], 1.5)

    def test_retired_pairing_levels_are_accepted_with_one_notice(self):
        """DESIGN.md 18.6 item 9: the five share-rule keys of A8b and B4 are still
        accepted, decide nothing (so their order is no longer checked) and give
        one notice per key when set; pairing_alpha is the new key."""
        import warnings
        self.assertEqual(pc.RETIRED_PAIRING_KEYS, ("min_arm_concordance", "warn_arm_concordance",
                                                   "min_overlap_fraction", "min_arm_overlap",
                                                   "min_arm_overlap_barcodes"))
        pc.reset_legacy_warnings()
        self.addCleanup(pc.reset_legacy_warnings)
        for block in ({"min_arm_concordance": 0.6}, {"min_overlap_fraction": 0.4, "min_arm_overlap": 0.35}):
            cfg = layout_config()
            cfg["auto_detect"] = block
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                options = pc.auto_detect_options(cfg)
                pc.auto_detect_options(cfg)
            for key, value in block.items():
                self.assertEqual(options[key], value)
            notices = [str(item.message) for item in caught if issubclass(item.category, pc.LegacyConfigWarning)]
            self.assertEqual(len(notices), len(block), notices)
            self.assertTrue(all("no longer decides check A8b or B4" in text for text in notices))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            self.assertEqual(pc.auto_detect_options(layout_config())["pairing_alpha"], 0.001)
        self.assertEqual([item for item in caught if issubclass(item.category, pc.LegacyConfigWarning)], [])

    def test_gene_contig_levels(self):
        """DESIGN.md 18.2 item 1: B6 gene-contig error 0.50, new warning level
        0.90; the error level must not exceed the warning level."""
        options = pc.auto_detect_options(layout_config())
        self.assertEqual((options["min_contig_fraction"], options["warn_contig_fraction"]), (0.50, 0.90))
        cfg = layout_config()
        cfg["auto_detect"] = {"min_contig_fraction": 0.95}
        with self.assertRaises(pc.ConfigError) as caught:
            pc.auto_detect_options(cfg)
        self.assertIn("auto_detect.min_contig_fraction", str(caught.exception))
        self.assertIn("auto_detect.warn_contig_fraction", str(caught.exception))
        # The message names the remedy: which key to lower or raise.
        self.assertIn("lower auto_detect.min_contig_fraction or raise auto_detect.warn_contig_fraction",
                      str(caught.exception))
        cfg["auto_detect"] = {"min_contig_fraction": 0.95, "warn_contig_fraction": 0.99}
        self.assertEqual(pc.auto_detect_options(cfg)["warn_contig_fraction"], 0.99)

    def test_auto_detect_overrides_lists_keys_off_their_defaults(self):
        """DESIGN.md 18.2 item 6: thresholds in force."""
        self.assertEqual(pc.auto_detect_overrides(layout_config()), {})
        self.assertEqual(pc.auto_detect_overrides(None), {})
        cfg = layout_config()
        cfg["auto_detect"] = {"on_mismatch": "warn", "min_linker_ratio": 3, "min_contig_fraction": 0.4,
                              "min_valid_fraction": {"gex": 0.2}, "called_over_loaded_range": [0.05, 0.9]}
        overrides = pc.auto_detect_overrides(cfg)
        self.assertEqual(overrides, {"on_mismatch": "warn", "min_contig_fraction": 0.4,
                                     "min_valid_fraction": {"gex": 0.2, "grna": 0.6},
                                     "called_over_loaded_range": [0.05, 0.9]})
        self.assertEqual(json.loads(json.dumps(overrides)), overrides)

    def test_overrides_do_not_touch_the_defaults_table(self):
        cfg = layout_config()
        cfg["auto_detect"] = {
            "enabled": False, "on_mismatch": "warn", "min_valid_fraction": {"gex": 0.2},
            "min_linker_ratio": 2, "sample_head_records": 5000,
        }
        options = pc.auto_detect_options(cfg)
        self.assertIs(options["enabled"], False)
        self.assertEqual(options["on_mismatch"], "warn")
        self.assertEqual(options["min_valid_fraction"], {"gex": 0.2, "grna": 0.60})
        self.assertEqual(options["min_linker_ratio"], 2.0)
        self.assertEqual(options["sample_head_records"], 5000)
        options["min_valid_fraction"]["gex"] = 0.9
        self.assertEqual(pc.AUTO_DETECT_SPEC["min_valid_fraction"][0], {"gex": 0.30, "grna": 0.60})
        self.assertEqual(pc.auto_detect_options({})["min_valid_fraction"]["gex"], 0.30)

    def test_invalid_values(self):
        cases = {
            "auto_detect.enabled must be true or false": {"enabled": "no"},
            "auto_detect.on_mismatch must be one of error, warn": {"on_mismatch": "ignore"},
            "auto_detect.on_cell_bound must be one of error, warn": {"on_cell_bound": "off"},
            "auto_detect.min_arm_overlap must be a number between 0 and 1": {"min_arm_overlap": 50},
            "auto_detect.min_linker_ratio must be a positive number": {"min_linker_ratio": 0},
            "auto_detect.sample_head_records must be an integer of at least 0": {"sample_head_records": 1.5},
            "auto_detect.min_valid_fraction must be a mapping": {"min_valid_fraction": 0.3},
            "auto_detect.min_valid_fraction.grna must be a number between 0 and 1": {
                "min_valid_fraction": {"grna": 2}
            },
        }
        for fragment, block in cases.items():
            cfg = layout_config()
            cfg["auto_detect"] = block
            with self.subTest(fragment=fragment):
                self.assert_error(pc.auto_detect_options, cfg, fragment=fragment)
                self.assert_error(pc.validate_blocks, cfg, fragment=fragment)


class GexOutputTest(ConfigCase):
    def test_options(self):
        self.assertEqual(pc.gex_output_options(layout_config()), {"gene_names": "symbol"})
        cfg = layout_config()
        cfg["gex_output"] = {"gene_names": "symbol_genome"}
        self.assertEqual(pc.gex_output_options(cfg), {"gene_names": "symbol_genome"})
        cfg["gex_output"] = {"gene_names": "ensembl"}
        self.assert_error(pc.gex_output_options, cfg, fragment="gex_output.gene_names must be one of symbol, symbol_genome")


class LibrarySamplesTest(ConfigCase):
    def test_global_samples_and_per_library_override(self):
        cfg = layout_config()
        self.assertEqual(pc.library_samples(cfg, "S1"), ["ctrl", "drugA"])
        self.assertEqual(pc.library_samples(cfg, "S2"), ["solo"])

    def test_config_order_is_kept(self):
        cfg = layout_config()
        cfg["barcode_layout"]["samples"] = {"zeta": "A1", "alpha": "A2", "mid": "A3"}
        self.assertEqual(pc.library_samples(cfg, "S1"), ["zeta", "alpha", "mid"])

    def test_legacy_config_yields_the_sample_name(self):
        cfg = legacy_config()
        self.assertEqual(pc.library_samples(cfg, "C1"), ["Control"])
        self.assertEqual(pc.library_samples(cfg, "T1"), ["Treatment"])
        self.assertEqual(pc.library_samples(pc.translate_legacy(cfg), "T1"), ["Treatment"])

    def test_errors(self):
        cfg = layout_config()
        del cfg["barcode_layout"]["samples"]
        self.assert_error(pc.library_samples, cfg, "S1", fragment="library 'S1' has no samples")
        self.assertEqual(pc.library_samples(cfg, "S2"), ["solo"])
        self.assert_error(pc.library_samples, cfg, "S9", fragment="library 'S9' is not in")
        cfg["libraries"][0]["samples"] = {1: "A1"}
        self.assert_error(pc.library_samples, cfg, "S1", fragment="is not a string")


class BarcodeSetDirsTest(ConfigCase):
    def test_default_is_the_repository_custom_then_stock(self):
        directories = pc.barcode_set_dirs(layout_config(), None)
        self.assertEqual(
            [Path(d) for d in directories],
            [ROOT / "references" / "barcode_sets" / "custom", ROOT / "references" / "barcode_sets" / "stock"],
        )
        self.assertEqual(pc.barcode_set_dirs({"paths": {"output_dir": "output"}}, "x/config.yaml"), directories)

    def test_relative_entries_resolve_against_the_config_folder(self):
        with tempfile.TemporaryDirectory() as folder:
            config_path = Path(folder) / "run" / "config.yaml"
            cfg = {"paths": {"barcode_set_dirs": ["sets", "../shared", "/medpop/rgupta/Jiahao/sets"]}}
            directories = pc.barcode_set_dirs(cfg, config_path)
            base = (Path(folder) / "run").resolve()
            self.assertEqual(
                directories,
                [str(base / "sets"), str(base / "../shared"), "/medpop/rgupta/Jiahao/sets"],
            )

    def test_invalid_values(self):
        for value in ("sets", [], ["sets", 3], [""]):
            cfg = {"paths": {"barcode_set_dirs": value}}
            with self.subTest(value=value):
                self.assert_error(pc.barcode_set_dirs, cfg, None, fragment="paths.barcode_set_dirs must be a non-empty list")
                self.assert_error(pc.validate_blocks, cfg, fragment="paths.barcode_set_dirs must be a non-empty list")


class NoKitCellNumberGuardTest(ConfigCase):
    """DESIGN.md section 15.1: no kit cell number anywhere in the revised workflow."""

    FORBIDDEN = ("LEGACY_KIT_MAX_CELLS", "dge_cell_max", "cell_max", "slib_max")
    PRODUCTION_DIRS = ("scripts", "submit")

    def test_translating_every_legacy_kit_yields_no_cell_bound(self):
        from scripts import barcode_layout as bl

        for kit, chemistry in bl.LEGACY_KIT_SETS:
            cfg = legacy_config()
            cfg["splitpipe"].update(kit=kit, chemistry=chemistry)
            with self.subTest(kit=kit, chemistry=chemistry):
                translated = pc.translate_legacy(cfg)
                self.assertNotIn("cell_calling", translated)
                self.assertEqual(translated[pc.TRANSLATION_KEY]["cell_calling"], [])
                options = pc.cell_calling_options(cfg)
                for key in ("max_cells_per_sublibrary", "expected_cells_per_sublibrary",
                            "loaded_cells_per_sublibrary", "cell_umi_threshold"):
                    self.assertIsNone(options[key], key)
                for library in pc.library_names(cfg):
                    self.assertIsNone(pc.loaded_cells(cfg, library))

    def test_no_production_file_names_a_kit_cell_number(self):
        self.assertFalse(hasattr(pc, "LEGACY_KIT_MAX_CELLS"))
        found = []
        for folder in self.PRODUCTION_DIRS:
            for path in sorted((ROOT / folder).rglob("*")):
                if (not path.is_file() or "__pycache__" in path.parts
                        or path.name.startswith("._")):
                    continue
                content = path.read_bytes()
                found.extend(
                    f"{path.relative_to(ROOT)}: {name}"
                    for name in self.FORBIDDEN if name.encode() in content
                )
        self.assertEqual(found, [])


class LoadedCellsTest(ConfigCase):
    def test_library_value_wins_over_the_shared_value(self):
        cfg = layout_config()
        cfg["cell_calling"] = {"loaded_cells_per_sublibrary": 16_250}
        cfg["libraries"][1]["loaded_cells"] = 18_750
        self.assertEqual(pc.loaded_cells(cfg, "S1"), 16_250)
        self.assertEqual(pc.loaded_cells(cfg, "S2"), 18_750)
        pc.validate_blocks(cfg)

    def test_shared_mapping_by_sublibrary_name(self):
        cfg = layout_config()
        cfg["cell_calling"] = {"loaded_cells_per_sublibrary": {"S2": 18_750}}
        self.assertIsNone(pc.loaded_cells(cfg, "S1"))
        self.assertEqual(pc.loaded_cells(cfg, "S2"), 18_750)
        self.assertEqual(pc.cell_calling_options(cfg)["loaded_cells_per_sublibrary"], {"S2": 18_750})
        pc.validate_blocks(cfg)

    def test_not_declared(self):
        self.assertIsNone(pc.loaded_cells(layout_config(), "S1"))
        self.assertIsNone(pc.loaded_cells(legacy_config(), "C1"))

    def test_legacy_config_declares_loaded_cells_like_any_other(self):
        cfg = legacy_config()
        cfg["libraries"][0]["loaded_cells"] = 16_250
        cfg["cell_calling"] = {"loaded_cells_per_sublibrary": {"T1": 18_750}}
        pc.validate_blocks(cfg)
        self.assertEqual(pc.loaded_cells(cfg, "C1"), 16_250)
        self.assertEqual(pc.loaded_cells(cfg, "T1"), 18_750)
        self.assertIsNone(pc.translate_legacy(cfg)["cell_calling"].get("max_cells_per_sublibrary"))

    def test_invalid_values_name_the_key(self):
        for value in (0, -5, 1.5, True, "16250"):
            cfg = layout_config()
            cfg["libraries"][0]["loaded_cells"] = value
            with self.subTest(library_value=value):
                self.assert_error(pc.validate_blocks, cfg,
                                  fragment="libraries[0].loaded_cells must be an integer of at least 1")
            cfg = layout_config()
            cfg["cell_calling"] = {"loaded_cells_per_sublibrary": value}
            with self.subTest(shared_value=value):
                self.assert_error(
                    pc.validate_blocks, cfg,
                    fragment="cell_calling.loaded_cells_per_sublibrary must be an integer of at least 1")
                self.assert_error(pc.cell_calling_options, cfg,
                                  fragment="cell_calling.loaded_cells_per_sublibrary")
        cases = {
            "loaded_cells_per_sublibrary.S1 must be an integer": {"S1": 0},
            "loaded_cells_per_sublibrary.S9 names no library": {"S9": 100},
            "loaded_cells_per_sublibrary is an empty mapping": {},
            "has a non-string key 1": {1: 100},
        }
        for fragment, value in cases.items():
            cfg = layout_config()
            cfg["cell_calling"] = {"loaded_cells_per_sublibrary": value}
            with self.subTest(fragment=fragment):
                self.assert_error(pc.validate_blocks, cfg, fragment=fragment)
        cfg = layout_config()
        cfg["cell_calling"] = {"loaded_cells_per_sublibrary": {"S9": 100}}
        self.assert_error(pc.loaded_cells, cfg, "S1", fragment="S9 names no library")

    def test_loaded_cells_may_be_given_with_one_other_source(self):
        # DESIGN.md section 15.3: logged and checked, but it does not set the bound.
        cfg = layout_config()
        cfg["cell_calling"] = {"loaded_cells_per_sublibrary": 16_250,
                               "max_cells_per_sublibrary": 30_000}
        options = pc.cell_calling_options(cfg)
        self.assertEqual((options["loaded_cells_per_sublibrary"],
                          options["max_cells_per_sublibrary"]), (16_250, 30_000))
        cfg["cell_calling"]["expected_cells_per_sublibrary"] = 10_000
        self.assert_error(pc.validate_blocks, cfg, fragment="are both set")


class ExcludedWellsConfigTest(ConfigCase):
    def test_valid_block(self):
        cfg = layout_config()
        cfg["libraries"][0]["excluded_round1_wells"] = {"wells": "A1", "reason": "other cell type"}
        cfg["libraries"][1]["excluded_round1_wells"] = {
            "wells": {"csm-B-R1-rank2": "B1"}, "reason": "other cell type"}
        pc.validate_blocks(cfg)

    def test_invalid_blocks(self):
        key = "libraries[0].excluded_round1_wells"
        cases = {
            f"{key} must be a mapping": "A1",
            f"{key}.reason must be a non-empty text": {"wells": "A1"},
            f"{key}.reason must be a non-empty text ": {"wells": "A1", "reason": "  "},
            f"{key}.wells must be a well specification": {"reason": "x"},
            f"{key}.wells must be a well specification ": {"wells": ["A1"], "reason": "x"},
            f"{key}.reasons is not recognised": {"wells": "A1", "reasons": "x"},
        }
        for fragment, block in cases.items():
            cfg = layout_config()
            cfg["libraries"][0]["excluded_round1_wells"] = block
            with self.subTest(fragment=fragment):
                self.assert_error(pc.validate_blocks, cfg, fragment=fragment.strip())


class LegacyExcludedWellsTranslationTest(ConfigCase):
    """DESIGN.md section 18.1: excluded wells beside splitpipe.sample_wells."""

    REASON = "other cell type"

    def config(self, **excluded):
        cfg = legacy_config()
        for entry in cfg["libraries"]:
            if entry["sublibrary_name"] in excluded:
                entry["excluded_round1_wells"] = {"wells": excluded[entry["sublibrary_name"]],
                                                  "reason": self.REASON}
        return cfg

    def wells(self, translated, index):
        (spec,) = translated["libraries"][index]["samples"].values()
        return spec.split(",")

    def test_without_excluded_wells_the_translation_is_unchanged(self):
        translated = pc.translate_legacy(self.config())
        self.assertEqual(translated["libraries"][0]["samples"], {"Control": "A1,A2,A3,A4,A5,A6,A7,A8,A9,"
                         "A10,A11,A12,B1,B2,B3,B4,B5,B6,B7,B8,B9,B10,B11,B12"})
        self.assertEqual(translated[pc.TRANSLATION_KEY]["layout"],
                         {"kit": "WT", "chemistry": 3, "sample_wells": "A1-B12"})

    def test_excluded_wells_leave_that_librarys_sample_only(self):
        cfg = self.config(C1="A1")
        before = copy.deepcopy(cfg)
        translated = pc.translate_legacy(cfg)
        self.assertEqual(cfg, before)
        control = self.wells(translated, 0)
        self.assertEqual(len(control), 23)
        self.assertNotIn("A1", control)
        self.assertEqual(control[0], "A2")
        # A1 stays a sample well of the other library.
        treatment = self.wells(translated, 1)
        self.assertEqual(len(treatment), 24)
        self.assertIn("A1", treatment)
        # The declaration itself is kept as written for barcode_layout.load_layout.
        self.assertEqual(translated["libraries"][0]["excluded_round1_wells"],
                         {"wells": "A1", "reason": self.REASON})
        self.assertNotIn("excluded_round1_wells", translated["libraries"][1])
        pc.validate_blocks(translated)
        self.assertIs(pc.translate_legacy(translated), translated)

    def test_per_library_wells_ranges_and_set_mapping(self):
        translated = pc.translate_legacy(self.config(C1="A1", T1={"parse-n141_R1_v3_8": "B1:B3"}))
        self.assertEqual(len(self.wells(translated, 0)), 23)
        treatment = self.wells(translated, 1)
        self.assertEqual(len(treatment), 21)
        self.assertFalse({"B1", "B2", "B3"} & set(treatment))
        self.assertIn("A1", treatment)
        self.assertEqual(pc.library_samples(translated, "T1"), ["Treatment"])

    def test_excluded_well_outside_the_sample_wells_leaves_them_alone(self):
        translated = pc.translate_legacy(self.config(C1="C1"))
        self.assertEqual(len(self.wells(translated, 0)), 24)

    def test_errors_name_the_key(self):
        key = "libraries[0].excluded_round1_wells"
        cases = {
            "excludes every well of sample 'Control'": "A1:B12",
            f"{key}.wells": "Z99",
            f"{key}.wells: Round 1 of splitpipe.kit has the one set parse-n141_R1_v3_8": {"other-set": "A1"},
        }
        for fragment, wells in cases.items():
            with self.subTest(fragment=fragment):
                message = self.assert_error(pc.translate_legacy, self.config(C1=wells), fragment=fragment)
                self.assertIn(key, message)
        message = self.assert_error(pc.translate_legacy, self.config(C1="A1:B12"),
                                    fragment="splitpipe.sample_wells")
        self.assertIn("library 'C1'", message)
        cfg = self.config()
        cfg["libraries"][0]["excluded_round1_wells"] = {"wells": "A1"}
        self.assert_error(pc.translate_legacy, cfg, fragment=f"{key}.reason must be a non-empty text")


class NewAutoDetectKeysTest(ConfigCase):
    def test_defaults(self):
        options = pc.auto_detect_options({})
        self.assertEqual(options["cell_bound_change_warn"], 0.06)
        self.assertEqual(options["cell_bound_change_error"], 0.12)
        self.assertEqual(options["cell_rule_disagreement"], 0.15)
        self.assertEqual(options["max_guide_not_called_fraction"], 0.25)
        self.assertEqual(options["max_copy_fraction"], 0.20)
        self.assertEqual(options["min_combinations_per_loaded_cell"], 5.0)
        self.assertEqual(options["called_over_loaded_range"], (0.10, 0.90))

    def test_overrides_and_errors(self):
        cfg = {"auto_detect": {"called_over_loaded_range": [0.2, 0.8],
                               "min_combinations_per_loaded_cell": 10,
                               "cell_bound_change_warn": 0.1, "cell_bound_change_error": 0.1}}
        options = pc.auto_detect_options(cfg)
        self.assertEqual(options["called_over_loaded_range"], (0.2, 0.8))
        self.assertEqual(options["min_combinations_per_loaded_cell"], 10.0)
        cases = {
            "called_over_loaded_range must be a list [low, high]": {"called_over_loaded_range": 0.5},
            "called_over_loaded_range must be a list [low, high] ": {"called_over_loaded_range": [0.1]},
            "called_over_loaded_range must be a number between 0 and 1": {
                "called_over_loaded_range": [0.1, 1.5]},
            "low <= high": {"called_over_loaded_range": [0.9, 0.1]},
            "min_combinations_per_loaded_cell must be a positive number": {
                "min_combinations_per_loaded_cell": 0},
            "cell_bound_change_error must be a number between 0 and 1": {
                "cell_bound_change_error": 2},
            "the warning level must not exceed the error level": {
                "cell_bound_change_warn": 0.2, "cell_bound_change_error": 0.1},
        }
        for fragment, block in cases.items():
            with self.subTest(fragment=fragment):
                self.assert_error(pc.validate_blocks, {"auto_detect": block}, fragment=fragment.strip())


class GuideOptionsTest(ConfigCase):
    def test_defaults_and_valid_values(self):
        self.assertEqual(pc.guide_options({}), {"min_reads_per_umi": 1, "grna_matching_compat": None})
        cfg = {"guide_assignment": {"min_reads_per_umi": 2}, "grna_matching": {"compat": "v2_1"}}
        self.assertEqual(pc.guide_options(cfg), {"min_reads_per_umi": 2, "grna_matching_compat": "v2_1"})
        pc.validate_blocks(cfg)
        cfg = {"grna_matching": {"compat": None, "max_lev_dist": 3}}
        self.assertIsNone(pc.guide_options(cfg)["grna_matching_compat"])

    def test_min_reads_per_umi_is_one_or_two(self):
        for value in (0, 3, "2", True, 1.5, 2.0):
            with self.subTest(value=value):
                self.assert_error(pc.validate_blocks, {"guide_assignment": {"min_reads_per_umi": value}},
                                  fragment="guide_assignment.min_reads_per_umi must be 1 or 2")

    def test_compat_is_absent_or_v2_1(self):
        for value in ("v2", "v2.1", 2.1, "V2_1", True):
            with self.subTest(value=value):
                self.assert_error(pc.validate_blocks, {"grna_matching": {"compat": value}},
                                  fragment="grna_matching.compat must be absent or v2_1")

    def test_compat_with_a_guide_design_is_an_error(self):
        for design in ({"guide_design": {"enabled": True}},
                       {"grna_structure": {"ibar_lengths_by_position": {"1": 6}}}):
            cfg = dict(design, grna_matching={"compat": "v2_1"})
            with self.subTest(design=design):
                message = self.assert_error(pc.validate_blocks, cfg, fragment="guide design is enabled")
                self.assertIn("grna_matching.compat", message)
                pc.validate_blocks(dict(design))  # fine without compat
        pc.validate_blocks({"guide_design": {"enabled": False}, "grna_matching": {"compat": "v2_1"}})

    def test_guide_design_rule_equals_guide_design_enabled(self):
        from scripts import guide_design

        for cfg in ({}, {"guide_design": {"enabled": True}}, {"guide_design": {"enabled": False}},
                    {"guide_design": {}}, {"grna_structure": {"ibar_lengths_by_position": {}}},
                    {"grna_structure": {"spacer": "x"}}, {"guide_design": None}):
            with self.subTest(cfg=cfg):
                self.assertEqual(pc._guide_design_enabled(cfg), guide_design.enabled(cfg))

    def test_tracked_configs_pass(self):
        for name in TRACKED_CONFIGS:
            path = ROOT / name
            if path.exists():
                with self.subTest(config=name):
                    self.assertEqual(pc.guide_options(pc.load_config(path))["min_reads_per_umi"], 1)


# Runs in a fresh interpreter: for each case import one module from a scratch
# copy of scripts/ and report the module name carried by the import error.
SIBLING_IMPORT_DRIVER = r"""
import importlib, json, os, sys

cases = json.loads(sys.argv[1])
own = {os.path.realpath(p) for p in [os.getcwd()] + json.loads(sys.argv[2])}
sys.path[:] = [p for p in sys.path if os.path.realpath(p or os.getcwd()) not in own]
results = []
for case in cases:
    for name in list(sys.modules):
        if name.split(".")[0] in ["scripts"] + case["purge"]:
            del sys.modules[name]
    sys.path.insert(0, case["path"])
    importlib.invalidate_caches()
    try:
        module = importlib.import_module(case["module"])
        if case["call"]:
            getattr(module, case["call"])()
        results.append({"imported": True, "name": None})
    except ModuleNotFoundError as error:
        results.append({"imported": False, "name": error.name})
    finally:
        sys.path.remove(case["path"])
print(json.dumps(results))
"""


class SiblingImportFallbackTest(unittest.TestCase):
    """``import scripts.X`` falls back to ``import X`` only when X itself is what is missing.

    DESIGN.md section 14, item 10. A sibling that exists but whose own import
    of a third-party module fails must be reported under that module's name,
    not as "No module named 'X'".
    """

    MODULES = (
        "barcode_sets", "barcode_layout", "pipeline_config", "import_stock_barcode_sets",
        "fastq_inputs", "barcode_decoder", "gex_stats", "gex_reference", "build_gex_reference",
        "gex_cell_calling",
    )
    THIRD_PARTY = "a_third_party_module_that_is_not_installed"
    # (importing module, sibling made to fail, function to call for an on-demand import)
    SITES = (
        ("barcode_layout", "barcode_sets", None),
        ("barcode_layout", "pipeline_config", None),
        ("pipeline_config", "barcode_sets", None),
        ("pipeline_config", "barcode_layout", "_barcode_layout_module"),
        ("import_stock_barcode_sets", "barcode_sets", None),
        ("import_stock_barcode_sets", "barcode_decoder", "round_index_class"),
        ("build_gex_reference", "gex_reference", None),
        ("barcode_decoder", "fastq_inputs", None),
        ("barcode_decoder", "barcode_decoder_quality", "_import_quality_module"),
    )

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        (self.root / "cwd").mkdir()

    def checkout(self, label, failing_sibling=None):
        """A scratch repository root whose ``scripts/`` holds copies of the modules."""
        root = self.root / label
        (root / "scripts").mkdir(parents=True)
        for name in self.MODULES:
            shutil.copy(ROOT / "scripts" / f"{name}.py", root / "scripts" / f"{name}.py")
        if failing_sibling is not None:
            (root / "scripts" / f"{failing_sibling}.py").write_text(f"import {self.THIRD_PARTY}\n")
        return root

    def run_cases(self, cases):
        completed = subprocess.run(
            [sys.executable, "-B", "-c", SIBLING_IMPORT_DRIVER, json.dumps(cases),
             json.dumps([str(ROOT), str(ROOT / "scripts")])],
            cwd=self.root / "cwd", capture_output=True, text=True,
            env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"),
        )
        self.assertEqual(completed.returncode, 0, completed.stderr)
        return json.loads(completed.stdout.strip().splitlines()[-1])

    def test_failed_third_party_import_of_a_sibling_keeps_its_real_name(self):
        cases = []
        for number, (module, sibling, call) in enumerate(self.SITES):
            root = self.checkout(f"site{number}", sibling)
            cases.append({"path": str(root), "module": f"scripts.{module}", "call": call,
                          "purge": list(self.MODULES)})
        for (module, sibling, call), result in zip(self.SITES, self.run_cases(cases)):
            with self.subTest(module=module, sibling=sibling):
                self.assertEqual(result, {"imported": False, "name": self.THIRD_PARTY})

    def test_both_import_names_still_work(self):
        root = self.checkout("intact")
        cases = []
        for module in self.MODULES:
            cases.append({"path": str(root), "module": f"scripts.{module}", "call": None,
                          "purge": list(self.MODULES)})
            cases.append({"path": str(root / "scripts"), "module": module, "call": None,
                          "purge": list(self.MODULES)})
        cases.append({"path": str(root), "module": "scripts.pipeline_config",
                      "call": "_barcode_layout_module", "purge": list(self.MODULES)})
        cases.append({"path": str(root / "scripts"), "module": "pipeline_config",
                      "call": "_barcode_layout_module", "purge": list(self.MODULES)})
        for case, result in zip(cases, self.run_cases(cases)):
            with self.subTest(module=case["module"], call=case["call"]):
                self.assertEqual(result, {"imported": True, "name": None})


if __name__ == "__main__":
    unittest.main()
