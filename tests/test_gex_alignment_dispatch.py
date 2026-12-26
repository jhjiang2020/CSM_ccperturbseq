"""Tests of the backend dispatch in scripts/gex_alignment.py ``validate_combined``.

A legacy (Parse-made) output directory is validated by the v2 rule of the
backend Step 1a used: the shared counter (kallisto, or STAR with fractional
gene assignment) through ``legacy_validate_combined``, a Parse STAR-unique run
through ``legacy_validate_star_combined_policy``. Native directories keep the
native validator. Step 5 can therefore call ``validate_combined`` for every
output directory.
"""

import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

try:
    from scripts import gex_alignment
except ModuleNotFoundError as error:
    if error.name != "scripts":
        raise
    import gex_alignment


def config_for(root, **alignment):
    return {
        "paths": {"output_dir": str(Path(root) / "output")},
        "libraries": [{"sublibrary_name": "C1"}, {"sublibrary_name": "T1"}],
        "gex_alignment": {"backend": "star", **alignment},
    }


def write_legacy_libraries(config):
    """Each library's process directory with Parse's ``run_proc_def.json`` only."""
    for entry in config["libraries"]:
        process = gex_alignment.library_output_dir(config, None, entry["sublibrary_name"]) / "process"
        process.mkdir(parents=True)
        (process / "run_proc_def.json").write_text(json.dumps({"run": {}}))


class LegacyDispatchTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)

    def dispatch(self, config):
        with mock.patch.object(gex_alignment, "legacy_validate_combined",
                               return_value="shared") as shared, \
                mock.patch.object(gex_alignment, "legacy_validate_star_combined_policy",
                                  return_value="star_unique") as star_unique:
            result = gex_alignment.validate_combined(config, None, verify_outputs=False)
        return result, shared, star_unique

    def test_star_unique_goes_to_the_star_combined_policy(self):
        config = config_for(self.root, gene_assignment="unique")
        write_legacy_libraries(config)
        result, shared, star_unique = self.dispatch(config)
        self.assertEqual(result, "star_unique")
        star_unique.assert_called_once_with(config, None)
        shared.assert_not_called()

    def test_shared_counter_routes_go_to_the_legacy_combined_validator(self):
        for alignment in ({"gene_assignment": "fractional"},
                          {"backend": "kallisto", "kallisto": {"reference_dir": "ref"}}):
            with self.subTest(alignment=alignment):
                config = config_for(self.root / str(len(alignment)), **alignment)
                write_legacy_libraries(config)
                result, shared, star_unique = self.dispatch(config)
                self.assertEqual(result, "shared")
                shared.assert_called_once_with(config, None, verify_outputs=False)
                star_unique.assert_not_called()

    def test_native_directories_keep_the_native_validator(self):
        config = config_for(self.root, gene_assignment="unique")
        with mock.patch.object(gex_alignment, "output_vintage", return_value=gex_alignment.NATIVE), \
                mock.patch.object(gex_alignment, "legacy_validate_combined") as shared, \
                mock.patch.object(gex_alignment, "legacy_validate_star_combined_policy") as star_unique:
            with self.assertRaisesRegex(ValueError, "Missing GEX Step 1b marker"):
                gex_alignment.validate_combined(config, None)
        shared.assert_not_called()
        star_unique.assert_not_called()

    def test_parse_default_star_unique_output_validates_without_policy_files(self):
        """The pilot's shape: STAR-unique, Parse UMI correction, no gex_umi_policy.json."""
        config = config_for(self.root, gene_assignment="unique")
        write_legacy_libraries(config)
        self.assertIsNone(gex_alignment.validate_combined(config, None))
        # Another UMI correction needs the provenance files.
        config["gex_alignment"]["umi_correction"] = "directional"
        with self.assertRaisesRegex(ValueError, "Missing UMI correction provenance"):
            gex_alignment.validate_combined(config, None)

    def test_star_combined_policy_entry_point_is_unchanged(self):
        config = config_for(self.root, gene_assignment="unique")
        write_legacy_libraries(config)
        self.assertIsNone(gex_alignment.validate_star_combined_policy(config, None))


if __name__ == "__main__":
    unittest.main()
