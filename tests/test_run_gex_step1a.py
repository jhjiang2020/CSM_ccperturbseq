"""Native GEX Step 1a driver (scripts/run_gex_step1a.py) with stubbed heavy stages.

The stages that need STAR, kallisto, real FASTQs or a reference (preprocess,
alignment, counting, register-fresh, completion check) are replaced by stubs;
the tests pin their order, the decontamination environment, the input
identity file and the exit codes.
"""
import io
import json
import os
import re
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest import mock

import yaml

from scripts import fastq_inputs
from scripts import gex_alignment
from scripts import run_gex_step1a as step1a

try:
    import tests.test_gex_preprocess as preprocess_tests
except ModuleNotFoundError as error:
    if error.name not in ("tests", "tests.test_gex_preprocess"):
        raise
    import test_gex_preprocess as preprocess_tests

ROOT = Path(__file__).resolve().parents[1]
DECONTAM_VARIABLES = step1a.DECONTAMINATION_VARIABLES + step1a.RETIRED_VARIABLES


def write_config(root, *, backend="star", decontamination=True, existing=False, libraries=("C1", "C2"),
                 loaded_cells=1000, extra=None):
    fastq = root / "fastq"
    fastq.mkdir(exist_ok=True)
    entries = []
    for name in libraries:
        pairs = []
        for lane in (1, 2):
            r1 = fastq / f"{name}_L00{lane}_R1_001.fastq.gz"
            r2 = fastq / f"{name}_L00{lane}_R2_001.fastq.gz"
            r1.write_bytes(b"")
            r2.write_bytes(b"")
            pairs.append({"r1": str(r1), "r2": str(r2)})
        entry = {"sublibrary_name": name, "gex_fastqs": pairs}
        if loaded_cells is not None:
            entry["loaded_cells"] = loaded_cells
        entries.append(entry)
    alignment = {"backend": backend, "gene_assignment": "unique"}
    if backend == "kallisto":
        alignment["kallisto"] = {"reference_dir": str(root / "kallisto_ref")}
    config = {
        "paths": {"output_dir": str(root / "output"), "genome_dir": str(root / "genome"),
                  "fastq_dir": str(fastq)},
        "barcode_layout": {
            "schema": 1, "read_structure": "v3",
            "round1": {"sets": ["csm-B-R1-rank2"]},
            "round2": {"sets": ["csm-B-L-rank2"]},
            "round3": {"sets": ["csm-B-L-rank3"]},
            "samples": {"ctrl": "A1:H6", "drugA": "A7:H12"},
        },
        "libraries": entries,
        "gex_alignment": alignment,
        "gex_decontamination": {"enabled": decontamination,
                                "existing_alignment": {"enabled": existing}},
    }
    config.update(extra or {})
    path = root / "config.yaml"
    path.write_text(yaml.safe_dump(config, sort_keys=False))
    return path


def write_genome(root):
    """The two reference tables the settings identity hashes (contents are arbitrary)."""
    genome = Path(root) / "genome"
    genome.mkdir(exist_ok=True)
    (genome / "gene_info.json").write_text("{}")
    (genome / "all_genes.csv").write_text("gene_id,gene_name,genome\n")
    return genome


class StageRecorder:
    """Stubs for the heavy stages; records calls and the environment preprocess saw."""

    def __init__(self, fail=None):
        self.calls = []
        self.environment = None
        self.fail = fail

    def _record(self, name):
        self.calls.append(name)
        if self.fail == name:
            raise RuntimeError(f"{name} stub failure")

    def check_output(self, cfg, config_path, library, options):
        self._record("check_output")
        return Path(cfg["paths"]["output_dir"]) / f"gex_{library}"

    def preprocess(self, cfg, config_path, library, out_dir, threads, force):
        self.environment = {name: os.environ.get(name) for name in DECONTAM_VARIABLES}
        self.preprocess_arguments = (library, Path(out_dir), threads, force)
        self._record("preprocess")

    def star(self, cfg, config_path, library, threads):
        self._record("star_alignment")

    def counting(self, cfg, config_path, library, threads, backend):
        self.counting_backend = backend
        self._record("counting")

    def register(self, cfg, config_path, library, out_dir):
        self._record("register_fresh_bam")

    def validate(self, cfg, config_path, library):
        self._record("validate_completion")

    def patches(self):
        return [
            mock.patch.object(step1a, "check_output", self.check_output),
            mock.patch.object(step1a, "run_preprocess_stage", self.preprocess),
            mock.patch.object(step1a, "run_star_stage", self.star),
            mock.patch.object(step1a, "run_counting_stage", self.counting),
            mock.patch.object(step1a, "register_fresh_stage", self.register),
            mock.patch.object(step1a, "validate_stage", self.validate),
        ]


def run_main(argv, recorder=None, environ=None):
    recorder = recorder or StageRecorder()
    stdout, stderr = io.StringIO(), io.StringIO()
    patches = recorder.patches()
    environment = {"NSLOTS": "3", **(environ or {})}
    with mock.patch.dict(os.environ, environment):
        for patch in patches:
            patch.start()
        try:
            with redirect_stdout(stdout), redirect_stderr(stderr):
                status = step1a.main(argv)
        finally:
            for patch in reversed(patches):
                patch.stop()
    return status, recorder, stdout.getvalue(), stderr.getvalue()


class StageOrderTest(unittest.TestCase):
    def test_star_with_decontamination_runs_every_stage_in_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = write_config(Path(tmp))
            status, recorder, out, err = run_main(["--config", str(config), "--library", "C2"])
        self.assertEqual(status, 0, err)
        self.assertEqual(recorder.calls, ["check_output", "preprocess", "star_alignment",
                                          "counting", "register_fresh_bam", "validate_completion"])
        self.assertEqual(recorder.counting_backend, "star")
        library, out_dir, threads, force = recorder.preprocess_arguments
        self.assertEqual((library, out_dir.name, threads, force), ("C2", "gex_C2", 3, False))

    def test_star_without_decontamination_registers_no_bam(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = write_config(Path(tmp), decontamination=False)
            status, recorder, _, err = run_main(["--config", str(config), "--library", "C1"])
        self.assertEqual(status, 0, err)
        self.assertEqual(recorder.calls, ["check_output", "preprocess", "star_alignment",
                                          "counting", "validate_completion"])

    def test_kallisto_route_has_no_star_stage(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = write_config(Path(tmp), backend="kallisto")
            status, recorder, _, err = run_main(["--config", str(config), "--library", "C1",
                                                 "--threads", "5", "--force-preprocess"])
        self.assertEqual(status, 0, err)
        self.assertEqual(recorder.calls, ["check_output", "preprocess", "counting",
                                          "validate_completion"])
        self.assertEqual(recorder.counting_backend, "kallisto")
        self.assertEqual(recorder.preprocess_arguments[2:], (5, True))

    def test_task_index_selects_the_library_in_config_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = write_config(Path(tmp))
            status, recorder, _, err = run_main(["--config", str(config), "--task-index", "2"])
        self.assertEqual(status, 0, err)
        self.assertEqual(recorder.preprocess_arguments[0], "C2")


class DecontaminationEnvironmentTest(unittest.TestCase):
    def test_environment_and_identity_file_are_set_before_preprocess(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            config = write_config(root)
            stale = {"CSM_PRESERVE_HARMONIZED_BAM": "1", "CSM_GEX_DECONTAM_RUN_ID": "stale",
                     "JOB_ID": "777", "SGE_TASK_ID": "2"}
            status, recorder, _, err = run_main(["--config", str(config), "--task-index", "2"],
                                                environ=stale)
            self.assertEqual(status, 0, err)
            seen = recorder.environment
            directory = root / "output/gex_grna_filter/C2"
            identity_path = directory / step1a.INPUT_IDENTITY_NAME
            self.assertEqual(seen["CSM_GEX_DECONTAM_CONFIG"], str(config.resolve()))
            self.assertEqual(seen["CSM_GEX_DECONTAM_LIBRARY"], "C2")
            self.assertEqual(Path(seen["CSM_GEX_DECONTAM_OUTPUT_DIR"]).resolve(), directory.resolve())
            self.assertEqual(Path(seen["CSM_GEX_DECONTAM_INPUT_MANIFEST"]).resolve(), identity_path.resolve())
            self.assertEqual(Path(seen["CSM_GEX_DECONTAM_HOOK"]),
                             ROOT / "scripts/gex_grna_preprocess_hook.py")
            self.assertTrue(Path(seen["CSM_GEX_DECONTAM_HOOK"]).is_file())
            self.assertRegex(seen["CSM_GEX_DECONTAM_RUN_ID"], r"^777\.2\.\d+$")
            self.assertIsNone(seen["CSM_PRESERVE_HARMONIZED_BAM"])
            payload = json.loads(identity_path.read_text())
            cfg = yaml.safe_load(config.read_text())
            pairs = fastq_inputs.resolve_fastq_pairs(cfg, "C2", "gex", config_path=str(config))
            expected = fastq_inputs.input_identity(
                "C2", pairs, ordering=fastq_inputs.fastq_ordering(cfg, "C2", "gex"))
            self.assertEqual(payload, expected)
            self.assertEqual(payload["schema_version"], 1)
            self.assertEqual(payload["pair_count"], 2)
            self.assertEqual(payload["library"], "C2")

    def test_disabled_decontamination_clears_every_variable(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            config = write_config(root, decontamination=False)
            stale = {name: "stale" for name in DECONTAM_VARIABLES}
            status, recorder, _, err = run_main(["--config", str(config), "--library", "C1"],
                                                environ=stale)
            self.assertEqual(status, 0, err)
            self.assertEqual(recorder.environment, {name: None for name in DECONTAM_VARIABLES})
            self.assertFalse((root / "output/gex_grna_filter").exists())

    def test_set_environment_on_a_private_mapping(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = write_config(Path(tmp))
            cfg = yaml.safe_load(config.read_text())
            pairs = fastq_inputs.resolve_fastq_pairs(cfg, "C1", "gex", config_path=str(config))
            environ = {"CSM_PRESERVE_HARMONIZED_BAM": "1"}
            identity = step1a.set_decontamination_environment(cfg, config, "C1", pairs, environ)
            self.assertTrue(identity.is_file())
            self.assertNotIn("CSM_PRESERVE_HARMONIZED_BAM", environ)
            self.assertEqual(environ["CSM_GEX_DECONTAM_LIBRARY"], "C1")


class ExitCodeTest(unittest.TestCase):
    def test_retired_parse_wrapper_options_exit_2(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = write_config(Path(tmp))
            for option in ("--write-star-policy", "--write-star-parameters=x",
                           "--validate-star-policies", "--write-star-combined-policy",
                           "--parfile", "--kit", "--wrapper_splitpipe_dir", "--kit_score_skip"):
                with self.subTest(option=option):
                    status, recorder, _, err = run_main(
                        ["--config", str(config), "--library", "C1", option])
                    self.assertEqual(status, step1a.EXIT_USAGE)
                    self.assertIn(option.split("=")[0], err)
                    self.assertIn("Parse split-pipe wrapper", err)
                    self.assertEqual(recorder.calls, [])

    def test_config_problems_exit_2_and_name_the_key(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            config = write_config(root)
            cases = [
                (["--library", "X9"], "libraries"),
                (["--task-index", "3"], "--task-index 3"),
                (["--task-index", "0"], "--task-index 0"),
                (["--library", "C1", "--threads", "0"], "--threads"),
            ]
            for extra, fragment in cases:
                with self.subTest(arguments=extra):
                    status, recorder, _, err = run_main(["--config", str(config), *extra])
                    self.assertEqual(status, step1a.EXIT_USAGE, err)
                    self.assertIn(fragment, err)
                    self.assertEqual(recorder.calls, [])
            existing = write_config(root, existing=True)
            status, recorder, _, err = run_main(["--config", str(existing), "--library", "C1"])
            self.assertEqual(status, step1a.EXIT_USAGE)
            self.assertIn("gex_decontamination.existing_alignment.enabled", err)
            self.assertEqual(recorder.calls, [])
            status, _, _, err = run_main(["--config", str(root / "absent.yaml"), "--library", "C1"])
            self.assertEqual(status, step1a.EXIT_USAGE)
            self.assertIn("absent.yaml", err)

    def test_missing_fastq_is_a_config_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            config = write_config(root)
            (root / "fastq/C1_L002_R2_001.fastq.gz").unlink()
            status, recorder, _, err = run_main(["--config", str(config), "--library", "C1"])
        self.assertEqual(status, step1a.EXIT_USAGE)
        self.assertIn("gex_fastqs", err)
        self.assertEqual(recorder.calls, [])

    def test_bad_nslots_without_threads_is_a_usage_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = write_config(Path(tmp))
            status, recorder, _, err = run_main(["--config", str(config), "--library", "C1"],
                                                environ={"NSLOTS": "many"})
        self.assertEqual(status, step1a.EXIT_USAGE)
        self.assertIn("NSLOTS", err)

    def test_a_failing_stage_exits_1_and_stops_the_run(self):
        for failing in ("preprocess", "star_alignment", "counting", "register_fresh_bam",
                        "validate_completion"):
            with self.subTest(stage=failing), tempfile.TemporaryDirectory() as tmp:
                config = write_config(Path(tmp))
                status, recorder, _, err = run_main(["--config", str(config), "--library", "C1"],
                                                    recorder=StageRecorder(fail=failing))
                self.assertEqual(status, step1a.EXIT_STAGE_FAILED)
                self.assertIn(f"stage {failing} failed", err)
                self.assertEqual(recorder.calls[-1], failing)

    def test_legacy_output_directory_is_refused_before_any_work(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            config = write_config(root)
            process = root / "output/gex_C1/process"
            process.mkdir(parents=True)
            (process / "run_proc_def.json").write_text("{}")
            recorder = StageRecorder()
            patches = [patch for patch in recorder.patches()
                       if patch.attribute != "check_output"]
            stderr = io.StringIO()
            with mock.patch.dict(os.environ, {"NSLOTS": "1"}):
                for patch in patches:
                    patch.start()
                try:
                    with redirect_stdout(io.StringIO()), redirect_stderr(stderr):
                        status = step1a.main(["--config", str(config), "--library", "C1"])
                finally:
                    for patch in reversed(patches):
                        patch.stop()
            self.assertEqual(status, step1a.EXIT_USAGE)
            self.assertIn("run_proc_def.json", stderr.getvalue())
            self.assertEqual(recorder.calls, [])
            self.assertFalse((process / "gex_counting.settings.json").exists())


def run_real_check_output(argv, recorder=None, environ=None):
    """``main`` with the real ``check_output`` and the other heavy stages stubbed."""
    recorder = recorder or StageRecorder()
    patches = [patch for patch in recorder.patches() if patch.attribute != "check_output"]
    stdout, stderr = io.StringIO(), io.StringIO()
    with mock.patch.dict(os.environ, {"NSLOTS": "1", **(environ or {})}):
        for patch in patches:
            patch.start()
        try:
            with redirect_stdout(stdout), redirect_stderr(stderr):
                status = step1a.main(argv)
        finally:
            for patch in reversed(patches):
                patch.stop()
    return status, recorder, stdout.getvalue(), stderr.getvalue()


def seal_like_counting(cfg, config_path, library):
    """What ``gex_runtime.run_counting`` leaves: the settings binding and a sealed marker."""
    process = gex_alignment.library_output_dir(cfg, config_path, library) / "process"
    process.mkdir(parents=True, exist_ok=True)
    identity = gex_alignment.check_counting_settings(cfg, config_path, library, process)
    options = gex_alignment.backend_options(cfg)
    gex_alignment.atomic_json(process / gex_alignment.completion_name(options), {
        "settings_sha256": identity, "complete": True,
        "provenance": {key: options.get(key) for key in
                       ("gene_assignment", "umi_correction", "max_multimaps")}})
    return process


class CheckOutputTest(unittest.TestCase):
    """The real ``check_output``: read-only settings comparison and the cell-bound check."""

    def test_fresh_run_writes_nothing_before_preprocess(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_genome(root)
            config = write_config(root)
            status, recorder, _, err = run_real_check_output(
                ["--config", str(config), "--library", "C1"])
            self.assertEqual(status, 0, err)
            self.assertEqual(recorder.calls[0], "preprocess")
            self.assertFalse((root / "output/gex_C1/process/gex_counting.settings.json").exists())

    def test_corrected_settings_after_a_run_that_stopped_before_counting_are_accepted(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_genome(root)
            config = write_config(root)
            status, recorder, _, _ = run_real_check_output(
                ["--config", str(config), "--library", "C1"], StageRecorder(fail="star_alignment"))
            self.assertEqual(status, step1a.EXIT_STAGE_FAILED)
            # the correction the pipeline asks for changes the settings identity
            config = write_config(root, loaded_cells=1200)
            status, recorder, _, err = run_real_check_output(
                ["--config", str(config), "--library", "C1"])
            self.assertEqual(status, 0, err)
            self.assertEqual(recorder.calls[-1], "validate_completion")

    def test_orphan_settings_binding_of_an_earlier_driver_is_removed(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_genome(root)
            config = write_config(root)
            process = root / "output/gex_C1/process"
            process.mkdir(parents=True)
            binding = process / "gex_counting.settings.json"
            binding.write_text(json.dumps({"schema_version": 1, "settings_sha256": "0" * 64}))
            status, recorder, out, err = run_real_check_output(
                ["--config", str(config), "--library", "C1"])
            self.assertEqual(status, 0, err)
            self.assertFalse(binding.exists())
            self.assertIn("no counting product is bound to it", out)

    def test_sealed_counts_under_other_settings_refuse_the_run_and_name_the_marker(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_genome(root)
            config = write_config(root)
            cfg = yaml.safe_load(config.read_text())
            process = seal_like_counting(cfg, config, "C1")
            status, recorder, _, err = run_real_check_output(
                ["--config", str(config), "--library", "C1"])
            self.assertEqual(status, 0, err)  # same settings: the rerun proceeds
            config = write_config(root, loaded_cells=1200)
            status, recorder, _, err = run_real_check_output(
                ["--config", str(config), "--library", "C1"])
            self.assertEqual(status, step1a.EXIT_USAGE)
            self.assertIn(str(process / "star.complete.json"), err)
            self.assertIn("paths.output_dir", err)
            self.assertEqual(recorder.calls, [])
            (process / "star.complete.json").unlink()
            (process / "star.pending.json").write_text(json.dumps({"settings_sha256": "1" * 64}))
            status, recorder, _, err = run_real_check_output(
                ["--config", str(config), "--library", "C1"])
            self.assertEqual(status, step1a.EXIT_USAGE)
            self.assertIn("star.pending.json", err)
            self.assertTrue((process / "gex_counting.settings.json").exists())

    def test_missing_cell_bound_stops_before_any_work(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_genome(root)
            config = write_config(root, loaded_cells=None)
            status, recorder, _, err = run_real_check_output(
                ["--config", str(config), "--library", "C1"])
            self.assertEqual(status, step1a.EXIT_USAGE)
            for key in ("libraries[].loaded_cells", "cell_calling.loaded_cells_per_sublibrary",
                        "cell_calling.expected_cells_per_sublibrary",
                        "cell_calling.max_cells_per_sublibrary", "cell_calling.cell_umi_threshold",
                        "auto_detect.on_missing_cell_bound"):
                self.assertIn(key, err)
            self.assertEqual(recorder.calls, [])
            self.assertFalse((root / "output/gex_C1").exists())

    def test_other_cell_bound_sources_and_warn_proceed(self):
        cases = [
            {"cell_calling": {"loaded_cells_per_sublibrary": {"C1": 900}}},
            {"cell_calling": {"expected_cells_per_sublibrary": 300}},
            {"cell_calling": {"max_cells_per_sublibrary": 900}},
            {"cell_calling": {"cell_umi_threshold": 100}},
            {"auto_detect": {"on_missing_cell_bound": "warn"}},
        ]
        for extra in cases:
            with self.subTest(extra=extra), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                write_genome(root)
                config = write_config(root, loaded_cells=None, extra=extra)
                status, recorder, out, err = run_real_check_output(
                    ["--config", str(config), "--library", "C1"])
                self.assertEqual(status, 0, err)
                self.assertEqual(recorder.calls[0], "preprocess")
                if "auto_detect" in extra:
                    self.assertIn("no rank bound", out)

    def test_fixed_threshold_without_cell_bound_warns(self):
        for extra, warned in (({"cell_calling": {"cell_umi_threshold": 100}}, True),
                              ({"cell_calling": {"cell_umi_threshold": 100,
                                                 "max_cells_per_sublibrary": 900}}, False)):
            with self.subTest(extra=extra), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                write_genome(root)
                config = write_config(root, loaded_cells=None, extra=extra)
                status, recorder, out, err = run_real_check_output(
                    ["--config", str(config), "--library", "C1"])
                self.assertEqual(status, 0, err)
                self.assertEqual(recorder.calls[0], "preprocess")
                found = [line for line in out.splitlines() if "WARNING" in line and "cell_umi_threshold" in line]
                self.assertEqual(len(found), 1 if warned else 0, out)
                if warned:
                    self.assertIn("libraries[].loaded_cells", found[0])
                    self.assertIn("Step 5", found[0])

    def test_guide_layout_config_validation_stops_on_a10_error(self):
        import pandas as pd
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_genome(root)
            reference = root / "reference.csv"
            pd.DataFrame({"grna_name": ["g1", "g2"], "grna_seq": ["A" * 20, "C" * 20],
                          "ibar_seq": ["GGGGGGG", "TTTTTTT"], "target_gene": ["T", "T"],
                          "position": [1, 1]}).to_csv(reference, index=False)
            guide = {"grna_structure": {"single_guide_mode": True, "fixed_seq_1": "AAGCAGTGG",
                                        "fixed_seq_2": "GTTTAAGAG", "grna_lengths": [19],
                                        "ibar_length": 7, "fixed_seq_max_mismatches": 2},
                     "grna_matching": {"max_lev_dist": 3, "max_lev_dist_ibar": 2}}
            config = write_config(root, extra=guide)
            cfg = yaml.safe_load(config.read_text())
            cfg["paths"]["grna_reference"] = str(reference)
            config.write_text(yaml.safe_dump(cfg, sort_keys=False))
            # no library has guide reads: the guide layout is not validated
            status, recorder, out, err = run_real_check_output(["--config", str(config), "--library", "C1"])
            self.assertEqual(status, 0, err)
            self.assertNotIn("guide layout", out + err)
            for entry in cfg["libraries"]:
                pairs = []
                for pair in entry["gex_fastqs"]:
                    guide = {key: value.replace("_L00", "_gRNA_L00") for key, value in pair.items()}
                    for path in guide.values():
                        Path(path).write_bytes(b"")
                    pairs.append(guide)
                entry["grna_fastqs"] = pairs
            config.write_text(yaml.safe_dump(cfg, sort_keys=False))
            status, recorder, out, err = run_real_check_output(["--config", str(config), "--library", "C1"])
            self.assertEqual(status, step1a.EXIT_USAGE)
            self.assertIn("[guide layout A10, config validation]", err)
            self.assertIn("grna_structure.grna_lengths", err)
            self.assertEqual(recorder.calls, [])
            cfg["auto_detect"] = {"on_mismatch": "warn"}
            config.write_text(yaml.safe_dump(cfg, sort_keys=False))
            status, recorder, out, err = run_real_check_output(["--config", str(config), "--library", "C1"])
            self.assertEqual(status, 0, err)
            self.assertIn("overridden by auto_detect.on_mismatch: warn", out)

    def test_both_expected_and_max_cells_is_a_usage_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_genome(root)
            config = write_config(root, extra={"cell_calling": {
                "expected_cells_per_sublibrary": 300, "max_cells_per_sublibrary": 900}})
            status, recorder, _, err = run_real_check_output(
                ["--config", str(config), "--library", "C1"])
            self.assertEqual(status, step1a.EXIT_USAGE)
            self.assertIn("both set", err)
            self.assertEqual(recorder.calls, [])

    def test_the_bound_rule_is_the_run_context_one(self):
        """The driver calls gex_run_context.check_cell_bound; it keeps no copy of the rule."""
        from scripts import gex_run_context
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_genome(root)
            config = write_config(root)
            with mock.patch.object(gex_run_context, "check_cell_bound",
                                   side_effect=gex_run_context.RunContextError("rule says no")) as rule:
                status, recorder, _, err = run_real_check_output(
                    ["--config", str(config), "--library", "C1"])
            self.assertEqual(status, step1a.EXIT_USAGE)
            self.assertIn("rule says no", err)
            self.assertEqual(recorder.calls, [])
            self.assertEqual(rule.call_args.args[1:], (config.resolve(), "C1"))
        text = (ROOT / "scripts/run_gex_step1a.py").read_text()
        self.assertNotIn("expected_cells_per_sublibrary", text)


class RealPreprocessRestartTest(preprocess_tests.PreprocessCase):
    """``main`` with the real check_output, environment stage and preprocess.

    The synthetic library of tests/test_gex_preprocess.py; STAR, counting
    (which leaves the settings binding and a sealed marker as
    ``gex_runtime.run_counting`` does), register-fresh and the completion check
    are stubbed. Covers a failed first run, the corrected run, a rerun and a
    rerun under changed settings.
    """

    def make_config(self):
        cfg = super().make_config()
        cfg["libraries"][0]["loaded_cells"] = 500
        return cfg

    def setUp(self):
        super().setUp()
        write_genome(self.root)

    def run_driver(self):
        recorder = StageRecorder()

        def counting(cfg, config_path, library, threads, backend):
            recorder.calls.append("counting")
            seal_like_counting(cfg, config_path, library)

        patches = [mock.patch.object(step1a, "run_star_stage", recorder.star),
                   mock.patch.object(step1a, "run_counting_stage", counting),
                   mock.patch.object(step1a, "register_fresh_stage", recorder.register),
                   mock.patch.object(step1a, "validate_stage", recorder.validate)]
        stdout, stderr = io.StringIO(), io.StringIO()
        with mock.patch.dict(os.environ, {"NSLOTS": "1"}):
            for patch in patches:
                patch.start()
            try:
                with redirect_stdout(stdout), redirect_stderr(stderr):
                    status = step1a.main(["--config", str(self.config_path), "--library", "S1"])
            finally:
                for patch in reversed(patches):
                    patch.stop()
        return status, recorder, stdout.getvalue(), stderr.getvalue()

    def test_failed_preprocess_then_corrected_run_then_rerun(self):
        process = self.root / "output/gex_S1/process"
        self.write_fastqs(self.lanes, truncate_r2_of=2)
        status, recorder, _, err = self.run_driver()
        self.assertEqual(status, step1a.EXIT_STAGE_FAILED, err)
        self.assertIn("stage preprocess failed", err)
        self.assertFalse((process / "gex_counting.settings.json").exists())
        self.assertFalse((process / "preprocess.complete.json").exists())

        # the input is repaired; check B2 then finds occupied wells outside the layout
        self.write_fastqs(self.lanes)
        status, recorder, _, err = self.run_driver()
        self.assertEqual(status, step1a.EXIT_STAGE_FAILED, err)
        self.assertIn("[B2]", err)
        self.assertIn("libraries[].excluded_round1_wells", err)
        self.assertFalse((process / "gex_counting.settings.json").exists())

        # the remedy B2 prints, followed in place: declare the wells excluded
        self.cfg["libraries"][0]["excluded_round1_wells"]["wells"] = "B1,C1,C2"
        self.write_config()
        status, recorder, _, err = self.run_driver()
        self.assertEqual(status, 0, err)
        self.assertEqual(recorder.calls, ["star_alignment", "counting", "validate_completion"])
        completion = json.loads((process / "preprocess.complete.json").read_text())
        identity = gex_alignment.settings_identity(self.cfg, self.config_path, "S1")
        self.assertEqual(completion["settings_identity"], identity)

        status, recorder, out, err = self.run_driver()
        self.assertEqual(status, 0, err)
        self.assertEqual(json.loads((process / "preprocess.complete.json").read_text()), completion)

        self.cfg["libraries"][0]["loaded_cells"] = 700
        self.write_config()
        status, recorder, out, err = self.run_driver()
        self.assertEqual(status, step1a.EXIT_USAGE)
        self.assertIn("star.complete.json", err)
        self.assertNotIn("stage preprocess: start", out)
        self.assertEqual(recorder.calls, [])


class AdapterTest(unittest.TestCase):
    """The stage adapters pass the arguments the real entry points accept (autospec)."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        write_genome(self.root)
        self.config = write_config(self.root)
        self.cfg = yaml.safe_load(self.config.read_text())

    def test_preprocess_adapter(self):
        from scripts import gex_preprocess
        with mock.patch.object(gex_preprocess, "run_preprocess", autospec=True) as run:
            step1a.run_preprocess_stage(self.cfg, self.config, "C1", self.root / "out", 4, True)
        args, kwargs = run.call_args
        self.assertEqual(args[2:4], ("C1", self.root / "out"))
        self.assertEqual(kwargs["settings_identity"],
                         gex_alignment.settings_identity(self.cfg, self.config, "C1"))
        self.assertEqual((kwargs["workers"], kwargs["reuse"]), (4, False))
        self.assertEqual(Path(kwargs["genome_dir"]).resolve(), (self.root / "genome").resolve())

    def test_star_adapter(self):
        from scripts import gex_star
        with mock.patch.object(gex_star, "run_alignment", autospec=True) as run:
            step1a.run_star_stage(self.cfg, self.config, "C1", 8)
        run.assert_called_once_with(self.cfg, self.config, "C1", 8)

    def test_counting_adapter_passes_the_route_counter(self):
        from scripts import gex_runtime
        for backend, module_name in (("star", "scripts.run_star_fractional"),
                                     ("kallisto", "scripts.run_kallisto_gex")):
            with self.subTest(backend=backend):
                try:
                    counter = __import__(module_name, fromlist=["run_counting"])
                except ModuleNotFoundError as error:
                    self.skipTest(f"{module_name} needs {error.name}, which is not installed here")
                with mock.patch.object(gex_runtime, "run_counting", autospec=True) as run:
                    step1a.run_counting_stage(self.cfg, self.config, "C1", 6, backend)
                run.assert_called_once_with(self.cfg, self.config, "C1", 6, counter.run_counting)

    def test_register_fresh_adapter(self):
        from scripts import gex_grna_bam_filter
        out_dir = self.root / "output/gex_C1"
        with mock.patch.object(gex_grna_bam_filter, "register_fresh_harmonized_bam", autospec=True,
                               return_value=({}, out_dir / "x.json")) as run:
            path = step1a.register_fresh_stage(self.cfg, self.config, "C1", out_dir)
        self.assertEqual(path, out_dir / "x.json")
        filter_manifest = (gex_alignment.resolve_path(self.cfg["paths"]["output_dir"], self.config)
                           / "gex_grna_filter/C1/rejected_pairs.complete.json")
        run.assert_called_once_with(out_dir / "process/barcode_headAligned_sorted.bam", out_dir,
                                    filter_manifest, library="C1")

    def test_validate_adapter(self):
        with mock.patch.object(gex_alignment, "validate_completion", autospec=True) as run:
            step1a.validate_stage(self.cfg, self.config, "C1")
        run.assert_called_once_with(self.cfg, self.config, "C1", verify_outputs=False)


class EntryPointWiringTest(unittest.TestCase):
    def test_step1a_wrapper_calls_the_native_driver(self):
        text = (ROOT / "submit/submit_step1a_gex_array.sh").read_text()
        self.assertIn('"${SCRIPTS_DIR}/run_gex_step1a.py"', text)
        self.assertIn('--task-index "${TASK_ID}"', text)
        self.assertIn('--threads "${NSLOTS:-16}"', text)
        self.assertNotRegex(text, r"split-?pipe_?(gex_)?wrapper|SPLITPIPE|--mode ")

    def test_step1b_wrapper_combines_natively(self):
        text = (ROOT / "submit/submit_step1b_gex_combine.sh").read_text()
        self.assertIn('"${SCRIPTS_DIR}/combine_kallisto_gex.py" --config "${CONFIG}"', text)
        self.assertIn("validate_gex_filter_manifests.py", text)
        self.assertNotIn("splitpipe_wrapper", text)
        self.assertNotIn("SPLITPIPE", text)
        self.assertNotIn("--field shared_counter", text)

    def test_no_parse_wrapper_import_in_the_driver(self):
        text = (ROOT / "scripts/run_gex_step1a.py").read_text()
        self.assertIsNone(re.search(r"^\s*(import|from)\s+\S*splitpipe", text, re.M))
        self.assertNotIn("splitpipe_gex_wrapper", text)
        self.assertNotIn("splitpipe_wrapper", text)


TEMPLATES = ("config.yaml", "config_dual.yaml", "config_single.yaml", "config_rgupta.yaml",
             "config_rgupta_single.yaml", "config_rgupta_single_no_ibar.yaml")
STOCK_SET = ROOT / "references/barcode_sets/stock/parse-n141_R1_v3_8.tsv"
STOCK_SKIP = ("the Parse stock barcode sets are not imported in this checkout "
              "(python scripts/import_stock_barcode_sets.py --parse-dir <paths.splitpipe_dir>)")
PILOT_LOADED = {"C1": 16250, "C2": 16250, "T1": 18750, "T2": 18750}
PILOT_EXCLUDED = {"C1": "A1", "C2": "A1", "T1": "B1", "T2": "B1"}
PILOT_REASON = "other cell type; sequenced under different sublibrary indices"


def uncomment_region(text, marker):
    """``text`` with the commented lines between ``# >>> marker`` and ``# <<< marker`` active."""
    out, inside = [], False
    for line in text.split("\n"):
        stripped = line.strip()
        if stripped.startswith(f"# >>> {marker}"):
            inside = True
            continue
        if stripped.startswith(f"# <<< {marker}"):
            inside = False
            continue
        if inside:
            match = re.match(r"^(\s*)# ?(.*)$", line)
            if match is None:
                raise AssertionError(f"uncommented line inside the {marker} region: {line!r}")
            line = match.group(1) + match.group(2)
        out.append(line)
    if inside:
        raise AssertionError(f"unterminated {marker} region")
    return "\n".join(out)


def native_form(path):
    """The config with its native-layout regions active and the legacy layout keys removed."""
    cfg = yaml.safe_load(uncomment_region(path.read_text(), "native-layout"))
    for key in ("kit", "chemistry", "sample_wells"):
        cfg["splitpipe"].pop(key)
    for entry in cfg["libraries"]:
        entry.pop("sample_name")
    return cfg


class TemplateConfigTest(unittest.TestCase):
    """Every config template loads through pipeline_config and declares a cell bound."""

    @classmethod
    def setUpClass(cls):
        import warnings
        from scripts import pipeline_config
        cls.pc = pipeline_config
        cls.configs = {}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", pipeline_config.LegacyConfigWarning)
            for name in TEMPLATES:
                if (ROOT / name).exists():
                    cls.configs[name] = pipeline_config.load_config(ROOT / name)

    def setUp(self):
        import warnings
        catcher = warnings.catch_warnings()
        catcher.__enter__()
        self.addCleanup(catcher.__exit__, None, None, None)
        warnings.simplefilter("ignore", self.pc.LegacyConfigWarning)

    def test_every_template_loads_and_declares_loaded_cells(self):
        self.assertIn("config.yaml", self.configs)
        for name, cfg in self.configs.items():
            with self.subTest(config=name):
                self.pc.cell_calling_options(cfg)
                self.pc.auto_detect_options(cfg)
                for library in self.pc.library_names(cfg):
                    loaded = self.pc.loaded_cells(cfg, library)
                    self.assertIsInstance(loaded, int)
                    self.assertGreater(loaded, 0)
                translated = self.pc.translate_legacy(cfg, ROOT / name)
                self.assertNotIn("max_cells_per_sublibrary", translated.get("cell_calling") or {})

    def test_pilot_loaded_cells(self):
        cfg = self.configs["config.yaml"]
        self.assertEqual({library: self.pc.loaded_cells(cfg, library)
                          for library in self.pc.library_names(cfg)}, PILOT_LOADED)

    def test_commented_auto_detect_defaults_equal_the_spec(self):
        for name in self.configs:
            with self.subTest(config=name):
                block = yaml.safe_load(uncomment_region(
                    "\n".join(line for line in (ROOT / name).read_text().split("\n")
                              if not line.strip().startswith(("# >>> native", "# <<< native"))
                              ), "auto-detect-defaults"))["auto_detect"]
                self.assertTrue(block)
                # The block lists every key of the spec, no more and no fewer.
                self.assertEqual(set(block), set(self.pc.AUTO_DETECT_SPEC))
                for key, value in block.items():
                    self.assertIn(key, self.pc.AUTO_DETECT_SPEC)
                    expected = self.pc.AUTO_DETECT_SPEC[key][0]
                    if isinstance(expected, tuple):
                        expected = list(expected)
                    self.assertEqual(value, expected, key)
                self.pc.auto_detect_options({"auto_detect": block})

    @unittest.skipUnless(STOCK_SET.is_file(), STOCK_SKIP)
    def test_template_layouts_load_in_both_forms(self):
        import warnings
        from scripts import barcode_layout
        for name, cfg in self.configs.items():
            native = native_form(ROOT / name)
            self.pc.validate_blocks(native)
            with self.subTest(config=name), warnings.catch_warnings():
                warnings.simplefilter("ignore", self.pc.LegacyConfigWarning)
                for library in self.pc.library_names(cfg):
                    legacy = barcode_layout.load_layout(cfg, str(ROOT / name), library, quiet=True)
                    switched = barcode_layout.load_layout(native, str(ROOT / name), library, quiet=True)
                    self.assertEqual(legacy.whitelist_identity, switched.whitelist_identity)
                    self.assertEqual(list(switched.samples), self.pc.library_samples(cfg, library))
                    excluded = switched.excluded_round1_winds()
                    self.assertEqual(legacy.kept_round1_winds(), frozenset(range(1, 25)))
                    if name == "config.yaml":
                        # The excluded wells hold in the legacy form too (DESIGN.md 18.1).
                        well = PILOT_EXCLUDED[library]
                        self.assertEqual([switched.well_label(1, wind) for wind in sorted(excluded)], [well])
                        self.assertEqual(switched.excluded_round1_reason, PILOT_REASON)
                        self.assertEqual(len(switched.allowed_round1_winds()), 23)
                        self.assertEqual(legacy.excluded_round1_winds(), excluded)
                        self.assertEqual(legacy.allowed_round1_winds(), switched.allowed_round1_winds())
                    else:
                        self.assertEqual(len(legacy.allowed_round1_winds()), 24)
                        self.assertEqual(excluded, frozenset())
                        self.assertEqual(switched.allowed_round1_winds(), legacy.allowed_round1_winds())


class PrefixStarStep1aTest(unittest.TestCase):
    """DESIGN 18.5 item 4 at Step 1a: a leading/trailing '*' of gex_prefix is stripped
    for discovery with one notice line; any other wildcard, whitespace or '/' is one
    ERROR line naming the key (exit 2) before any stage runs."""

    def prefixed(self, root, prefix):
        config = write_config(root)
        cfg = yaml.safe_load(config.read_text())
        for entry in cfg["libraries"]:
            del entry["gex_fastqs"]
            entry["gex_prefix"] = prefix.replace("NAME", entry["sublibrary_name"])
        config.write_text(yaml.safe_dump(cfg, sort_keys=False))
        return config

    def test_leading_and_trailing_star_resolve_the_same_pairs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for prefix in ("*NAME", "NAME*", "*NAME*"):
                with self.subTest(prefix=prefix):
                    fastq_inputs._PREFIX_NOTICES.clear()
                    config = self.prefixed(root, prefix)
                    status, recorder, _, err = run_main(["--config", str(config), "--library", "C1"])
                    self.assertEqual(status, step1a.EXIT_OK, err)
                    self.assertIn("NOTICE: libraries[].gex_prefix", err)
                    self.assertEqual(recorder.calls[0], "check_output")
                    pairs = fastq_inputs.resolve_fastq_pairs(yaml.safe_load(config.read_text()), "C1",
                                                             "gex", config_path=str(config))
                    self.assertEqual([os.path.basename(pair.r1) for pair in pairs],
                                     ["C1_L001_R1_001.fastq.gz", "C1_L002_R1_001.fastq.gz"])

    def test_other_wildcards_are_one_error_line_naming_the_key(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for prefix in ("C*NAME", "NAME?", "NAME _", "fastq/NAME"):
                with self.subTest(prefix=prefix):
                    config = self.prefixed(root, prefix)
                    status, recorder, _, err = run_main(["--config", str(config), "--library", "C1"])
                    self.assertEqual(status, step1a.EXIT_USAGE, err)
                    lines = err.strip().splitlines()
                    self.assertEqual(len(lines), 1, err)
                    self.assertTrue(lines[0].startswith("[run_gex_step1a] ERROR:"), err)
                    self.assertIn("libraries[].gex_prefix", lines[0])
                    self.assertEqual(recorder.calls, [])


if __name__ == "__main__":
    unittest.main()
