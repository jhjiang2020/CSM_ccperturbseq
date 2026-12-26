"""Guard: the production pipeline runs without the Parse split-pipe package.

The production set is computed, not listed: every Python file that a
production submit script names (``submit/submit_step*.sh``,
``submit/submit_barcode_detect.sh``, ``submit/submit_build_gex_reference.sh``,
plus shell files they ``source``), and every in-repository module those files
import, transitively. A module counts as imported when it appears in an
``import`` / ``from ... import`` statement, in an ``importlib.import_module`` /
``__import__`` call with a literal name, or as a literal ``<name>.py`` file
name of an existing ``scripts/<name>.py`` (files loaded by path at run time,
such as the GEX decontamination hook).

A production file fails the guard when it

* imports a module whose top-level name is ``splitpipe`` or ``cy_utils``
  (statement, ``importlib.import_module`` or ``__import__`` with a literal);
* holds a string literal equal to ``split-pipe`` or ending in ``/split-pipe``;
* reads the config key ``paths.splitpipe_dir`` (a string literal equal to
  ``splitpipe_dir`` or an attribute of that name).

Not failures: the legacy config section ``splitpipe`` (read only by
``pipeline_config.translate_legacy``), the environment name ``splitpipe``, and
labels such as ``splitpipe_pre_router``. Prose that mentions split-pipe inside
a longer string is not a failure either.

Exempt by exact path (``ALLOWLIST``): the stock barcode importer, which reads
Parse barcode data files once at setup and imports nothing from Parse; the
frozen benchmark tools (including the capture stage of
``scripts/grna_assignment_benchmark.py``); and the retired Parse wrapper files
that remain on disk until they are removed. The legacy-only readers of old
output directories sit inside production files that pass the guard, so they
need no entry. A path on the allowlist that no longer exists, or that belongs
to the production set, fails the guard: the list cannot outlive the files it
names, and it cannot exempt a file the pipeline runs.

The production submit scripts themselves must not call ``split-pipe`` or read
``splitpipe_dir`` outside comments.
"""
from __future__ import annotations

import ast
import re
import tempfile
import textwrap
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]

# Entry points of the production pipeline (relative to the repository root).
PRODUCTION_SUBMIT_GLOBS = (
    "submit/submit_step*.sh",
    "submit/submit_barcode_detect.sh",
    "submit/submit_build_gex_reference.sh",
)

FORBIDDEN_MODULES = frozenset({"splitpipe", "cy_utils"})
FORBIDDEN_KEY = "splitpipe_dir"
FORBIDDEN_EXECUTABLE = "split-pipe"

# Exact paths exempt from the guard, with the reason. Remove an entry in the
# same change that removes its file.
ALLOWLIST = {
    # Setup tool: copies Parse barcode tables once per checkout (data files
    # only; it imports no Parse code).
    "scripts/import_stock_barcode_sets.py": "stock barcode importer (reads data files)",
    # The legacy-only readers (the existing-alignment sandbox code in
    # scripts/gex_grna_bam_filter.py and its validator
    # scripts/validate_gex_filter_manifests.py) are not listed: they live in
    # production files that pass the guard, and listing a production file
    # would exempt all of it. Add an entry here only for a legacy-only file
    # that is outside the production set.
    # Frozen benchmark tools: they run only from the pre-change snapshot.
    "scripts/benchmark_gex_v2.py": "frozen benchmark tool",
    "scripts/benchmark_gex_common.py": "frozen benchmark tool",
    "scripts/benchmark_gex_v2_report.py": "frozen benchmark tool",
    # Benchmark tooling whose capture stage calls the retired Parse wrapper and
    # stops with a message when that wrapper is absent.
    "scripts/grna_assignment_benchmark.py": "benchmark tooling (capture stage calls the retired wrapper)",
}


# --------------------------------------------------------------------------
# Production set
# --------------------------------------------------------------------------

_SCRIPT_FILE = re.compile(r"(?<![A-Za-z0-9_.-])([A-Za-z0-9_]+)\.py\b")
_SCRIPT_MODULE = re.compile(r"\bscripts\.([A-Za-z_][A-Za-z0-9_]*)\b")
_SOURCE_LINE = re.compile(r"^\s*(?:source|\.)\s+\"?([^\"\s;]+\.sh)\"?", re.MULTILINE)
_PY_FILE_NAME = re.compile(r"(?:^|/)([A-Za-z0-9_]+)\.py$")


def submit_entry_points(root: Path) -> list[Path]:
    """Production submit scripts (macOS ``._*`` side files skipped)."""
    found: set[Path] = set()
    for pattern in PRODUCTION_SUBMIT_GLOBS:
        for path in root.glob(pattern):
            if path.is_file() and not path.name.startswith("._"):
                found.add(path)
    return sorted(found)


def _shell_closure(root: Path, entries: list[Path]) -> list[Path]:
    """Entry scripts plus the in-repository shell files they ``source``."""
    seen: dict[Path, None] = {}
    stack = list(entries)
    while stack:
        path = stack.pop()
        if path in seen:
            continue
        seen[path] = None
        for name in _SOURCE_LINE.findall(path.read_text(errors="replace")):
            candidate = root / "submit" / Path(name).name
            if candidate.is_file() and candidate not in seen:
                stack.append(candidate)
    return sorted(seen)


def _module_file(root: Path, name: str) -> Path | None:
    """``scripts/<name>.py`` for an in-repository module name, else None."""
    if not name:
        return None
    parts = name.split(".")
    if parts[0] == "scripts":
        parts = parts[1:]
    if not parts:
        return None
    candidate = root / "scripts" / f"{parts[0]}.py"
    return candidate if candidate.is_file() else None


def _literal_import_name(node: ast.Call) -> str | None:
    """The literal module name of ``importlib.import_module("x")`` / ``__import__("x")``."""
    func = node.func
    name = func.attr if isinstance(func, ast.Attribute) else getattr(func, "id", None)
    if name not in ("import_module", "__import__") or not node.args:
        return None
    first = node.args[0]
    if isinstance(first, ast.Constant) and isinstance(first.value, str):
        return first.value
    return None


def imported_names(tree: ast.AST) -> list[tuple[str, int]]:
    """Every module name a file imports, with its line (statements and literal calls)."""
    names: list[tuple[str, int]] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            names.extend((alias.name, node.lineno) for alias in node.names)
        elif isinstance(node, ast.ImportFrom):
            if node.level:
                continue
            module = node.module or ""
            if module == "scripts":
                names.extend((f"scripts.{alias.name}", node.lineno) for alias in node.names)
            else:
                names.append((module, node.lineno))
        elif isinstance(node, ast.Call):
            literal = _literal_import_name(node)
            if literal is not None:
                names.append((literal, node.lineno))
    return names


def _referenced_files(root: Path, tree: ast.AST) -> set[Path]:
    """In-repository modules a file imports or loads by a literal file name."""
    found: set[Path] = set()
    for name, _ in imported_names(tree):
        target = _module_file(root, name)
        if target is not None:
            found.add(target)
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            match = _PY_FILE_NAME.search(node.value.strip())
            if match:
                target = root / "scripts" / f"{match.group(1)}.py"
                if target.is_file():
                    found.add(target)
    return found


def production_python_files(root: Path) -> list[Path]:
    """The production set: files named by the production submit scripts and
    everything they import from ``scripts/``, transitively."""
    pending: list[Path] = []
    for shell in _shell_closure(root, submit_entry_points(root)):
        text = "\n".join(line for line in shell.read_text(errors="replace").splitlines()
                         if not line.lstrip().startswith("#"))
        for name in _SCRIPT_FILE.findall(text) + _SCRIPT_MODULE.findall(text):
            target = root / "scripts" / f"{name}.py"
            if target.is_file():
                pending.append(target)
    seen: set[Path] = set()
    while pending:
        path = pending.pop()
        if path in seen:
            continue
        seen.add(path)
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        pending.extend(_referenced_files(root, tree) - seen)
    return sorted(seen)


# --------------------------------------------------------------------------
# Violations
# --------------------------------------------------------------------------


def python_violations(path: Path, root: Path) -> list[str]:
    """``relative/path:line: reason: text`` for every forbidden use in one file."""
    text = path.read_text(encoding="utf-8")
    lines = text.splitlines()
    tree = ast.parse(text, filename=str(path))
    relative = path.relative_to(root).as_posix()
    found: list[tuple[int, str]] = []

    for name, line in imported_names(tree):
        if name.split(".")[0] in FORBIDDEN_MODULES:
            found.append((line, f"imports {name}"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            value = node.value
            if value == FORBIDDEN_EXECUTABLE or value.endswith("/" + FORBIDDEN_EXECUTABLE):
                found.append((node.lineno, f"string literal {value!r}"))
            if value == FORBIDDEN_KEY:
                found.append((node.lineno, "reads paths.splitpipe_dir"))
        elif isinstance(node, ast.Attribute) and node.attr == FORBIDDEN_KEY:
            found.append((node.lineno, "reads paths.splitpipe_dir"))

    out = []
    for line, reason in sorted(set(found)):
        source = lines[line - 1].strip() if 0 < line <= len(lines) else ""
        out.append(f"{relative}:{line}: {reason}: {source}")
    return out


_SHELL_FORBIDDEN = re.compile(r"(?<![A-Za-z0-9_-])split-pipe(?![A-Za-z0-9_-])|splitpipe_dir")


def shell_violations(path: Path, root: Path) -> list[str]:
    """Non-comment lines of a submit script that call split-pipe or read splitpipe_dir."""
    out = []
    relative = path.relative_to(root).as_posix()
    for number, line in enumerate(path.read_text(errors="replace").splitlines(), start=1):
        code = line.split("#", 1)[0] if not line.lstrip().startswith("#!") else ""
        if _SHELL_FORBIDDEN.search(code):
            out.append(f"{relative}:{number}: {line.strip()}")
    return out


def guard_report(root: Path) -> tuple[list[Path], list[str]]:
    """(production files checked, violations) for a repository root."""
    allowed = {root / relative for relative in ALLOWLIST}
    checked = [path for path in production_python_files(root) if path not in allowed]
    violations = []
    for path in checked:
        violations.extend(python_violations(path, root))
    for shell in _shell_closure(root, submit_entry_points(root)):
        violations.extend(shell_violations(shell, root))
    return checked, violations


# --------------------------------------------------------------------------
# Tests
# --------------------------------------------------------------------------


class NoParseRuntimeTest(unittest.TestCase):
    def test_production_set_is_found(self):
        files = {path.relative_to(ROOT).as_posix() for path in production_python_files(ROOT)}
        # The entry points of every step and a few of their imports: if these
        # are missing, the computation of the production set is broken.
        for expected in (
            "scripts/run_gex_step1a.py",
            "scripts/combine_kallisto_gex.py",
            "scripts/02_extract_grna_barcodes.py",
            "scripts/03_match_grna_ibar.py",
            "scripts/04_assign_grna_to_cells.py",
            "scripts/05_build_anndata.py",
            "scripts/barcode_detect.py",
            "scripts/build_gex_reference.py",
            "scripts/pipeline_config.py",
            "scripts/barcode_layout.py",
            "scripts/barcode_decoder.py",
            "scripts/gex_preprocess.py",
            "scripts/gex_grna_preprocess_hook.py",
        ):
            self.assertIn(expected, files)

    def test_production_files_do_not_use_the_parse_runtime(self):
        checked, violations = guard_report(ROOT)
        self.assertGreater(len(checked), 10)
        self.assertEqual(violations, [], "\n" + "\n".join(violations))

    def test_allowlist_names_existing_files_only(self):
        missing = [relative for relative in ALLOWLIST if not (ROOT / relative).is_file()]
        self.assertEqual(missing, [], "remove allowlist entries whose file is gone")

    def test_no_production_file_is_allowlisted(self):
        production = {path.relative_to(ROOT).as_posix() for path in production_python_files(ROOT)}
        self.assertEqual(sorted(production & set(ALLOWLIST)), [])

    def test_stock_importer_imports_no_parse_code(self):
        path = ROOT / "scripts/import_stock_barcode_sets.py"
        tree = ast.parse(path.read_text(encoding="utf-8"))
        forbidden = [name for name, _ in imported_names(tree)
                     if name.split(".")[0] in FORBIDDEN_MODULES]
        self.assertEqual(forbidden, [])


class GuardSelfCheckTest(unittest.TestCase):
    """The guard must be able to fail: synthetic offending repositories."""

    def _repository(self, files: dict[str, str]) -> Path:
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        root = Path(directory.name)
        (root / "scripts").mkdir()
        (root / "submit").mkdir()
        for relative, text in files.items():
            path = root / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(textwrap.dedent(text))
        return root

    def test_transitive_import_of_splitpipe_is_caught(self):
        root = self._repository({
            "submit/submit_step9_demo.sh": 'python3 "${SCRIPTS_DIR}/entry.py" --config x\n',
            "scripts/entry.py": """
                try:
                    import scripts.helper as helper
                except ModuleNotFoundError:
                    import helper
            """,
            "scripts/helper.py": """
                def run():
                    from splitpipe import dge
                    return dge
            """,
            "scripts/unrelated.py": "import splitpipe\n",
        })
        files = {path.name for path in production_python_files(root)}
        self.assertEqual(files, {"entry.py", "helper.py"})
        _, violations = guard_report(root)
        self.assertEqual(len(violations), 1, violations)
        self.assertIn("scripts/helper.py:3: imports splitpipe", violations[0])

    def test_each_forbidden_form_is_caught(self):
        root = self._repository({
            "submit/submit_barcode_detect.sh": "python3 scripts/bad.py\n",
            "scripts/bad.py": """
                import importlib
                import cy_utils
                module = importlib.import_module("splitpipe.molinfo")
                other = __import__("cy_utils")
                executable = "split-pipe"
                path = "/opt/parse/split-pipe"
                def vendor(cfg):
                    return cfg["paths"]["splitpipe_dir"]
                def vendor2(cfg):
                    return cfg["paths"].get("splitpipe_dir")
                def vendor3(paths):
                    return paths.splitpipe_dir
                fine = "the split-pipe wrapper is retired"
                label = "splitpipe_pre_router"
                section = "splitpipe"
            """,
        })
        _, violations = guard_report(root)
        lines = sorted(int(item.split(":")[1]) for item in violations)
        self.assertEqual(lines, [3, 4, 5, 6, 7, 9, 11, 13], violations)

    def test_file_loaded_by_name_joins_the_production_set(self):
        root = self._repository({
            "submit/submit_build_gex_reference.sh": "python3 ${PROJECT_DIR}/scripts/driver.py\n",
            "scripts/driver.py": """
                from pathlib import Path
                HOOK = Path(__file__).parent / "hook.py"
            """,
            "scripts/hook.py": "import splitpipe.molinfo\n",
        })
        _, violations = guard_report(root)
        self.assertEqual([item.split(":")[0] for item in violations], ["scripts/hook.py"])

    def test_allowlisted_path_is_exempt_and_shell_lines_are_checked(self):
        root = self._repository({
            "submit/submit_step1a_demo.sh": textwrap.dedent("""\
                #!/bin/bash
                # split-pipe used to run here; comments are fine
                python3 scripts/benchmark_gex_v2.py
                SP=$(python3 -c "print(cfg['paths']['splitpipe_dir'])")
            """),
            "scripts/benchmark_gex_v2.py": "import splitpipe\n",
        })
        _, violations = guard_report(root)
        self.assertEqual(violations, ["submit/submit_step1a_demo.sh:4: "
                                      "SP=$(python3 -c \"print(cfg['paths']['splitpipe_dir'])\")"])


if __name__ == "__main__":
    unittest.main()
