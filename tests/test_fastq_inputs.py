"""Tests of scripts/fastq_inputs.py (DESIGN.md section 4.6).

Run from the repository root:
    python -m unittest discover -s tests -p test_fastq_inputs.py
"""

import contextlib
import copy
import gzip
import io
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from scripts import fastq_inputs as fi


def write_fastq(path, records, *, plain=False):
    """Write (name, sequence) or (name, sequence, quality) records."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    opener = open if plain else gzip.open
    with opener(path, "wt", newline="") as handle:
        for record in records:
            name, sequence = record[0], record[1]
            quality = record[2] if len(record) > 2 else "I" * len(sequence)
            handle.write(f"@{name}\n{sequence}\n+\n{quality}\n")
    return str(path)


def touch_pair(directory, r1_name):
    """Create an R1 file and its R2 mate; return the R1 path."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    r1 = directory / r1_name
    r1.touch()
    (directory / r1_name.replace("_R1_", "_R2_")).touch()
    return str(r1)


class VersionSortTest(unittest.TestCase):
    #: Hand-derived GNU `sort -V` order (also checked against real GNU sort when present).
    PINNED = [
        ".",
        "..",
        ".a",
        "1.0~rc1",
        "1.0",
        "8.01",
        "8.1",
        "8.5",
        "8.010",
        "8.10",
        "8.49",
        "8.100",
        "A2",
        "a~",
        "a",
        "a1",
        "a2",
        "a10",
        "aa",
        "ab",
        "a_b",
        "b",
        "/d/CSMC1_S1_L1_R1_001.fastq.gz",
        "/d/CSMC1_S1_L002_R1_001.fastq.gz",
        "/d/CSMC1_S1_L02_R1_001.fastq.gz",
        "/d/CSMC1_S1_L2_R1_001.fastq.gz",
        "/d/CSMC1_S1_L10_R1_001.fastq.gz",
        "/d/Run2/CSMC1_S1_L3_R1_001.fastq.gz",
        "/d/Zeta_CSMC1_S1_L1_R1_001.fastq.gz",
        "/d/alpha_CSMC1_S1_L1_R1_001.fastq.gz",
        "/d/extra/CSMC1_S1_L4_R1_001.fastq.gz",
        "/d/lane9/CSMC1_x_R1_1.fastq.gz",
        "/d/lane10/CSMC1_x_R1_1.fastq.gz",
    ]

    def test_pinned_order(self):
        self.assertEqual(fi.version_sort(reversed(self.PINNED)), self.PINNED)
        self.assertEqual(fi.version_sort(sorted(self.PINNED)), self.PINNED)

    def test_rules(self):
        less = lambda a, b: self.assertLess(fi.version_compare(a, b), 0, (a, b))
        less("lane2", "lane10")            # digit runs compare as numbers
        less("L9_x", "L10_x")
        less("Sample_b", "sample_a")       # upper case before lower case (byte order)
        less("ab", "a_b")                  # letters before other characters
        less("a", "ab")                    # a shorter name first
        less("a~", "a")                    # tilde before everything, even the end
        less("x.fastq.gz", "x1.fastq.gz")  # the suffix is set aside first
        less("x1.fastq.gz", "x1a.fastq.gz")
        less("x01.fastq.gz", "x1.fastq.gz")  # equal numbers: bytes decide
        self.assertEqual(fi.version_compare("same", "same"), 0)
        self.assertGreater(fi.version_compare("lane10", "lane2"), 0)

    def test_differs_from_plain_and_from_case_insensitive_order(self):
        names = ["x_L10_R1_001.fastq.gz", "x_L2_R1_001.fastq.gz", "X_L3_R1_001.fastq.gz"]
        self.assertEqual(
            fi.version_sort(names),
            ["X_L3_R1_001.fastq.gz", "x_L2_R1_001.fastq.gz", "x_L10_R1_001.fastq.gz"],
        )
        self.assertNotEqual(fi.version_sort(names), sorted(names))

    def test_agrees_with_gnu_sort_when_available(self):
        sort = shutil.which("sort")
        version = ""
        if sort:
            version = subprocess.run(
                [sort, "--version"], capture_output=True, text=True, check=False
            ).stdout
        if "GNU coreutils" not in version:
            self.skipTest("no GNU sort on this machine; the pinned order is hand-derived")
        result = subprocess.run(
            [sort, "-V"],
            input="\n".join(reversed(self.PINNED)) + "\n",
            capture_output=True,
            text=True,
            check=True,
            env={**os.environ, "LC_ALL": "C"},
        )
        self.assertEqual(result.stdout.splitlines(), self.PINNED)


class TokenTest(unittest.TestCase):
    def test_prefix_is_token(self):
        cases = [
            ("23JVL_5_0470_CSMC1_S1_L005", "CSMC1", True),
            ("23JVL_5_0470_CSMC10_S1_L005", "CSMC1", False),
            ("23JVL_5_0470_XCSMC1_S1_L005", "CSMC1", False),
            ("run_CSMS12_C1_S3_L005", "CSMS12_C1", True),
            ("run_CSMS12_C10_S3_L005", "CSMS12_C1", False),
            ("C1", "C1", True),
            ("a-C1.b", "C1", True),
            ("C1x", "C1", False),
            ("c1_S1", "C1", False),          # case-sensitive
            ("run_S1_L001", "S1", True),
            ("run_S10_L001", "S1", False),
            ("C1_S3", "C1_", True),          # a non-alphanumeric edge bounds itself
            ("XC1_S3", "C1_", False),
        ]
        for name, prefix, expected in cases:
            self.assertEqual(fi.prefix_is_token(name, prefix), expected, (name, prefix))


class ResolveTest(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.root = Path(os.path.realpath(self._tmp.name))
        self.fastq_dir = self.root / "fastq"
        self.fastq_dir.mkdir()

    def cfg(self, *libraries, fastq_dir=None):
        return {
            "paths": {"fastq_dir": str(fastq_dir or self.fastq_dir)},
            "libraries": list(libraries),
        }

    def populate_lanes(self):
        """Names with unpadded lane numbers, sub-directories and mixed case."""
        names = [
            "CSMC1_S1_L10_R1_001.fastq.gz",
            "CSMC1_S1_L2_R1_001.fastq.gz",
            "CSMC1_S1_L1_R1_001.fastq.gz",
            "extra/CSMC1_S1_L4_R1_001.fastq.gz",
            "Run2/CSMC1_S1_L3_R1_001.fastq.gz",
            "alpha_CSMC1_S1_L1_R1_001.fastq.gz",
            "Zeta_CSMC1_S1_L1_R1_001.fastq.gz",
        ]
        for name in names:
            directory, _slash, file_name = name.rpartition("/")
            touch_pair(self.fastq_dir / directory, file_name)
        # Files that must never be picked up.
        (self.fastq_dir / "._CSMC1_S1_L1_R1_001.fastq.gz").touch()
        (self.fastq_dir / "CSMC1_S1_L1_I1_001.fastq.gz").touch()
        (self.fastq_dir / "CSMC1_S1_L1_R1_001.fastq.gz.md5").touch()
        touch_pair(self.fastq_dir, "CSMT2_S8_L1_R1_001.fastq.gz")

    def relative(self, pairs):
        return [os.path.relpath(pair.r1, self.fastq_dir) for pair in pairs]

    def test_gex_order_is_gnu_version_order_of_the_full_paths(self):
        self.populate_lanes()
        cfg = self.cfg({"sublibrary_name": "C1", "gex_prefix": "CSMC1"})
        pairs = fi.resolve_fastq_pairs(cfg, "C1", "gex")
        self.assertEqual(
            self.relative(pairs),
            [
                "CSMC1_S1_L1_R1_001.fastq.gz",
                "CSMC1_S1_L2_R1_001.fastq.gz",
                "CSMC1_S1_L10_R1_001.fastq.gz",
                os.path.join("Run2", "CSMC1_S1_L3_R1_001.fastq.gz"),
                "Zeta_CSMC1_S1_L1_R1_001.fastq.gz",
                "alpha_CSMC1_S1_L1_R1_001.fastq.gz",
                os.path.join("extra", "CSMC1_S1_L4_R1_001.fastq.gz"),
            ],
        )
        self.assertEqual([pair.lane_index for pair in pairs], list(range(7)))
        for pair in pairs:
            self.assertTrue(os.path.isabs(pair.r1) and os.path.isabs(pair.r2))
            self.assertEqual(pair.r2, pair.r1.replace("_R1_", "_R2_"))
            self.assertTrue(os.path.isfile(pair.r2))
        self.assertEqual(pairs[0], fi.FastqPair(pairs[0].r1, pairs[0].r2, 0))
        self.assertEqual(fi.fastq_ordering(cfg, "C1", "gex"), fi.ORDERING_GEX)

    def test_grna_order_is_lexicographic_and_not_recursive(self):
        self.populate_lanes()
        cfg = self.cfg({"sublibrary_name": "C1", "grna_prefix": "CSMC1"})
        pairs = fi.resolve_fastq_pairs(cfg, "C1", "grna")
        self.assertEqual(
            self.relative(pairs),
            [
                "CSMC1_S1_L10_R1_001.fastq.gz",
                "CSMC1_S1_L1_R1_001.fastq.gz",
                "CSMC1_S1_L2_R1_001.fastq.gz",
                "Zeta_CSMC1_S1_L1_R1_001.fastq.gz",
                "alpha_CSMC1_S1_L1_R1_001.fastq.gz",
            ],
        )
        self.assertEqual([pair.lane_index for pair in pairs], list(range(5)))
        self.assertEqual(fi.fastq_ordering(cfg, "C1", "grna"), fi.ORDERING_GRNA)

    def test_name_patterns_of_the_two_arms(self):
        """GEX accepts any name ending in fastq.gz, gRNA needs the .fastq.gz extension."""
        touch_pair(self.fastq_dir, "LIB_S1_R1_001.fastq.gz")
        touch_pair(self.fastq_dir, "LIB_S2_R1_001_fastq.gz")
        cfg = self.cfg({"sublibrary_name": "L", "gex_prefix": "LIB", "grna_prefix": "LIB"})
        self.assertEqual(
            self.relative(fi.resolve_fastq_pairs(cfg, "L", "gex")),
            ["LIB_S1_R1_001.fastq.gz", "LIB_S2_R1_001_fastq.gz"],
        )
        self.assertEqual(
            self.relative(fi.resolve_fastq_pairs(cfg, "L", "grna")), ["LIB_S1_R1_001.fastq.gz"]
        )

    def test_pilot_style_names(self):
        for stem in ("CSMC1_S1", "CSMC2_S2", "CSMS12_C1_S3", "CSMS12_C2_S4"):
            touch_pair(self.fastq_dir, f"23JVL2LT4_5_0470676785_{stem}_L005_R1_001.fastq.gz")
        cfg = self.cfg(
            {"sublibrary_name": "C1", "gex_prefix": "CSMC1", "grna_prefix": "CSMS12_C1"},
            {"sublibrary_name": "C2", "gex_prefix": "CSMC2", "grna_prefix": "CSMS12_C2"},
        )
        resolved = fi.check_fastq_inputs(cfg)
        self.assertEqual(
            {key: [os.path.basename(pair.r1) for pair in pairs] for key, pairs in resolved.items()},
            {
                ("C1", "gex"): ["23JVL2LT4_5_0470676785_CSMC1_S1_L005_R1_001.fastq.gz"],
                ("C1", "grna"): ["23JVL2LT4_5_0470676785_CSMS12_C1_S3_L005_R1_001.fastq.gz"],
                ("C2", "gex"): ["23JVL2LT4_5_0470676785_CSMC2_S2_L005_R1_001.fastq.gz"],
                ("C2", "grna"): ["23JVL2LT4_5_0470676785_CSMS12_C2_S4_L005_R1_001.fastq.gz"],
            },
        )

    def test_prefix_inside_a_longer_name_is_an_error(self):
        touch_pair(self.fastq_dir, "run_S1_L001_R1_001.fastq.gz")
        touch_pair(self.fastq_dir, "run_S10_L001_R1_001.fastq.gz")
        cfg = self.cfg(
            {"sublibrary_name": "one", "gex_prefix": "S1", "grna_prefix": "S1"},
            {"sublibrary_name": "ten", "gex_prefix": "S10", "grna_prefix": "S10"},
        )
        for arm in ("gex", "grna"):
            with self.assertRaises(fi.FastqInputError) as caught:
                fi.resolve_fastq_pairs(cfg, "one", arm)
            message = str(caught.exception)
            self.assertIn("ambiguous", message)
            self.assertIn("run_S10_L001_R1_001.fastq.gz", message)
            self.assertIn(f"libraries[].{arm}_fastqs", message)
            self.assertEqual(
                self.relative(fi.resolve_fastq_pairs(cfg, "ten", arm)),
                ["run_S10_L001_R1_001.fastq.gz"],
            )
        # Without the longer name the same prefix is fine.
        for name in ("run_S10_L001_R1_001.fastq.gz", "run_S10_L001_R2_001.fastq.gz"):
            (self.fastq_dir / name).unlink()
        self.assertEqual(
            self.relative(fi.resolve_fastq_pairs(cfg, "one", "gex")), ["run_S1_L001_R1_001.fastq.gz"]
        )

    def test_explicit_lists_resolve_the_ambiguity_and_keep_their_order(self):
        touch_pair(self.fastq_dir, "run_S1_L001_R1_001.fastq.gz")
        touch_pair(self.fastq_dir, "run_S1_L002_R1_001.fastq.gz")
        touch_pair(self.fastq_dir, "run_S10_L001_R1_001.fastq.gz")
        config_path = str(self.root / "config.yaml")
        cfg = {
            "paths": {"fastq_dir": "fastq"},
            "libraries": [
                {
                    "sublibrary_name": "one",
                    "gex_prefix": "S1",
                    "gex_fastqs": [
                        {"r1": "fastq/run_S1_L002_R1_001.fastq.gz", "r2": "fastq/run_S1_L002_R2_001.fastq.gz"},
                        {
                            "r1": str(self.fastq_dir / "run_S1_L001_R1_001.fastq.gz"),
                            "r2": str(self.fastq_dir / "run_S1_L001_R2_001.fastq.gz"),
                        },
                    ],
                },
                {"sublibrary_name": "ten", "gex_prefix": "S10"},
            ],
        }
        pairs = fi.resolve_fastq_pairs(cfg, "one", "gex", config_path=config_path)
        self.assertEqual(
            pairs,
            [
                fi.FastqPair(
                    str(self.fastq_dir / "run_S1_L002_R1_001.fastq.gz"),
                    str(self.fastq_dir / "run_S1_L002_R2_001.fastq.gz"),
                    0,
                ),
                fi.FastqPair(
                    str(self.fastq_dir / "run_S1_L001_R1_001.fastq.gz"),
                    str(self.fastq_dir / "run_S1_L001_R2_001.fastq.gz"),
                    1,
                ),
            ],
        )
        self.assertEqual(fi.fastq_ordering(cfg, "one", "gex"), fi.ORDERING_EXPLICIT)
        # A relative paths.fastq_dir is taken relative to the config file too.
        self.assertEqual(
            self.relative(fi.resolve_fastq_pairs(cfg, "ten", "gex", config_path=config_path)),
            ["run_S10_L001_R1_001.fastq.gz"],
        )
        resolved = fi.check_fastq_inputs(cfg, config_path=config_path)
        self.assertEqual(sorted(resolved), [("one", "gex"), ("ten", "gex")])

    def test_explicit_list_errors(self):
        r1 = touch_pair(self.fastq_dir, "a_R1_001.fastq.gz")
        r2 = r1.replace("_R1_", "_R2_")
        for value, expected in (
            ([], "non-empty list"),
            ("a_R1_001.fastq.gz", "non-empty list"),
            ([{"r1": r1}], "exactly the keys r1 and r2"),
            ([{"r1": r1, "r2": r2, "i1": r2}], "exactly the keys r1 and r2"),
            ([[r1, r2]], "exactly the keys r1 and r2"),
            ([{"r1": r1, "r2": str(self.fastq_dir / "absent.fastq.gz")}], "does not exist"),
            ([{"r1": r1, "r2": r1}], "more than once"),
            ([{"r1": r1, "r2": r2}, {"r1": r1, "r2": r2}], "more than once"),
        ):
            cfg = self.cfg({"sublibrary_name": "A", "grna_fastqs": value})
            with self.assertRaises(fi.FastqInputError, msg=value) as caught:
                fi.resolve_fastq_pairs(cfg, "A", "grna")
            self.assertIn(expected, str(caught.exception))
            self.assertIn("libraries[].grna_fastqs", str(caught.exception))

    def test_resolution_errors(self):
        touch_pair(self.fastq_dir, "LIB_S1_R1_001.fastq.gz")
        (self.fastq_dir / "SOLO_S1_R1_001.fastq.gz").touch()
        touch_pair(self.fastq_dir, "TWICE_R1_x_R1_001.fastq.gz")
        libraries = [
            {"sublibrary_name": "ok", "gex_prefix": "LIB"},
            {"sublibrary_name": "solo", "gex_prefix": "SOLO"},
            {"sublibrary_name": "twice", "gex_prefix": "TWICE"},
            {"sublibrary_name": "none", "gex_prefix": "ABSENT"},
            # DESIGN 18.5 item 4: a leading/trailing "*" is stripped; one inside stays an error.
            {"sublibrary_name": "glob", "gex_prefix": "L*B"},
            {"sublibrary_name": "slash", "gex_prefix": "fastq/LIB"},
            {"sublibrary_name": "empty", "gex_prefix": ""},
            {"sublibrary_name": "noarm"},
        ]
        cfg = self.cfg(*libraries)
        for library, arm, expected in (
            ("solo", "gex", "does not exist"),
            ("twice", "gex", "'_R1_' 2 times"),
            ("none", "gex", "no R1 FASTQ matching *ABSENT*_R1_*fastq.gz"),
            ("none", "grna", "libraries[].grna_prefix"),
            ("glob", "gex", "wildcard"),
            ("slash", "gex", "wildcard, slash"),
            ("empty", "gex", "libraries[].gex_prefix"),
            ("noarm", "gex", "libraries[].gex_prefix"),
            ("unknown", "gex", "not listed"),
            ("ok", "rna", "arm must be one of"),
        ):
            with self.assertRaises(fi.FastqInputError, msg=(library, arm)) as caught:
                fi.resolve_fastq_pairs(cfg, library, arm)
            self.assertIn(expected, str(caught.exception), (library, arm))
        self.assertEqual(len(fi.resolve_fastq_pairs(cfg, "ok", "gex")), 1)

        with self.assertRaises(fi.FastqInputError) as caught:
            fi.resolve_fastq_pairs({"libraries": libraries}, "ok", "gex")
        self.assertIn("paths.fastq_dir", str(caught.exception))
        with self.assertRaises(fi.FastqInputError) as caught:
            fi.resolve_fastq_pairs(self.cfg(*libraries, fastq_dir=self.root / "nowhere"), "ok", "gex")
        self.assertIn("not an existing directory", str(caught.exception))
        with self.assertRaises(fi.FastqInputError):
            fi.resolve_fastq_pairs({"paths": {"fastq_dir": str(self.fastq_dir)}, "libraries": []}, "ok", "gex")
        with self.assertRaises(fi.FastqInputError):
            fi.resolve_fastq_pairs(self.cfg({"gex_prefix": "LIB"}), "ok", "gex")
        doubled = self.cfg(libraries[0], dict(libraries[0]))
        with self.assertRaises(fi.FastqInputError) as caught:
            fi.resolve_fastq_pairs(doubled, "ok", "gex")
        self.assertIn("2 times", str(caught.exception))

    def test_paths_block_that_is_not_a_mapping_is_a_config_error(self):
        touch_pair(self.fastq_dir, "LIB_S1_R1_001.fastq.gz")
        libraries = [{"sublibrary_name": "ok", "gex_prefix": "LIB"}]
        for paths in ("fastq", 5, True, ["fastq"]):
            with self.subTest(paths=paths):
                with self.assertRaises(fi.FastqInputError) as caught:
                    fi.resolve_fastq_pairs({"paths": paths, "libraries": libraries}, "ok", "gex")
                self.assertIn("'paths' must be a mapping", str(caught.exception))

    def test_config_load_checks(self):
        touch_pair(self.fastq_dir, "GEXA_S1_R1_001.fastq.gz")
        touch_pair(self.fastq_dir, "GEXB_S2_R1_001.fastq.gz")
        touch_pair(self.fastq_dir, "GUIDEA_S3_R1_001.fastq.gz")
        touch_pair(self.fastq_dir, "GUIDEB_S4_R1_001.fastq.gz")
        a = {"sublibrary_name": "A", "gex_prefix": "GEXA", "grna_prefix": "GUIDEA"}
        b = {"sublibrary_name": "B", "gex_prefix": "GEXB", "grna_prefix": "GUIDEB"}
        resolved = fi.check_fastq_inputs(self.cfg(a, b))
        self.assertEqual(sorted(resolved), [("A", "gex"), ("A", "grna"), ("B", "gex"), ("B", "grna")])
        self.assertEqual(resolved[("B", "grna")], fi.resolve_fastq_pairs(self.cfg(a, b), "B", "grna"))
        # A library without one arm is checked for the arm it has.
        self.assertEqual(sorted(fi.check_fastq_inputs(self.cfg({"sublibrary_name": "A", "gex_prefix": "GEXA"}))), [("A", "gex")])

        for libraries, expected in (
            ((a, {**b, "sublibrary_name": "A"}), "libraries[].sublibrary_name must be unique"),
            ((a, {**b, "gex_prefix": "GEXA"}), "libraries[].gex_prefix must be unique"),
            ((a, {**b, "grna_prefix": "GUIDEA"}), "libraries[].grna_prefix must be unique"),
            # The same files claimed by both arms of one library.
            (({**a, "grna_prefix": "GEXA"}, b), "used twice"),
            # The GEX prefix of one library given as the gRNA prefix of another.
            ((a, {**b, "grna_prefix": "GEXA"}), "used twice"),
            # An explicit list naming a file that discovery gives to another library.
            (
                (
                    a,
                    {
                        "sublibrary_name": "B",
                        "gex_fastqs": [
                            {
                                "r1": str(self.fastq_dir / "GEXB_S2_R1_001.fastq.gz"),
                                "r2": str(self.fastq_dir / "GEXA_S1_R2_001.fastq.gz"),
                            }
                        ],
                    },
                ),
                "used twice",
            ),
        ):
            with self.assertRaises(fi.FastqInputError, msg=expected) as caught:
                fi.check_fastq_inputs(self.cfg(*libraries))
            self.assertIn(expected, str(caught.exception))

    def test_one_file_under_two_names_is_caught(self):
        r1 = touch_pair(self.fastq_dir, "GEXA_S1_R1_001.fastq.gz")
        r2 = r1.replace("_R1_", "_R2_")
        os.symlink(r1, self.fastq_dir / "COPY_S9_R1_001.fastq.gz")
        os.symlink(r2, self.fastq_dir / "COPY_S9_R2_001.fastq.gz")
        cfg = self.cfg(
            {"sublibrary_name": "A", "gex_prefix": "GEXA"},
            {"sublibrary_name": "B", "gex_prefix": "COPY"},
        )
        self.assertEqual(len(fi.resolve_fastq_pairs(cfg, "B", "gex")), 1)
        with self.assertRaises(fi.FastqInputError) as caught:
            fi.check_fastq_inputs(cfg)
        self.assertIn("used twice", str(caught.exception))


class PrefixStarTest(unittest.TestCase):
    """DESIGN 18.5 item 4: leading and trailing '*' of gex_prefix / grna_prefix are
    stripped for discovery with one notice line; any other wildcard, whitespace or
    '/' is an error naming the key; identities keep the value as written."""

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.fastq_dir = Path(os.path.realpath(self._tmp.name)) / "fastq"
        touch_pair(self.fastq_dir, "run_X_GEX_1_S1_L001_R1_001.fastq.gz")
        touch_pair(self.fastq_dir, "run_X_gRNA_1_S2_L001_R1_001.fastq.gz")
        fi._PREFIX_NOTICES.clear()

    def cfg(self, gex, grna="_gRNA_1_"):
        return {"paths": {"fastq_dir": str(self.fastq_dir)},
                "libraries": [{"sublibrary_name": "sub1", "gex_prefix": gex, "grna_prefix": grna}]}

    def resolve(self, cfg, arm="gex"):
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            pairs = fi.resolve_fastq_pairs(cfg, "sub1", arm)
        return pairs, err.getvalue()

    def test_leading_trailing_and_both_stars_resolve_as_the_literal_prefix(self):
        plain, quiet = self.resolve(self.cfg("_GEX_1_"))
        self.assertEqual(quiet, "")
        for value in ("*_GEX_1_", "_GEX_1_*", "*_GEX_1_*", "**_GEX_1_**"):
            with self.subTest(value=value):
                fi._PREFIX_NOTICES.clear()
                cfg = self.cfg(value)
                written = copy.deepcopy(cfg)
                pairs, err = self.resolve(cfg)
                self.assertEqual(pairs, plain)
                self.assertEqual(len(err.strip().splitlines()), 1, err)
                self.assertIn("NOTICE", err)
                self.assertIn("libraries[].gex_prefix", err)
                self.assertIn(repr(value), err)
                # The config value is never rewritten.
                self.assertEqual(cfg, written)
                # One notice per value, not one per call.
                _, again = self.resolve(cfg)
                self.assertEqual(again, "")
        grna, err = self.resolve(self.cfg("_GEX_1_", "*_gRNA_1_*"), arm="grna")
        self.assertEqual([os.path.basename(p.r1) for p in grna],
                         ["run_X_gRNA_1_S2_L001_R1_001.fastq.gz"])
        self.assertIn("libraries[].grna_prefix", err)
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            self.assertEqual(sorted(fi.check_fastq_inputs(self.cfg("*_GEX_1_", "*_gRNA_1_"))),
                             [("sub1", "gex"), ("sub1", "grna")])

    def test_other_wildcards_whitespace_and_slash_are_errors_naming_the_key(self):
        for value in ("_GEX*_1_", "_GEX_?_", "_GEX_1_ ", " _GEX_1_", "_GEX 1_", "fastq/_GEX_1_",
                      "*_GEX[1]_", "*", "**"):
            with self.subTest(value=value):
                with self.assertRaises(fi.FastqInputError) as caught:
                    self.resolve(self.cfg(value))
                self.assertIn("libraries[].gex_prefix", str(caught.exception))
                self.assertIn(repr(value), str(caught.exception))

    def test_identities_keep_the_value_as_written(self):
        from scripts import relaxed_structure
        reference = self.fastq_dir.parent / "reference.csv"
        reference.write_text("grna_name,sequence\ng1,ACGT\n")
        starred, plain = self.cfg("*_GEX_1_"), self.cfg("_GEX_1_")
        for cfg in (starred, plain):
            cfg["paths"]["grna_reference"] = str(reference)
        with contextlib.redirect_stderr(io.StringIO()):
            pairs_starred, _ = self.resolve(starred)
        pairs_plain, _ = self.resolve(plain)
        ordering = fi.fastq_ordering(starred, "sub1", "gex")
        # Same files, so the same input identity ...
        self.assertEqual(fi.input_identity("sub1", pairs_starred, ordering=ordering),
                         fi.input_identity("sub1", pairs_plain, ordering=ordering))
        # ... but an identity over libraries[] sees the value as written, so an old
        # directory is rebuilt only with its unmodified config.
        self.assertEqual(starred["libraries"][0]["gex_prefix"], "*_GEX_1_")
        self.assertNotEqual(relaxed_structure.assignment_identity(starred),
                            relaxed_structure.assignment_identity(plain))


class GexOnlyLibraryTest(unittest.TestCase):
    """DESIGN 18.5 item 5: a GEX-only sublibrary that still names a grna_prefix stays a
    stop (early detection of a wrong prefix); the message says to drop grna_prefix."""

    def test_named_guide_arm_without_fastqs_is_a_stop_naming_the_remedy(self):
        with tempfile.TemporaryDirectory() as tmp:
            fastq_dir = Path(os.path.realpath(tmp))
            touch_pair(fastq_dir, "run_X_GEX_7_S7_L001_R1_001.fastq.gz")
            entry = {"sublibrary_name": "sub7", "gex_prefix": "_GEX_7_", "grna_prefix": "_gRNA_7_"}
            cfg = {"paths": {"fastq_dir": str(fastq_dir)}, "libraries": [entry]}
            with self.assertRaises(fi.FastqInputError) as caught:
                fi.check_fastq_inputs(cfg)
            self.assertIn("for a GEX-only sublibrary (no guide library), drop "
                          "libraries[].grna_prefix", str(caught.exception))
            # The GEX arm's own message does not mention it.
            with self.assertRaises(fi.FastqInputError) as caught:
                fi.resolve_fastq_pairs({**cfg, "libraries": [{**entry, "gex_prefix": "_ABSENT_"}]},
                                       "sub7", "gex")
            self.assertNotIn("GEX-only", str(caught.exception))
            del entry["grna_prefix"]
            self.assertEqual(sorted(fi.check_fastq_inputs(cfg)), [("sub7", "gex")])


class InputIdentityTest(unittest.TestCase):
    def test_same_payload_as_the_step1a_identity_writer(self):
        from scripts import write_fastq_input_identity as legacy

        with tempfile.TemporaryDirectory() as tmp:
            fastq_dir = Path(tmp) / "fastq"
            r1a = write_fastq(fastq_dir / "LIB_S1_L1_R1_001.fastq.gz", [("r", "ACGT")])
            write_fastq(fastq_dir / "LIB_S1_L1_R2_001.fastq.gz", [("r", "ACGTAC")])
            write_fastq(fastq_dir / "LIB_S1_L2_R1_001.fastq.gz", [("r", "AC")])
            write_fastq(fastq_dir / "LIB_S1_L2_R2_001.fastq.gz", [("r", "A")])
            cfg = {
                "paths": {"fastq_dir": str(fastq_dir)},
                "libraries": [{"sublibrary_name": "LIB", "gex_prefix": "LIB"}],
            }
            pairs = fi.resolve_fastq_pairs(cfg, "LIB", "gex")
            identity = fi.input_identity("LIB", pairs, ordering=fi.fastq_ordering(cfg, "LIB", "gex"))
            expected = legacy.build_payload(
                "LIB", [Path(pair.r1) for pair in pairs], [Path(pair.r2) for pair in pairs]
            )
            self.assertEqual(identity, expected)
            self.assertEqual(identity["pair_count"], 2)
            self.assertEqual(identity["pairs"][0]["r1"]["path"], os.path.realpath(r1a))
            self.assertEqual(identity["pairs"][0]["r1"]["size_bytes"], os.path.getsize(r1a))
            self.assertEqual(
                fi.file_identity(r1a),
                {
                    "path": os.path.realpath(r1a),
                    "size_bytes": os.path.getsize(r1a),
                    "mtime_ns": os.stat(r1a).st_mtime_ns,
                },
            )

            digest = identity["ordered_identity_sha256"]
            swapped = [pairs[1], pairs[0]]
            self.assertNotEqual(
                fi.input_identity("LIB", swapped, ordering=fi.ORDERING_GEX)["ordered_identity_sha256"], digest
            )
            status = os.stat(r1a)
            os.utime(r1a, ns=(status.st_atime_ns, status.st_mtime_ns + 1_000_000_000))
            self.assertNotEqual(
                fi.input_identity("LIB", pairs, ordering=fi.ORDERING_GEX)["ordered_identity_sha256"], digest
            )
            with self.assertRaises(fi.FastqInputError):
                fi.input_identity("LIB", [], ordering=fi.ORDERING_GEX)
            with self.assertRaises(fi.FastqInputError):
                fi.file_identity(str(fastq_dir / "absent.fastq.gz"))


RECORDS = [
    ("M1:1:FC:1:1:1:1 1:N:0:ACGT", "ACGTACGTAC", "IIIIIIIII#"),
    ("M1:1:FC:1:1:2:1 1:N:0:ACGT", "", ""),
    ("M1:1:FC:1:1:3:1 1:N:0:ACGT", "NNNN", "!!!!"),
]


class StreamTest(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)

    def without_programs(self, *hidden):
        """Hide decompressor programs from `shutil.which` for one test."""
        original = fi.shutil.which

        def which(program, *arguments, **keywords):
            return None if program in hidden else original(program, *arguments, **keywords)

        fi.shutil.which = which
        self.addCleanup(setattr, fi.shutil, "which", original)

    def test_records_as_text_and_bytes(self):
        expected = [(f"@{name}", sequence, quality) for name, sequence, quality in RECORDS]
        for plain in (False, True):
            path = write_fastq(self.tmp / f"reads_{plain}.fastq.gz", RECORDS, plain=plain)
            self.assertEqual(list(fi.open_fastq_records(path)), expected)
            self.assertEqual(
                list(fi.open_fastq_records(path, binary=True)),
                [tuple(field.encode() for field in record) for record in expected],
            )

    def test_every_decompressor_gives_the_same_records(self):
        path = write_fastq(self.tmp / "reads.fastq.gz", RECORDS * 50)
        expected = list(fi.open_fastq_records(path))
        self.assertEqual(len(expected), 150)
        if shutil.which("gzip"):
            self.without_programs("pigz")
            self.assertEqual(os.path.basename(fi.decompressor_command(path)[0]), "gzip")
            self.assertEqual(fi.decompressor_command(path)[1:], ["-dc", os.path.abspath(path)])
            self.assertEqual(list(fi.open_fastq_records(path)), expected)
        self.without_programs("pigz", "gzip")
        self.assertIsNone(fi.decompressor_command(path))
        self.assertEqual(list(fi.open_fastq_records(path)), expected)

    def test_pigz_is_preferred(self):
        original = fi.shutil.which
        fi.shutil.which = lambda program, *a, **k: f"/opt/tools/{program}"
        self.addCleanup(setattr, fi.shutil, "which", original)
        self.assertEqual(
            fi.decompressor_command("/data/x.fastq.gz"), ["/opt/tools/pigz", "-dc", "/data/x.fastq.gz"]
        )

    def corrupt_checksum(self, name="bad_crc.fastq.gz"):
        """A gzip file whose data decompress completely but whose CRC is wrong."""
        path = write_fastq(self.tmp / name, RECORDS * 20)
        data = bytearray(Path(path).read_bytes())
        data[-8] ^= 0xFF
        Path(path).write_bytes(bytes(data))
        return path

    def test_decompressor_exit_status_is_checked(self):
        path = self.corrupt_checksum()
        if fi.decompressor_command(path) is None:
            self.skipTest("neither pigz nor gzip is installed")
        with self.assertRaises(fi.FastqInputError) as caught:
            list(fi.open_fastq_records(path))
        self.assertIn("exited with status", str(caught.exception))
        self.assertIn(path, str(caught.exception))
        with self.assertRaises(fi.FastqInputError):
            with fi.FastqStream(path) as stream:
                stream.raw.read()

    def test_python_gzip_fallback_reports_corruption(self):
        path = self.corrupt_checksum()
        self.without_programs("pigz", "gzip")
        with self.assertRaises(fi.FastqInputError) as caught:
            list(fi.open_fastq_records(path))
        self.assertIn("truncated or corrupt", str(caught.exception))

    def test_truncated_gzip_is_an_error(self):
        path = write_fastq(
            self.tmp / "cut.fastq.gz",
            [(f"read{index}", "ACGT" * 20, "IIII" * 20) for index in range(2000)],
        )
        data = Path(path).read_bytes()
        Path(path).write_bytes(data[: len(data) // 2])
        with self.assertRaises(fi.FastqInputError):
            list(fi.open_fastq_records(path))
        self.without_programs("pigz", "gzip")
        with self.assertRaises(fi.FastqInputError):
            list(fi.open_fastq_records(path))

    def test_stopping_early_is_not_an_error(self):
        path = write_fastq(
            self.tmp / "long.fastq.gz",
            [(f"read{index}", "ACGT" * 25) for index in range(50_000)],
        )
        records = fi.open_fastq_records(path)
        self.assertEqual(next(records)[0], "@read0")
        self.assertEqual(next(records)[0], "@read1")
        records.close()
        with fi.FastqStream(path) as stream:
            self.assertEqual(stream.raw.readline(), b"@read0\n")
        # Even a corrupt tail is not reported when the reader never gets there.
        bad = self.corrupt_checksum()
        records = fi.open_fastq_records(bad)
        next(records)
        records.close()

    def test_malformed_records(self):
        cases = {
            "no_at": "read1\nACGT\n+\nIIII\n",
            "no_plus": "@read1\nACGT\n-\nIIII\n",
            "length": "@read1\nACGT\n+\nIII\n",
            "cut_after_plus": "@read0\nAC\n+\nII\n@read1\nACGT\n+\n",
            "cut_after_sequence": "@read1\nACGT\n",
            "trailing_blank_line": "@read1\nACGT\n+\nIIII\n\n",
        }
        for name, text in cases.items():
            path = self.tmp / f"{name}.fastq"
            path.write_text(text)
            with self.assertRaises(fi.FastqInputError, msg=name) as caught:
                list(fi.open_fastq_records(str(path)))
            self.assertIn(str(path), str(caught.exception))
        # A final line without a newline is complete; Windows line ends are stripped.
        path = self.tmp / "ok.fastq"
        path.write_bytes(b"@read0\r\nAC\r\n+\r\nII\r\n@read1\nACGT\n+read1\nIIII")
        self.assertEqual(
            list(fi.open_fastq_records(str(path))),
            [("@read0", "AC", "II"), ("@read1", "ACGT", "IIII")],
        )

    def test_missing_file(self):
        records = fi.open_fastq_records(str(self.tmp / "absent.fastq.gz"))
        with self.assertRaises(fi.FastqInputError) as caught:
            next(records)
        self.assertIn("absent.fastq.gz", str(caught.exception))


class PairedReaderTest(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        self.tmp = Path(self._tmp.name)

    def pair(self, n1, n2, *, tag=""):
        r1 = write_fastq(
            self.tmp / f"x{tag}_R1_001.fastq.gz",
            [(f"read{index} 1:N:0:AC", "ACGT" * 10) for index in range(n1)],
        )
        r2 = write_fastq(
            self.tmp / f"x{tag}_R2_001.fastq.gz",
            [(f"read{index} 2:N:0:AC", "TTGCA" * 10) for index in range(n2)],
        )
        return r1, r2

    def test_matching_pair(self):
        r1, r2 = self.pair(25, 25)
        records = list(fi.open_fastq_pair_records(r1, r2))
        self.assertEqual(len(records), 25)
        self.assertEqual(
            records[3],
            ("@read3 1:N:0:AC", "ACGT" * 10, "I" * 40, "@read3 2:N:0:AC", "TTGCA" * 10, "I" * 50),
        )
        binary = list(fi.open_fastq_pair_records(r1, r2, binary=True))
        self.assertEqual(binary[3], tuple(field.encode() for field in records[3]))
        self.assertEqual(list(fi.open_fastq_pair_records(*self.pair(0, 0, tag="empty"))), [])

    def test_files_of_different_length(self):
        for n1, n2, shorter in ((10, 9, "R2"), (9, 10, "R1"), (0, 3, "R1"), (3, 0, "R2")):
            r1, r2 = self.pair(n1, n2, tag=f"{n1}_{n2}")
            reader = fi.open_fastq_pair_records(r1, r2)
            seen = 0
            with self.assertRaises(fi.FastqInputError, msg=(n1, n2)) as caught:
                for _record in reader:
                    seen += 1
            message = str(caught.exception)
            self.assertEqual(seen, min(n1, n2))
            self.assertIn("differ in length", message)
            ended = r1 if shorter == "R1" else r2
            self.assertIn(f"{ended} ends after {min(n1, n2)} records", message)

    def test_header_pairing_is_checked_on_first_and_last_record(self):
        def write(tag, names1, names2):
            r1 = write_fastq(self.tmp / f"{tag}_R1.fastq.gz", [(name, "ACGT") for name in names1])
            r2 = write_fastq(self.tmp / f"{tag}_R2.fastq.gz", [(name, "ACGT") for name in names2])
            return r1, r2

        names = [f"read{index}" for index in range(6)]
        first = write("first", names, ["other"] + names[1:])
        with self.assertRaises(fi.FastqInputError) as caught:
            list(fi.open_fastq_pair_records(*first))
        self.assertIn("record 0", str(caught.exception))
        last = write("last", names, names[:-1] + ["other"])
        with self.assertRaises(fi.FastqInputError) as caught:
            list(fi.open_fastq_pair_records(*last))
        self.assertIn("record 5", str(caught.exception))
        slash = write("slash", [f"{name}/1" for name in names], [f"{name}/2" for name in names])
        self.assertEqual(len(list(fi.open_fastq_pair_records(*slash))), 6)
        single = write("single", ["a"], ["b"])
        with self.assertRaises(fi.FastqInputError):
            list(fi.open_fastq_pair_records(*single))

    def test_read_names(self):
        self.assertEqual(fi.read_name("@M1:1:FC:1:1:7:9 1:N:0:ACGT"), "M1:1:FC:1:1:7:9")
        self.assertEqual(fi.read_name("@read7/1"), "read7")
        self.assertEqual(fi.read_name("@read7/2\textra"), "read7")
        self.assertEqual(fi.read_name(b"@read7/2 x"), b"read7")
        self.assertEqual(fi.read_name("@"), "")
        self.assertTrue(fi.headers_match("@r 1:N:0:AC", "@r 2:N:0:AC"))
        self.assertTrue(fi.headers_match(b"@r/1", b"@r/2"))
        self.assertFalse(fi.headers_match("@r1 1:N:0:AC", "@r2 2:N:0:AC"))

    def test_stopping_early_is_not_an_error(self):
        r1, r2 = self.pair(5000, 4000, tag="early")
        reader = fi.open_fastq_pair_records(r1, r2)
        for _ in range(10):
            next(reader)
        reader.close()


if __name__ == "__main__":
    unittest.main()
