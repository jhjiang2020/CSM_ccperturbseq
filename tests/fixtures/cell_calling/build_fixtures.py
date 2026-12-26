"""Freeze the cell-calling oracle of the pilot sublibraries as small fixtures.

Implements the fixture half of `.agents/dev/native_gex_v3/DESIGN.md` section
11.4. For every library of the pipeline config it reads three files that the
pre-v3 pipeline wrote under `<output_dir>/gex_<sublibrary_name>/<sample_name>/report/`:

* `tscp_counts.csv`       transcripts per barcode (every barcode with >= 1);
* `tscp_cutoff_calc.csv`  the recipe and the result of the cell call;
* `sample_all_stats.csv`  for `number_of_cells` only.

and writes, under `tests/fixtures/cell_calling/<sublibrary_name>/`:

* `tscp_count_multiset.csv.gz`  a `count,multiplicity` table, descending by
  count. A rank curve depends only on the multiset of counts, so this is
  lossless for cell calling and a few kilobytes instead of megabytes;
* `parse_cutoff.json`           every row of `tscp_cutoff_calc.csv` as written
  (strings, file order), the cell count, and SHA-256 of the three sources.

Outputs are byte-reproducible (gzip mtime 0, sorted keys where order carries no
meaning). The script opens data files: on the cluster run it through `qrsh`,
never on a login host.

    python tests/fixtures/cell_calling/build_fixtures.py [--config config.yaml]
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path

import yaml

FIXTURE_DIR = Path(__file__).resolve().parent
REPOSITORY = FIXTURE_DIR.parents[2]
STAT_ROWS = ("number_of_cells", "cell_tscp_cutoff", "sample_well_count")


def output_root(config: dict) -> Path:
    """`paths.output_dir`, re-rooted onto this checkout when the tree is mounted elsewhere."""
    configured = Path(config["paths"]["output_dir"])
    if configured.is_dir():
        return configured
    project = Path(config["paths"]["project_dir"])
    try:
        return REPOSITORY / configured.relative_to(project)
    except ValueError:
        raise SystemExit(
            f"paths.output_dir {configured} does not exist and is not under "
            f"paths.project_dir {project}; run this where the pipeline output is mounted"
        ) from None


def read_statistics(path: Path) -> dict[str, str]:
    """A two-column `statistic,value` table as an ordered mapping of strings."""
    with path.open(newline="") as handle:
        rows = list(csv.reader(handle))
    if rows[0] != ["statistic", "value"]:
        raise SystemExit(f"{path}: expected header statistic,value, found {rows[0]}")
    return {name: value for name, value in rows[1:]}


def count_multiset(path: Path) -> collections.Counter:
    counts: collections.Counter = collections.Counter()
    with path.open(newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        if header != ["bc_wells", "count"]:
            raise SystemExit(f"{path}: expected header bc_wells,count, found {header}")
        for _, count in reader:
            counts[int(count)] += 1
    return counts


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build(config_path: Path) -> None:
    config = yaml.safe_load(config_path.read_text())
    root = output_root(config)
    for library in config["libraries"]:
        name, sample = library["sublibrary_name"], library["sample_name"]
        relative = Path(f"gex_{name}") / sample / "report"
        report = root / relative
        sources = {item: report / item for item in
                   ("tscp_counts.csv", "tscp_cutoff_calc.csv", "sample_all_stats.csv")}
        missing = [str(path) for path in sources.values() if not path.is_file()]
        if missing:
            raise SystemExit(f"library {name}: missing report files {missing}")

        counts = count_multiset(sources["tscp_counts.csv"])
        table = io.StringIO()
        table.write("count,multiplicity\n")
        for count in sorted(counts, reverse=True):
            table.write(f"{count},{counts[count]}\n")
        target = FIXTURE_DIR / name
        target.mkdir(parents=True, exist_ok=True)
        with (target / "tscp_count_multiset.csv.gz").open("wb") as raw:
            with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as packed:
                packed.write(table.getvalue().encode("ascii"))

        statistics = read_statistics(sources["sample_all_stats.csv"])
        payload = {
            "library": name,
            "sample": sample,
            "source_directory": f"<paths.output_dir>/{relative.as_posix()}/",
            "source_sha256": {item: sha256(path) for item, path in sorted(sources.items())},
            "n_barcodes": sum(counts.values()),
            "tscp_cutoff_calc": read_statistics(sources["tscp_cutoff_calc.csv"]),
            "sample_all_stats": {row: statistics[row] for row in STAT_ROWS},
        }
        (target / "parse_cutoff.json").write_text(json.dumps(payload, indent=2) + "\n")
        print(f"{name}: {payload['n_barcodes']} barcodes, {len(counts)} distinct counts")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--config", type=Path, default=REPOSITORY / "config.yaml",
                        help="pipeline config naming paths.output_dir and libraries")
    build(parser.parse_args().config)
