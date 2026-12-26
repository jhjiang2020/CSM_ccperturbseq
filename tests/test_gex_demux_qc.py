import argparse
import gzip
import json
import tempfile
import unittest
from pathlib import Path

import pandas as pd
import yaml

from scripts import barcode_layout as bl
from scripts.gex_demux_qc import (
    bases_mask,
    choose_orientation_command,
    load_samples,
    oriented_indexes,
    render_samplesheet,
    reverse_complement,
    summarize_stats,
    verify_read_roles_command,
)

CUSTOM_DIR = Path(__file__).resolve().parents[1] / "references" / "barcode_sets" / "custom"


SAMPLES = pd.DataFrame(
    [
        {
            "sample_id": "GEX_5C",
            "condition": "C",
            "level": 5,
            "index": "GAACTGAGCG",
            "index2": "TACGTTCATT",
        },
        {
            "sample_id": "GEX_5T",
            "condition": "T",
            "level": 5,
            "index": "GAACTGAGCG",
            "index2": "TGCCTGGTGG",
        },
    ]
)


def _stats(assigned: dict[str, int], undetermined: int, unknown=None) -> dict:
    return {
        "ConversionResults": [
            {
                "LaneNumber": 1,
                "TotalClustersPF": sum(assigned.values()) + undetermined,
                "DemuxResults": [
                    {
                        "SampleId": name,
                        "NumberReads": reads,
                        "IndexMetrics": [{"MismatchCounts": {"0": reads, "1": 0}}],
                    }
                    for name, reads in assigned.items()
                ],
                "Undetermined": {"NumberReads": undetermined},
            }
        ],
        "UnknownBarcodes": [{"Lane": 1, "Barcodes": unknown or {}}],
    }


RUN_INFO = """<?xml version="1.0"?>
<RunInfo Version="2">
  <Run Id="260806_M00622_0002_000000000-GY7KW">
    <Reads>
      <Read NumCycles="150" Number="1" IsIndexedRead="N" />
      <Read NumCycles="10" Number="2" IsIndexedRead="Y" />
      <Read NumCycles="10" Number="3" IsIndexedRead="Y" />
      <Read NumCycles="150" Number="4" IsIndexedRead="N" />
    </Reads>
  </Run>
</RunInfo>
"""


class GexDemuxQcTest(unittest.TestCase):
    def test_bases_mask_follows_the_run_declared_cycles(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "RunInfo.xml"
            path.write_text(RUN_INFO)
            self.assertEqual(bases_mask(path), "Y150,I10,I10,Y150")
            # The probe truncation is spelled out rather than using n*, which
            # would depend on shell globbing.
            self.assertEqual(
                bases_mask(path, data_cycles=1), "Y1n149,I10,I10,Y1n149"
            )
    def test_orientation_reverse_complements_only_the_named_index(self):
        rc = oriented_indexes(SAMPLES, "i7fwd_i5rc")
        self.assertEqual(list(rc["index"]), list(SAMPLES["index"]))
        self.assertEqual(
            list(rc["index2"]),
            [reverse_complement(value) for value in SAMPLES["index2"]],
        )
        both = oriented_indexes(SAMPLES, "i7rc_i5rc")
        self.assertEqual(
            list(both["index"]),
            [reverse_complement(value) for value in SAMPLES["index"]],
        )

    def test_samplesheet_emits_bcl2fastq_column_names(self):
        text = render_samplesheet(SAMPLES)
        self.assertIn("[Data]", text)
        self.assertIn("Sample_ID,index,index2", text)
        self.assertIn("GEX_5C,GAACTGAGCG,TACGTTCATT", text)
        self.assertNotIn("[Reads]", text)

    def test_load_samples_rejects_duplicate_index_pairs(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "samples.csv"
            frame = SAMPLES.copy()
            frame.loc[1, "index2"] = frame.loc[0, "index2"]
            frame.to_csv(path, index=False)
            with self.assertRaises(ValueError):
                load_samples(path)

    def test_summarize_stats_totals_and_ranks_unknown_barcodes(self):
        stats = _stats(
            {"GEX_5C": 60, "GEX_5T": 30},
            10,
            {"AAAAAAAAAA+CCCCCCCCCC": 7, "GGGGGGGGGG+TTTTTTTTTT": 3},
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "Stats.json"
            path.write_text(json.dumps(stats))
            summary = summarize_stats(path)
        self.assertEqual(summary["assigned_reads"], 90)
        self.assertEqual(summary["undetermined_reads"], 10)
        self.assertAlmostEqual(summary["assigned_fraction"], 0.9)
        self.assertEqual(
            list(summary["top_unknown_barcodes"]),
            ["AAAAAAAAAA+CCCCCCCCCC", "GGGGGGGGGG+TTTTTTTTTT"],
        )

    def _run_choose(self, tmp: Path, fractions: dict[str, tuple[int, int]]):
        for orientation, (assigned, undetermined) in fractions.items():
            stats_dir = tmp / orientation / "Stats"
            stats_dir.mkdir(parents=True)
            (stats_dir / "Stats.json").write_text(
                json.dumps(
                    _stats(
                        {"GEX_5C": assigned},
                        undetermined,
                        {"AAAAAAAAAA+CCCCCCCCCC": undetermined},
                    )
                )
            )
        args = type(
            "Args",
            (),
            {
                "probe_dir": str(tmp),
                "output": str(tmp / "index_orientation.json"),
                "minimum_assigned_fraction": 0.60,
                "minimum_separation_ratio": 3.0,
            },
        )()
        choose_orientation_command(args)
        return json.loads((tmp / "index_orientation.json").read_text())

    def test_choose_orientation_selects_the_dominant_layout(self):
        with tempfile.TemporaryDirectory() as tmp:
            payload = self._run_choose(
                Path(tmp),
                {
                    "i7fwd_i5fwd": (10, 990),
                    "i7fwd_i5rc": (950, 50),
                    "i7rc_i5fwd": (5, 995),
                    "i7rc_i5rc": (0, 1000),
                },
            )
        self.assertEqual(payload["selected"], "i7fwd_i5rc")
        self.assertGreater(payload["selected_assigned_fraction"], 0.9)

    def test_choose_orientation_fails_when_nothing_demultiplexes(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(SystemExit) as caught:
                self._run_choose(
                    Path(tmp),
                    {
                        "i7fwd_i5fwd": (10, 990),
                        "i7fwd_i5rc": (12, 988),
                        "i7rc_i5fwd": (5, 995),
                        "i7rc_i5rc": (0, 1000),
                    },
                )
            # The observed index pairs are printed so the failure is actionable.
            self.assertIn("AAAAAAAAAA+CCCCCCCCCC", str(caught.exception))
            self.assertTrue(
                (Path(tmp) / "index_orientation.json").exists(),
                "probe detail must be written even when the gate fails",
            )


class VerifyReadRolesTest(unittest.TestCase):
    """verify-read-roles on a synthetic barcode layout (tracked custom sets)."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        cfg = {
            "paths": {
                "output_dir": str(self.root / "output"),
                "fastq_dir": str(self.root),
                "barcode_set_dirs": [str(CUSTOM_DIR)],
            },
            "barcode_layout": {
                "schema": 1,
                "read_structure": "v3",
                "round1": {"sets": ["csm-B-R1-rank2"]},
                "round2": {"sets": ["csm-B-L-rank2"]},
                "round3": {"sets": ["csm-B-L-rank3"]},
                "samples": {"ctrl": "A1:B12"},
            },
            "libraries": [{"sublibrary_name": "S1", "gex_prefix": "GEX_S1"}],
        }
        self.config = self.root / "config.yaml"
        self.config.write_text(yaml.safe_dump(cfg))
        layout = bl.load_layout(cfg, None, "S1", quiet=True)
        r1 = list(layout.rounds[1].by_sequence)[0]
        r2 = list(layout.rounds[2].by_sequence)[0]
        r3 = list(layout.rounds[3].by_sequence)[0]
        self.amplicon = (
            "ACGTACGTAC" + r3 + "ATGAGGGGTCAG" + r2 + "TCCAACCACCTC" + r1 + "TTTT"
        )

    def _fastq(self, name, sequences):
        path = self.root / name
        with gzip.open(path, "wt") as handle:
            for index, sequence in enumerate(sequences):
                handle.write(f"@r{index}\n{sequence}\n+\n{'I' * len(sequence)}\n")
        return path

    def _args(self, r1, r2, output, library=None):
        return argparse.Namespace(
            config=str(self.config), library=library, r1=str(r1), r2=str(r2),
            records=100, minimum_fraction=0.20, output=str(output),
        )

    def test_barcode_read_is_r2(self):
        r1 = self._fastq("r1.fastq.gz", ["G" * 62] * 10)
        r2 = self._fastq("r2.fastq.gz", [self.amplicon] * 8 + ["A" * 62] * 2)
        output = self.root / "roles.json"
        verify_read_roles_command(self._args(r1, r2, output))
        payload = json.loads(output.read_text())
        self.assertEqual(payload["barcode_read"], "R2")
        self.assertEqual(payload["observed"]["R2"]["all_three_rounds_exact"], 8)
        self.assertEqual(payload["amplicon_length"], 58)
        self.assertEqual(payload["barcode_spans"], {"1": [50, 58], "2": [30, 38], "3": [10, 18]})
        self.assertEqual((payload["kit"], payload["chemistry"], payload["library"]),
                         ("barcode_layout", "v3", "S1"))

    def test_swapped_mates_stop_with_a_nonzero_exit(self):
        r1 = self._fastq("r1.fastq.gz", [self.amplicon] * 10)
        r2 = self._fastq("r2.fastq.gz", ["G" * 62] * 10)
        with self.assertRaises(SystemExit) as caught:
            verify_read_roles_command(self._args(r1, r2, self.root / "roles.json", "S1"))
        self.assertIn("swapped", str(caught.exception.code))


if __name__ == "__main__":
    unittest.main()
