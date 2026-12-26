import json
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from scripts.gex_demux_qc import (
    bases_mask,
    choose_orientation_command,
    load_samples,
    oriented_indexes,
    render_samplesheet,
    reverse_complement,
    summarize_stats,
)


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


if __name__ == "__main__":
    unittest.main()
