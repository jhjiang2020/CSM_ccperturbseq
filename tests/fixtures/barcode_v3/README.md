# Fixtures for the barcode layout tests

`legacy_process/` is the `process/` contract of one Parse-made pilot library
(`gex_C1`, kit WT, chemistry v3, sample wells `A1-B12`):

- `run_proc_def.json` — tracked. The pilot file trimmed to the fields
  `barcode_layout.layout_from_run_definition` reads (run name, chemistry, kit
  name, the one sample with its `well_list`, the barcode round set). Paths,
  FASTQ and genome sections were removed.
- `barcode_data.csv` — **not tracked**. It is a byte-identical copy of the pilot
  file and holds Parse stock barcode sequences, so `.gitignore` lists exactly
  this file and a fresh checkout does not have it.

## Recreating `barcode_data.csv`

Copy `process/barcode_data.csv` of any Parse-processed pilot library into
`legacy_process/`, for example from the repository root:

```
cp output/gex_C1/process/barcode_data.csv tests/fixtures/barcode_v3/legacy_process/barcode_data.csv
```

The four pilot libraries (`gex_C1`, `gex_C2`, `gex_T1`, `gex_T2`) share kit and
chemistry and carry the same file; its SHA-256 is
`4e7f50cada8d5801b52883e4d3905eb81d95d9d9d2e1e6839aa920c77a0eaf9f`.

## What uses it

`tests/test_barcode_layout.py` uses the directory for the legacy-parity tests:
the layout read from it and the layout translated from the repository's
`config.yaml` must have the same `whitelist_identity`, per-round barcode maps,
allowed Round-1 wells and cell-key format.

When `barcode_data.csv` is absent, every test that needs it is skipped with a
reason that names the file and the copy above; nothing fails. These are all of
`LegacyProcessDirectoryTest` and the three parity tests of
`RealConfigLegacyTranslationTest` (the translation test of that class does not
need the file and still runs). `LegacyFixtureAbsentTest` checks this skip path
on every run by pointing the fixture path at a directory without the table.
