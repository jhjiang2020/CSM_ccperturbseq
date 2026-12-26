#!/bin/bash
# Compute-node repair after all preceding benchmark workers have terminated.
#$ -q broad
#$ -N csm_v2_publication_repair
#$ -j y
#$ -pe smp 1
#$ -binding linear:1
#$ -l h_vmem=8G
#$ -l h_rt=1:00:00
#$ -l os=RedHat8
set -euo pipefail
: "${CSM_BENCH_DIR:?}"
"${CSM_BENCH_PYTHON:-/medpop/rgupta/Jiahao/conda/envs/splitpipe/bin/python}" - "${CSM_BENCH_DIR}" <<'PY'
import datetime
import json
from pathlib import Path
import sys
import time

root = Path(sys.argv[1])
for started in (root / 'manifests').glob('*.started'):
    if not started.name.endswith('.publish.started'):
        raise ValueError(f'Inspect partial scientific stage before repair: {started}')
    stem = started.stem
    metrics = json.loads((root / 'logs' / f'{stem}.metrics.json').read_text())
    log = root / 'logs' / f'{stem}.log'
    if metrics['exit_code'] != 1 or 'Experiment settings/code changed' not in log.read_text():
        raise ValueError(f'Not a confirmed code-seal publication failure: {started}')
    molecule_manifest = root / 'manifests' / (stem.removesuffix('.publish') + '.molecules.json')
    if json.loads(molecule_manifest.read_text()).get('complete') is not True:
        raise ValueError(f'Missing molecule cache: {molecule_manifest}')
    library = stem.split('.')[0]
    archive = root / 'failed_attempts' / library / f'publish_source_pin.{time.time_ns()}'
    archive.mkdir(parents=True)
    for path in [started, *[root / 'logs' / f'{stem}.{suffix}' for suffix in ('log', 'usage', 'metrics.json')]]:
        path.rename(archive / path.name)
    (archive / 'repair.json').write_text(json.dumps(dict(reason='Pin immutable benchmark sources; preserve completed molecule cache and retry only failed publication', molecule_manifest=str(molecule_manifest), utc=datetime.datetime.now(datetime.timezone.utc).isoformat()), indent=2) + '\n')
    print(f'Preserved failed publication; molecule cache retained: {stem}')
(root / 'PUBLICATION_REPAIR_SUCCESS.json').write_text(json.dumps({'complete': True}) + '\n')
PY
