#!/bin/bash
set -e
src=$(cd "$(dirname "$0")/.." && pwd)
scratch=$(mktemp -d)
trap 'status=$?; echo "exit=$status"; rm -rf "$scratch"' EXIT
cp -a "$src/." "$scratch/"
cd "$scratch"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python make_rom.py
python campaign.py
python sensitivity.py
python vectors.py
python gain_study.py
python audit.py
python build_report.py
python test_report.py
python - "$src" <<'PY'
from pathlib import Path
import sys
src=Path(sys.argv[1]);files=[*Path('results').glob('*.csv'),*Path('vectors').rglob('*.csv'),*Path('vectors').rglob('*.mem'),*Path('vectors').rglob('*.npy'),*Path('vectors').rglob('*.json'),Path('report.html')]
diff=[]
for p in sorted(files):
 if p.read_bytes()!=(src/p).read_bytes():diff.append(str(p))
print('Regenerated assets:',len(files),'byte-identical:',len(files)-len(diff),'differing:',diff)
# Report embeds some elapsed metadata; check original numerical tables separately.
assert not [p for p in diff if p!='report.html'],diff
PY
