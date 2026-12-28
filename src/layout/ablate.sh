#!/bin/sh
set -eu
cd "$(dirname "$0")"
. ./workers.sh

# Post-hoc sensitivity analysis holding total annotation coefficients constant.
strength=$(node -e '
  const count = y => require("./" + y + ".json").p.reduce((s, p) => s + p.length - 2, 0);
  console.log(.067 * count(2006) / count(2021));
')
compile_solver adjust "-DANNOTATION_STRENGTH=$strength"

python3 - <<'PY'
import json
from pathlib import Path

for i in range(4):
    meta = json.loads(Path(f'temp2021meta{i}.json').read_text())
    selected = []
    with open(f'temp2021jobs{i}') as src, open(f'tempscaledjobs{i}', 'w') as out:
        for record in meta:
            header = next(src)
            n, _, edges, links, _, _ = map(int, header.split())
            rows = [next(src) for _ in range(n + edges + links)]
            if record[0] == 'Mobile':
                selected.append(record)
                out.write(header)
                out.writelines(rows)
    Path(f'tempscaledmeta{i}.json').write_text(json.dumps(selected))
PY
solve_batch adjust scaled
