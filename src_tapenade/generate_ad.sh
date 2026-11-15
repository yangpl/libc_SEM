#!/bin/sh
set -eu
python3 prepare_primal.py
out=${2:-generated}
mkdir -p "$out"
input=sem_objective.c
if [ "$out" != generated ]; then
  # Validation reference: same objective, ordinary full-tape reverse time loop.
  sed '/\$AD BINOMIAL-CKP/d' sem_objective.c > "$out/sem_objective.c"
  input="$out/sem_objective.c"
fi
raw=$(mktemp -d "$out/.raw.XXXXXX")
env _JAVA_OPTIONS='-XX:+PerfDisableSharedMem -Xss16m' "$1" -reverse \
  -I ../include -I "$PWD" -head 'sem_objective(fcost)/(vp,vs)' \
  -outputdirectory "$raw" "$input" generated/sem_step.c generated/sem_material.c \
  > "$out/tapenade.log" 2>&1
# A failed Java generator can return status zero; require its actual output.
test -s "$raw/sem_objective_b.c"
python3 repair_generated.py "$raw"
python3 - "$raw" "$out" <<'PYCODE'
from pathlib import Path
import shutil
import sys
raw,out=map(Path,sys.argv[1:])
for file in raw.iterdir():
    if file.suffix in ('.c','.h','.msg') or file.name=='repairs.txt':
        shutil.copy2(file,out/file.name)
shutil.rmtree(raw)
PYCODE
