#!/usr/bin/env python3
"""Create a local adStack runtime with alignment-safe double tape access.

Tapenade 3.16 packs floats/integers/doubles without alignment padding. Copying
bytes preserves its exact tape layout and avoids undefined double-pointer
loads/stores. The installed Tapenade runtime is never modified.
"""
from pathlib import Path
import sys
source=Path(sys.argv[1]).read_text()
replacements={
    '*(double*)(tapblock+tappos) = val;':
        'memcpy(tapblock+tappos, &val, sizeof(val));',
    '*val = *(double*)(tapblock+tappos);':
        'memcpy(val, tapblock+tappos, sizeof(*val));',
}
for old,new in replacements.items():
    if source.count(old)!=1:
        raise SystemExit('Unexpected adStack double access; review installed runtime: '+old)
    source=source.replace(old,new)
out=Path(sys.argv[2]);out.parent.mkdir(parents=True,exist_ok=True)
out.write_text(source)
