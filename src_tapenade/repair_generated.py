#!/usr/bin/env python3
"""Repair Tapenade 3.16 C storage/ABI defects, never derivative formulas.

BINOMIAL-CKP already saves full sized arrays. Nested call checkpoints sometimes
lose C VLA extents and save only the first float. Restore the declared extents.
The generated schedule and all arithmetic remain Tapenade's output.
"""
from pathlib import Path
import re
import sys

out=Path(sys.argv[1])
counts={}
for path in out.glob('*_b.c'):
    s=path.read_text()
    # Spurious file-scope dimensions emitted by the C VLA front end.
    s,count=re.subn(r'^UnknownType [np];\n','',s,flags=re.M)
    counts[path.name+':dimensions']=count
    s,count=re.subn(r'adBinomial_next\(action, step\)',r'adBinomial_next(&action, &step)',s)
    counts[path.name+':ABI']=count
    for name in 'c11 c13 c33 c55 Mz Mx uz ux vz vx az ax tmpz1 tmpz2 tmpx1 tmpx2'.split():
        size='p' if name.startswith('tmp') else 'n'
        for op,old in [('push',r'\*'+name),('pop',name)]:
            pattern=op+'Real4\\('+old+r'\);'
            s,count=re.subn(pattern,f'{op}Real4Array({name}, {size});',s)
            counts[path.name+':'+op+':'+name]=count
    if re.search(r'UnknownType|memset_b|adBinomial_next\(action',s):
        raise SystemExit('Unsupported generator output in '+str(path))
    path.write_text(s)
# Expose only the whole-objective derivative to the optimizer adapter.
s=(out/'sem_objective_b.c').read_text()
signature=re.search(r'void sem_objective_b\(.*?\)\s*\{',s,re.S)
assert signature
header='#ifndef SEM_OBJECTIVE_AD_H\n#define SEM_OBJECTIVE_AD_H\n#include "shot.h"\n'
header+=signature[0].rstrip('{')+';\n'
primal=Path('sem_objective.c').read_text()
header+=re.search(r'void sem_objective\(.*?\)\s*\{',primal,re.S)[0].rstrip('{')+';\n#endif\n'
(out/'sem_objective_ad.h').write_text(header)
(out/'repairs.txt').write_text('\n'.join(f'{k}: {v}' for k,v in counts.items() if v)+'\n')
