#!/usr/bin/env python3
"""Expose production kernels to Tapenade with sized, contiguous active arrays.

This is a mechanical interface transformation, not a derivative generator.
Numerical expressions are read from src on every rebuild. Fail closed if a
source layout changes instead of silently differentiating a stale copy.
"""
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent / 'generated'
OUT.mkdir(exist_ok=True)


def body(file, name):
    src = (ROOT / 'src' / file).read_text()
    src = re.sub(r'/\*.*?\*/|//[^\n]*', '', src, flags=re.S)
    start = re.search(r'void\s+' + name + r'\([^)]*\)\s*\{', src).end()
    level = 1
    end = start
    while level:
        level += (src[end] == '{') - (src[end] == '}')
        end += 1
    return src[start:end-1]


def forward_only(s):
    pattern = r'if\(adj\)\{.*?\}else\{(.*?)\}'
    s, count = re.subn(pattern, r'\1', s, flags=re.S)
    assert count == 1
    return s


fields = 'rho vp vs c11 c13 c33 c55 Mz Mx'.split()
states = 'uz ux vz vx'.split()
scratch = 'az ax tmpz1 tmpz2 tmpx1 tmpx2'.split()


def flatten(s):
    # Remove local pointer aliases; geometry remains in the passive context.
    s = re.sub(r'float\s+\*\*[^;]*;', '', s)
    for name in fields + states + scratch:
        s = re.sub(r'\b' + name + r'\s*=\s*sim->(?:fwd_)?' + name + r'\s*;', '', s)
        s = s.replace('sim->fwd_' + name, name)
        s = re.sub(r'sim->' + name + r'\b', name, s)
    for name in ['Je', 'xi_x', 'xi_z', 'eta_x', 'eta_z']:
        s = re.sub(r'\b' + name + r'\s*=\s*sim->' + name + r'\s*;', '', s)
        s = re.sub(r'(?<!->)\b' + name + r'\[', 'sim->' + name + '[', s)
    for name in fields + states + scratch:
        stride = '(sim->N+1)' if name.startswith('tmp') else 'sim->ng1'
        s = re.sub(r'\b' + name + r'\[([^\[\]]+)\]\[([^\[\]]+)\]',
                   lambda m: name + '[(' + m[1] + ')*' + stride + '+(' + m[2] + ')]', s)
        s = re.sub(r'memset\(' + name + r'\[0\],\s*0,\s*sim->ng12\*sizeof\(float\)\);',
                   'for(int zero=0; zero<n; zero++) ' + name + '[zero]=0;', s)
    assert not re.search(r'sim->(?:fwd_|adj_|tmp)', s)
    # Tapenade tapes overwritten locals, including their initial values.
    # Initialize scalars to avoid indeterminate values on that tape.
    s = re.sub(r'\b(int|float)\s+([A-Za-z_]\w*(?:\s*,\s*[A-Za-z_]\w*)*)\s*;',
               lambda m: m[1]+' '+', '.join(x.strip()+'=0' for x in m[2].split(','))+';', s)
    return '{\n' + s + '\n}'


args = ['int n', 'int p', 'sim_t *sim', 'shot_t *acq', 'int it']
args += ['float '+x+'[n]' for x in fields + states + ['az','ax']]
args += ['float '+x+'[p]' for x in scratch[2:]]
step = '#include "shot.h"\n#include <math.h>\n#define MIN(a,b) ((a)<(b)?(a):(b))\n'
step += 'void sem_step(' + ', '.join(args) + ')\n{\n'
for name in ['timestepping_prediction', 'timestepping_resolution']:
    step += flatten(forward_only(body('timestepping.c', name)))
source = body('timestepping.c', 'add_source')
source, count = re.subn(r'lagrange_interp\([^;]*;', '', source)
assert count == 6
source = source.replace('sim->w1[igll1]', 'acq->source_w1[is*(sim->N+1)+igll1]')
source = source.replace('sim->w2[igll2]', 'acq->source_w2[is*(sim->N+1)+igll2]')
step += flatten(source)
step += flatten(forward_only(body('apply_abc.c', 'apply_abc')))
step += flatten(forward_only(body('timestepping.c', 'timestepping_correction')))
step += '\n}\n'
(OUT / 'sem_step.c').write_text(step)

# Geometry and model validity are checked by the normal production setup.
# Reuse its assembled Jacobians, and differentiate all material operations.
material = '#include "sem2d.h"\n#include <math.h>\n'
material += 'void sem_material(int n, sim_t *sim, ' + ', '.join('float '+x+'[n]' for x in fields) + ')\n{\n'
s = body('setup_rho_cij.c','setup_rho_cij')
s = re.sub(r'if\(.*?\)\s*err\([^;]*;', '', s, flags=re.S)
material += flatten(s)
material += '''
for(int i=0;i<n;i++) { Mz[i]=0; Mx[i]=0; }
for(int e2=0;e2<sim->ne2;e2++) for(int e1=0;e1<sim->ne1;e1++)
  for(int g2=0;g2<=sim->N;g2++) for(int g1=0;g1<=sim->N;g1++) {
    int i=sim->map2[e2][g2]*sim->ng1+sim->map1[e1][g1];
    Mz[i]+=sim->wi[g1]*sim->wi[g2]*sim->Je[e2][e1][g2][g1]*rho[i];
    Mx[i]=Mz[i];
  }
'''
material += flatten(body('mass_matrix_init.c','mass_matrix_abc'))
material += flatten(body('mass_matrix_init.c','mass_matrix_inverse'))
material += '\n}\n'
(OUT / 'sem_material.c').write_text(material)
(OUT / 'sem_primal.h').write_text('#include "shot.h"\nvoid sem_step(' + ', '.join(args) + ');\n')
