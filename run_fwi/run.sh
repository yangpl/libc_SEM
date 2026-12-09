#!/usr/bin/env bash
# Joint Vp/Vs FWI with a known nonflat free surface; density stays fixed.
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
run_fwi_dir=$PWD

# Edit the experiment here; choose a fresh run_dir for each run.
nshot=${NPROC:-4}
niter=${NITER:-50}
run_dir=${RUN_DIR:-./results}
nt=2500
dt=0.0004
fpeak=8
n1=141
n2=141
d1=5
d2=5
ne1=25
ne2=25
N=4

sem_source=${SEM_SOURCE:-$run_fwi_dir/../src}
sem_binary=${SEM_BINARY:-$run_fwi_dir/../bin/sem2d}
make -C "$sem_source" -j2
# Refuse an existing directory so a rerun cannot destroy earlier results.
mkdir -- "$run_dir"
cd -- "$run_dir"
run_dir=$PWD

# Python creates only the surface, terrain-following acquisition and wavelet.
# Coordinates are (z,x), with depth positive downward. Models remain on their
# supplied regular grid; no air layer or velocity clipping is introduced.
python3 - "$nt" "$dt" "$fpeak" "$ne2" "$nshot" "$n1" "$n2" "$d1" "$d2" "$run_fwi_dir/models" <<'PY'
import sys
from pathlib import Path
import numpy as np

nt, dt, fpeak, ne2, nshot, n1, n2, d1, d2 = map(float, sys.argv[1:10])
nt, ne2, nshot, n1, n2 = map(int, (nt, ne2, nshot, n1, n2))
models = Path(sys.argv[10])
xmax, zmax = (n2-1)*d2, (n1-1)*d1
for name in ('rho', 'vp', 'vs', 'vp_init', 'vs_init'):
    values = np.fromfile(models / (name+'.bin'), np.float32)
    if values.size != n1*n2 or not np.isfinite(values).all() or np.any(values <= 0):
        raise ValueError(f'Invalid model dimensions/values: {name}')

# Edit this profile, or replace this block with your measured z,x samples.
x = np.linspace(0, xmax, ne2+1)
z = 25 + 15*np.sin(2*np.pi*x/xmax)
if np.any(z < 0) or np.any(z >= zmax):
    raise ValueError('Surface must satisfy 0 <= z < bottom depth')
np.savetxt('topo.txt', np.column_stack((z, x)), fmt='%.9g')

source_x = np.linspace(100, 600, nshot)
receiver_x = np.arange(75, 625.01, 12.5)
source_burial, receiver_burial = 10., 5.
rows = []
for sx in source_x:
    rows.append([np.interp(sx, x, z)+source_burial, sx, 0, 0, 0, 0])
    rows.extend([np.interp(rx, x, z)+receiver_burial, rx, 0, 0, 0, 1]
                for rx in receiver_x)
rows = np.asarray(rows)
if (np.any(rows[:, 1] < 0) or np.any(rows[:, 1] > xmax)
        or np.any(rows[:, 0] < np.interp(rows[:, 1], x, z))
        or np.any(rows[:, 0] > zmax)):
    raise ValueError('Acquisition must lie inside the topographic mesh')
np.savetxt('acqui.txt', rows, fmt='%.9g')

# Midpoint force samples; output displacement samples are at (it+1)*dt.
t = (np.arange(nt)+.5)*dt
q = (np.pi*fpeak*(t-1.5/fpeak))**2
(1e8*(1-2*q)*np.exp(-q)).astype(np.float32).tofile('fricker.bin')
print(f'Prepared {nshot} shots, {len(receiver_x)} receivers per shot')
PY

# Common forward/FWI parameters: input topography, full domain, two components.
cat > common.par <<PAR
acquifile=$run_dir/acqui.txt
topofile=$run_dir/topo.txt
rhofile=$run_fwi_dir/models/rho.bin
wltfile=$run_dir/fricker.bin
nt=$nt
dt=$dt
n1=$n1
n2=$n2
d1=$d1
d2=$d2
ne1=$ne1
ne2=$ne2
N=$N
freqmax=20
topography=1
freesurf=1
computing_box=0
isrc_vz=1
isrc_vx=0
idat_vz=1
idat_vx=1
PAR

# Fresh observations from the true Vp and Vs, one shot per MPI rank.
cat common.par > forward.par
cat >> forward.par <<PAR
mode=0
vpfile=$run_fwi_dir/models/vp.bin
vsfile=$run_fwi_dir/models/vs.bin
PAR
mapfile -t forward_args < forward.par
export OMP_NUM_THREADS=1
printf 'Forward modeling: %s shots; log: %s/forward.log\n' "$nshot" "$run_dir"
mpirun --oversubscribe -np "$nshot" "$sem_binary" \
    "${forward_args[@]}" > forward.log 2>&1

# Joint logarithmic Vp/Vs inversion from BOTH initial models; fixed density.
cat common.par > inputpar.txt
cat >> inputpar.txt <<PAR
mode=1
vpfile=$run_fwi_dir/models/vp_init.bin
vsfile=$run_fwi_dir/models/vs_init.bin
idxpar=1,2
niter=$niter
nls=20
npair=5
bound=1
minpar=1200,600
maxpar=3700,2200
dr=1
nc=40
preco=0
dxwdat=50
xwdat=0,0.5,1
muteopt=0
PAR
mapfile -t inversion_args < inputpar.txt
printf 'Joint Vp/Vs FWI: %s updates; log: %s/fwi.log\n' "$niter" "$run_dir"
mpirun --oversubscribe -np "$nshot" "$sem_binary" \
    "${inversion_args[@]}" > fwi.log 2>&1
cat iterate.txt
printf 'Results: %s\n' "$run_dir"
