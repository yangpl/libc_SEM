#!/usr/bin/env bash

set -euo pipefail

NT=${NT:-2000}
DT=${DT:-0.0005}
FPEAK=${FPEAK:-8}
NPROC=${NPROC:-1}
BIN=${BIN:-../bin/sem2d}

if ! command -v suwaveform >/dev/null 2>&1; then
  echo "error: suwaveform not found. Install Seismic Unix or provide fricker.bin manually." >&2
  exit 1
fi

if ! command -v sustrip >/dev/null 2>&1; then
  echo "error: sustrip not found. Install Seismic Unix or provide fricker.bin manually." >&2
  exit 1
fi

suwaveform type=ricker1 dt="${DT}" ns="${NT}" fpeak="${FPEAK}" | sustrip head=/dev/null outpar=/dev/null > fricker.bin

cat > inputpar.txt <<EOF
===============================================================================
mode=0 //0, forward modeling; 1, FWI; 2, RTM; 3, source inversion; 4, FWI gradient

acquifile=acqui.txt
rhofile=models/rho.bin
vpfile=models/vp.bin
vsfile=models/vs.bin
wltfile=fricker.bin
topofile=topo.txt

nt=${NT} //number of time steps
dt=${DT} //temporal sampling
n1=141 //size of input FD model
n2=141 //size of input FD model
d1=5 //grid spacing of the input FD model
d2=5 //grid spacing of the input FD model
ne1=25 //number of SEM elements in z direction
ne2=25 //number of SEM elements in x direction
freqmax=20 //2.5*f0 is the maximum freq
dr=5 //decimation ratio from CFL to Nyquist

===============================================================================
idat_vz=1
idat_vx=1
isrc_vz=1
isrc_vx=0
freesurf=1
EOF

echo "Running forward modeling with ${NPROC} MPI rank(s)"
mpirun -np "${NPROC}" "${BIN}" $(cat inputpar.txt)
