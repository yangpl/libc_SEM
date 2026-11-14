#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
cd "${SCRIPT_DIR}"

NT=${NT:-5000}
DT=${DT:-0.00015}
FPEAK=${FPEAK:-8}
NPROC=${NPROC:-1}
BIN=${BIN:-${SCRIPT_DIR}/../bin/sem2d}

if ! command -v suwaveform >/dev/null 2>&1; then
  echo "error: suwaveform not found. Install Seismic Unix or provide fricker.bin manually." >&2
  exit 1
fi

if ! command -v sustrip >/dev/null 2>&1; then
  echo "error: sustrip not found. Install Seismic Unix or provide fricker.bin manually." >&2
  exit 1
fi

python3 "${SCRIPT_DIR}/generate_inputs.py"
suwaveform type=ricker1 dt="${DT}" ns="${NT}" fpeak="${FPEAK}" | sustrip head=/dev/null outpar=/dev/null > fricker.bin

cat > inputpar.txt <<EOF
===============================================================================
mode=0 //0, forward modeling; 1, FWI; 2, RTM; 3, source inversion; 4, FWI gradient

acquifile=${SCRIPT_DIR}/acqui.txt
rhofile=${SCRIPT_DIR}/../run_fwd/models/rho.bin
vpfile=${SCRIPT_DIR}/../run_fwd/models/vp.bin
vsfile=${SCRIPT_DIR}/../run_fwd/models/vs.bin
wltfile=${SCRIPT_DIR}/fricker.bin
topofile=${SCRIPT_DIR}/topo.txt

nt=${NT} //number of time steps
dt=${DT} //temporal sampling
n1=141 //size of input FD model
n2=141 //size of input FD model
d1=5
d2=5
xmin=0
xmax=700
ne1=25
ne2=25
freqmax=20
itcheck=2500

===============================================================================
idat_vz=1
idat_vx=1
isrc_vz=1
isrc_vx=0
freesurf=1
topography=1
computing_box=0
EOF

echo "Running topographic forward modeling with ${NPROC} MPI rank(s)"
mpirun -np "${NPROC}" "${BIN}" $(cat inputpar.txt)
