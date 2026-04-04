# libc_SEM

`libc_SEM` is a C/MPI codebase for 2D elastic spectral-element modeling and adjoint-based full-waveform inversion. The main executable is built from [`src`](./src) and runs one shot per MPI rank using binary model files, binary shot gathers, and text files for acquisition geometry and topography.

This repository also includes:

- [`run_fwd`](./run_fwd): forward-modeling example
- [`run_fwd_topo`](./run_fwd_topo): forward-modeling example with non-flat topography
- [`run_fwi`](./run_fwi): FWI example
- [`demo_sem2d_viscoelastic`](./demo_sem2d_viscoelastic): separate standalone viscoelastic SEM demo
- [`demo_checkpointing`](./demo_checkpointing): small checkpointing demo
- [`doc`](./doc): notes and references

## Build

Requirements:

- MPI C compiler wrapper such as `mpicc`
- MPI runtime such as MPICH or Open MPI
- FFTW3 development library
- math library and OpenMP support in the compiler toolchain

Build from the repository root:

```bash
make -C src
```

The executable is written to `bin/sem2d`.

Notes:

- [`src/Makefile`](./src/Makefile) links with `-lfftw3 -lm -lmpi -fopenmp`.
- `make` runs `clean` first and removes `*.o` files and everything under `bin/`.

## Repository Layout

- [`src`](./src): main solver sources
- [`include`](./include): shared headers and data structures
- [`bin`](./bin): compiled binaries
- [`run_fwd`](./run_fwd): maintained forward example
- [`run_fwd_topo`](./run_fwd_topo): maintained topographic forward example
- [`run_fwi`](./run_fwi): maintained inversion example
- [`run`](./run): older example assets
- [`run_topo`](./run_topo): older topographic inversion assets
- [`demo_sem2d_viscoelastic`](./demo_sem2d_viscoelastic): standalone demo with its own `Makefile`
- [`demo_checkpointing`](./demo_checkpointing): checkpointing toy program

## What The Main Solver Does

The main driver is [`src/main.c`](./src/main.c). Its flow is:

1. initialize MPI
2. parse `key=value` command-line parameters
3. load wavelet, topography, and FD-grid model files
4. read one source gather per MPI rank from the acquisition file
5. build the SEM mesh and project `rho`, `vp`, and `vs` from the FD grid to the SEM grid
6. dispatch to forward modeling, RTM, LSRTM, or FWI-related code depending on `mode`

Important implementation files:

- [`src/sim_init_close.c`](./src/sim_init_close.c): global parameter parsing, wavelet/model loading, topography interpolation
- [`src/acq_init_close.c`](./src/acq_init_close.c): acquisition parsing and source/receiver placement
- [`src/do_modeling.c`](./src/do_modeling.c): forward modeling
- [`src/do_fwi.c`](./src/do_fwi.c): l-BFGS inversion driver and gradient-only path
- [`src/fg_fwi.c`](./src/fg_fwi.c): objective and gradient evaluation with checkpointing
- [`src/invert_source.c`](./src/invert_source.c): source-wavelet inversion routine

## Actual Mode Behavior In This Checkout

The runtime banner and some comments describe the intended modes as:

- `0`: forward modeling
- `1`: FWI for medium parameters
- `2`: RTM
- `3`: source inversion
- `4`: output FWI gradient

The actual dispatch in [`src/main.c`](./src/main.c) is different:

- `mode=0` calls `do_modeling()`
- `mode=2` calls `do_rtm()`
- `mode=3` calls `do_lsrtm()`
- every other value, including `1` and `4`, calls `do_fwi()`

Current status of those paths:

- forward modeling is implemented
- FWI (`mode=1`) is implemented
- gradient-only evaluation (`mode=4`) is implemented through `do_fwi()`
- RTM and LSRTM stubs exist but [`src/do_rtm.c`](./src/do_rtm.c) and [`src/do_lsrtm.c`](./src/do_lsrtm.c) are empty
- a source inversion routine exists in [`src/invert_source.c`](./src/invert_source.c), but it is not reachable from `main.c` in the current checkout because `mode=3` is dispatched to the empty LSRTM stub instead

## Input Files

The main solver expects:

- `wltfile`: binary `float`, `nt` samples
- `vpfile`: binary `float`, `n1 * n2` samples
- `vsfile`: binary `float`, `n1 * n2` samples
- `rhofile`: binary `float`, `n1 * n2` samples
- `acquifile`: text acquisition file
- `topofile`: text topography file

The FD-grid model dimensions come from runtime parameters `n1`, `n2`, `d1`, and `d2`. Those fields are projected onto the SEM grid before simulation.

### Topography File

[`src/sim_init_close.c`](./src/sim_init_close.c) reads `topofile` as text lines containing:

```text
z x
```

The file must contain at least two points. The code sorts the points by `x` and linearly interpolates the top surface at SEM element boundaries.

### Acquisition File

[`src/acq_init_close.c`](./src/acq_init_close.c) reads six columns per line:

```text
z x y aux1 aux2 isreceiver
```

Only the first three columns and the last flag are used by the current code. Behavior:

- `isreceiver=0` starts a new shot and defines the source location
- following lines with `isreceiver=1` define receivers for that shot
- each MPI rank reads the shot whose source index matches the rank index

So a run with `mpirun -np N` needs at least `N` source blocks in `acquifile`.

## Runtime Parameters

Parameters are passed as `key=value` pairs on the command line. The example scripts write `inputpar.txt` and launch:

```bash
mpirun -np 1 ../bin/sem2d $(cat inputpar.txt)
```

Core parameters parsed in the current code include:

- `mode`
- `nt`, `dt`
- `n1`, `n2`, `d1`, `d2`
- `xmin`, `xmax`
- `ne1`, `ne2`
- `N`
- `freqmax`
- `freesurf`
- `wltfile`, `vpfile`, `vsfile`, `rhofile`, `topofile`, `acquifile`
- `idat_vz`, `idat_vx`
- `isrc_vz`, `isrc_vx`
- `isrc_mzz`, `isrc_mxx`, `isrc_mzx`
- `mzz`, `mxx`, `mzx`
- `itcheck`

FWI and gradient parameters:

- `idxpar`: inversion parameter indices, required by `do_fwi()`
- `niter`, `nls`, `npair`, `tol`
- `bound`, `minpar`, `maxpar`
- `dr`, `nc`
- `dxwdat`, `xwdat`
- `muteopt`, `ntaper`
- `xmute1`, `tmute1`, `xmute2`, `tmute2`

`idxpar` uses:

- `0`: `rho`
- `1`: `vp`
- `2`: `vs`

Important detail: the code reads `idxpar`, not `invpar`.

## MPI And I/O Behavior

The solver is parallelized over shots:

- one MPI rank handles one shot
- synthetic and observed shot gathers are named by rank, for example `dat_vz0000` and `dat_vx0000`
- [`src/read_write_data.c`](./src/read_write_data.c) reads and writes raw binary gathers in the current working directory

Although `idat_su` is parsed for non-modeling modes, the visible data I/O path in this checkout is raw binary only.

## Example Workflows

### Forward Modeling

[`run_fwd/run.sh`](./run_fwd/run.sh) is the main forward example:

```bash
cd run_fwd
bash run.sh
```

It:

- generates a Ricker wavelet with `suwaveform | sustrip`
- writes `inputpar.txt`
- runs `../bin/sem2d` with `mode=0`

Outputs include:

- `dat_vz0000`, `dat_vx0000`
- `uz.bin`, `ux.bin` at `itcheck`

### Forward Modeling With Topography

[`run_fwd_topo/run.sh`](./run_fwd_topo/run.sh):

```bash
cd run_fwd_topo
bash run.sh
```

It:

- generates `topo.txt` and `acqui.txt` with `generate_inputs.py`
- generates a Ricker wavelet with Seismic Unix tools
- runs `mode=0` on a non-flat topography

Optional visualization:

```bash
python3 visualize_result.py
```

### Full-Waveform Inversion

[`run_fwi/run.sh`](./run_fwi/run.sh):

```bash
cd run_fwi
bash run.sh
```

It runs `mode=1` and expects observed data files such as `dat_vz0000` and `dat_vx0000` to already exist in that directory.

Typical outputs:

- `iterate.txt`
- `param_final`
- `gradient_final`
- `grho.bin`, `gvp.bin`, `gvs.bin`
- `data_weights.bin`

### Standalone Viscoelastic Demo

[`demo_sem2d_viscoelastic`](./demo_sem2d_viscoelastic) is independent from the main solver:

```bash
cd demo_sem2d_viscoelastic
make
./main
```

Optional visualization:

```bash
python3 visualize_result.py
```

## Limitations And Mismatches

- `mode=2` and `mode=3` dispatch to empty RTM/LSRTM stubs
- source inversion code exists but is not wired into `main.c`
- `do_fwi()` requires `idxpar` even for `mode=4`
- observed data are read from rank-named binary files in the working directory
- the maintained example scripts depend on Seismic Unix commands `suwaveform` and `sustrip`

## References

See [`doc/sem_notes.tex`](./doc/sem_notes.tex) and [`doc/sem_notes.pdf`](./doc/sem_notes.pdf) for the derivation notes bundled with the repository.

Original code and notes are attributed in the source headers to Pengliang Yang.
