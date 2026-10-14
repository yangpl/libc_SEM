# libc_SEM: 2D elastic SEM modelling and inversion

libc_SEM is a toolkit for 2D elastic seismic wave modelling and full-waveform
inversion (FWI) based on the spectral element method (SEM). The code is
written in C, uses MPI for shot-level parallelization, and borrows the
convenient Seismic Unix (SU) style `key=value` command-line parameter parsing.

The design goal is a minimalist program containing all the fundamental
elements of SEM modelling and FWI:

* high-order Lagrange polynomial basis on GLL (Gauss–Lobatto–Legendre) points,
  with source injection and receiver extraction by Lagrange interpolation;
* explicit Newmark time stepping (prediction–resolution–correction), with an
  automatic CFL check at start-up;
* traction absorbing boundaries (`traction = -impedance * velocity`) on all
  edges except an optional free surface at the top;
* a per-time-step *computing box* that restricts the simulation to the region
  reached by the wavefield, cutting cost in early time steps;
* FWI gradient built with adjoint state, the incident field being recomputed
  with the **optimal binomial checkpointing** strategy (Yang et al., 2016) for
  low memory consumption; the gradient is only integrated every `dr` steps
  (Nyquist sampling instead of CFL sampling);
* bound-constrained **l-BFGS** optimization (Wolfe-condition line search) on
  log-scaled parameters, with a simple depth preconditioning to compensate
  geometrical spreading.

References for the method:

1. D. Komatitsch, J.-P. Vilotte, The spectral element method: An efficient
   tool to simulate the seismic response of 2D and 3D geological structures,
   BSSA, 88(2), 368–392.
2. D. Komatitsch, J. Tromp, Introduction to the spectral element method for
   three-dimensional seismic wave propagation, GJI, 139(3), 806–822.
3. P. Yang, R. Brossier, L. Métivier, J. Virieux, Wavefield reconstruction in
   attenuating media: a checkpointing-assisted reverse-forward simulation
   method, Geophysics, 2016.

See also `doc/sem_notes.pdf` for the author's notes on the discretization.

-------------------------------------------------------------------------------

Copyright (c) Pengliang Yang, 2018, Universite Grenoble Alpes
(updated 2023, Harbin Institute of Technology, China)

Homepage: https://yangpl.wordpress.com

E-mail: ypl.2100@gmail.com

-------------------------------------------------------------------------------

## Directory layout

| Path                     | Contents                                                          |
|--------------------------|-------------------------------------------------------------------|
| `src/`                   | source code of the main program (one function per file)           |
| `include/`               | headers: `sem2d.h` (main structs), `opt.h` (l-BFGS), `cstd.h`, ...|
| `bin/`                   | destination of the compiled executable `sem2d`                    |
| `run_fwd/`               | example setup: forward modelling                                  |
| `run_fwi/`               | example setup: full-waveform inversion                            |
| `run_topo/`              | example setup: FWI on a larger model (with plotting scripts)      |
| `demo_checkpointing/`    | standalone demo of the optimal binomial checkpointing algorithm   |
| `demo_sem2d_viscoelastic/` | standalone demo: viscoelastic SEM simulation (own `Makefile`)   |
| `doc/`                   | notes, theses and BibTeX bibliographies                            |

-------------------------------------------------------------------------------

## Installation

* An MPI implementation (e.g. MPICH or OpenMPI) and **FFTW3** must be
  installed before compiling this code — the build uses `mpicc` and links
  `-lfftw3 -lmpi -lm -fopenmp`.
* **Seismic Unix** is optional but convenient: the example scripts use
  `suwaveform`/`sustrip` to generate the source wavelet and `makevel` to
  build homogeneous models, and SU (`suximage`, `sugain`, ...) can be used to
  visualize the results.

## Compilation

The compiler and flags are set in `src/Makefile` (GNU `mpicc` by default; you
can switch to e.g. Intel `mpiicc` and adjust the flags there).

```bash
cd src
make          # note: 'all' target cleans previous objects first
```

The executable is placed at `./bin/sem2d` (relative to the repository root).
`make clean` removes the object files and the binary.

-------------------------------------------------------------------------------

## Running the code

All parameters are passed on the command line in SU style (`key=value`,
comma-separated vectors allowed); unknown text is ignored. The example
directories build the parameter file `inputpar.txt` and launch the code with

```bash
mpirun -np 4 ../bin/sem2d $(cat inputpar.txt)
```

**Parallelization is over shots:** each MPI process handles exactly one shot.
Process `iproc` takes the `(iproc+1)`-th source (and the receivers that follow
it) from the acquisition file, so run with `-np` equal to the number of shots.
During FWI, gradients are summed across processes with `MPI_Allreduce`.

### Modes

| `mode` | Task                     | Status                                        |
|--------|--------------------------|-----------------------------------------------|
| 0      | forward modelling        | implemented (`do_modeling`)                   |
| 1      | FWI for medium parameters| implemented (`do_fwi` + `fg_fwi`)            |
| 2      | RTM (time domain)        | placeholder — `do_rtm` is an empty stub       |
| 3      | FWI source inversion     | placeholder — `do_lsrtm` is an empty stub     |
| 4      | output one FWI gradient  | implemented (one f/g evaluation, then stop)   |

### Input files

* **acquisition file** (`acquifile`, ASCII): one line per point,
  `z x y xx yy isreceiver`, where `isreceiver=1` marks a receiver and
  `isreceiver=0` marks a source line. Each source line starts a new shot
  block, terminated by the next source line; the receivers after a source
  line belong to that shot.
* **models** (`vpfile`, `vsfile`, `rhofile`): native-endian 32-bit float
  binaries of size `n1 * n2` (`n1` = z samples, `n2` = x samples, row-major
  with z fastest). They are given on a FD grid and resampled internally onto
  the SEM mesh (`mesh_proj`).
* **wavelet** (`wltfile`): `nt` floats, e.g. a Ricker wavelet generated with
  `suwaveform type=ricker1 dt=... ns=... fpeak=... | sustrip > fricker.bin`.
* **topography** (`topofile`): currently a stub — the topography reading is
  disabled in `sim_init` and the file is (over)written with a flat surface;
  curved topography is not active in this version.

### Parameter reference

Simulation (with defaults):

| Parameter    | Default            | Meaning                                            |
|--------------|--------------------|----------------------------------------------------|
| `mode`       | 0                  | task selector, see table above                     |
| `n1`,`n2`    | required           | input FD model size (z, x)                         |
| `d1`,`d2`    | required           | input FD grid spacing (z, x)                       |
| `ne1`,`ne2`  | 60, 64             | number of SEM elements in z and x                  |
| `N`          | 4                  | polynomial order (N+1 GLL points per element)      |
| `nt`,`dt`    | 600, 0.001         | number of time steps, temporal sampling            |
| `freqmax`    | required           | maximum frequency (~2.5*f0 for a Ricker wavelet)   |
| `cflmax`     | 0.4                | CFL limit checked at start-up                      |
| `freesurf`   | 1                  | 1 = free surface at the top, 0 = absorbing         |
| `idat_vz`,`idat_vx` | 1, 1         | record (and, in FWI, read) vz / vx data            |
| `acquifile`, `vpfile`, `vsfile`, `rhofile`, `wltfile`, `topofile` | required | input files |

Domain: `zmin`=0, `zmax`=`zmin+(n1-1)*d1`, `xmin`=0, `xmax`=`xmin+(n2-1)*d2`
(overrides available).

Source: point forces `isrc_vz`=1, `isrc_vx`=0; moment tensor components
`isrc_mzz`,`isrc_mxx`,`isrc_mzx` = 0 with strengths `mzz`,`mxx`,`mzx` = 0.

FWI (modes 1 and 4):

| Parameter    | Default            | Meaning                                            |
|--------------|--------------------|----------------------------------------------------|
| `idxpar`     | required           | parameterization vector: 0=rho, 1=vp, 2=vs         |
| `niter`      | 50                 | maximum l-BFGS iterations                          |
| `nls`        | 5                  | maximum line searches per iteration                |
| `npair`      | 5                  | l-BFGS memory length                               |
| `tol`        | 1e-8               | stop when fk < tol*f0                              |
| `c1`,`c2`    | 1e-4, 0.9          | Wolfe condition constants (Nocedal)                |
| `bound`      | 0                  | 1 = clip parameters to [`minpar`,`maxpar`]         |
| `minpar`,`maxpar` | required if bound=1 | lower/upper bounds, same length as `idxpar`    |
| `nc`         | log2(nt)           | number of checkpoints (optimal default)            |
| `dr`         | 8                  | gradient decimation ratio (CFL→Nyquist); `nt % dr` must be 0 |

Data weighting / muting (FWI; mimics SU `sumute`):

| Parameter    | Default            | Meaning                                            |
|--------------|--------------------|----------------------------------------------------|
| `dxwdat`,`xwdat` | required       | spatial data weights: sample weights every `dxwdat` m in x |
| `muteopt`    | 0                  | 0 none, 1 front mute, 2 tail mute, 3 both          |
| `ntaper`     | 0                  | cosine taper length for the mute                   |
| `xmute1`,`tmute1` | –            | mute curve (offset, time) for the front mute       |
| `xmute2`,`tmute2` | –            | mute curve (offset, time) for the tail mute        |

### Output files

* modelling (`mode=0`): synthetic data `dat_vz%04d` / `dat_vx%04d` per shot
  (binary, `nt*nrec` floats, indexed by process rank); a wavefield snapshot
  `uz.bin`/`ux.bin` (on the FD grid, written at step 500 by process 0).
* FWI (`mode=1`): `iterate.txt` (misfit history), `param_final` and
  `gradient_final` (log-scaled model/gradient), and the single-parameter
  gradients `grho.bin`, `gvp.bin`, `gvs.bin` on the SEM grid after every
  accepted iteration.
* gradient dump (`mode=4`): as above plus `gradient_rho_preco`,
  `gradient_vp_preco`, `gradient_vs_preco` after depth preconditioning.
* `data_weights.bin` (process 0): the data weighting actually applied.

### Quick start

```bash
cd src && make && cd ..

# 1) forward modelling (edit run_fwd/run.sh first if needed)
cd run_fwd
bash run.sh       # generates wavelet + inputpar.txt, runs sem2d
# results: dat_vz0000, dat_vx0000, uz.bin, ux.bin

# 2) inversion using the modelled data as observations
cd ../run_fwi
#   copy the modelled data here as dat_vz0000, dat_vx0000, ...
bash run.sh       # results: iterate.txt, param_final, gvp.bin, ...
```

-------------------------------------------------------------------------------

## Known limitations of this version

* 2D only (the original 3D ambition is not present in this code base);
* observed data are read in the native binary format `dat_vz%04d`/`dat_vx%04d`
  only (the `idat_su` switch is parsed but unused);
* RTM (`mode=2`) and source inversion (`mode=3`) are empty placeholders; the
  frequency-domain source inversion routine `invert_source()` exists in
  `src/invert_source.c` but is not reached by the current dispatch in
  `main.c`;
* topography is forced flat (see `topofile` above).
