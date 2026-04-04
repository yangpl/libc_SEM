# demo_sem2d_viscoelastic

Small standalone C demo for 2D viscoelastic wave propagation with the spectral element method (SEM).

## What It Does

The code in [main.c](/home/pyang/Documents/libc_SEM/demo_sem2d_viscoelastic/main.c) builds a 2D SEM mesh with sinusoidal topography, initializes a homogeneous elastic/viscoelastic model, computes constant-Q relaxation coefficients with a bundled L-BFGS least-squares fit, and advances the wavefield in time.

The current setup is hardcoded in source:

- Domain: `x = 0..3200 m`, `z = 0..3000 m`
- Time steps: `nt = 600`
- Time step size: `dt = 0.0011 s`
- Polynomial degree: `N = 4`
- Elements: `ne1 = 60`, `ne2 = 64`
- Background model: `vp = 3000 m/s`, `vs = vp / 1.732`, `rho = 2700 kg/m^3`
- Source: Ricker wavelet with dominant frequency `10 Hz`

## Files

- [main.c](/home/pyang/Documents/libc_SEM/demo_sem2d_viscoelastic/main.c): main simulation driver and time stepping loop
- [mesh_proj.c](/home/pyang/Documents/libc_SEM/demo_sem2d_viscoelastic/mesh_proj.c): projection between SEM mesh and regular FD-style output grid
- [gll.c](/home/pyang/Documents/libc_SEM/demo_sem2d_viscoelastic/gll.c): Gauss-Lobatto-Legendre points, weights, and Lagrange derivatives
- [lsq.c](/home/pyang/Documents/libc_SEM/demo_sem2d_viscoelastic/lsq.c): constant-Q least-squares setup
- [lbfgs.c](/home/pyang/Documents/libc_SEM/demo_sem2d_viscoelastic/lbfgs.c): bundled L-BFGS optimizer
- [cstd.c](/home/pyang/Documents/libc_SEM/demo_sem2d_viscoelastic/cstd.c), [cstd.h](/home/pyang/Documents/libc_SEM/demo_sem2d_viscoelastic/cstd.h): allocation and utility helpers
- [Makefile](/home/pyang/Documents/libc_SEM/demo_sem2d_viscoelastic/Makefile): build rules
- [visualize_result.py](/home/pyang/Documents/libc_SEM/demo_sem2d_viscoelastic/visualize_result.py): plot the FD-grid outputs and the curved SEM mesh outputs

## Build

The project builds as a normal C program:

```bash
make
```

By default the `Makefile` uses:

```make
CC=cc
```

If you prefer a different compiler, override it when building:

```bash
make CC=gcc
```

## Run

Run the generated executable from this directory:

```bash
./main
```

The demo is single-process. It does not require `mpirun`.

## Output Files

The program writes:

- `topo.txt`: topography profile used to define the curved mesh
- `uz.bin`: vertical displacement projected onto a regular `501 x 501` grid near the end of the run
- `ux.bin`: horizontal displacement projected onto the same regular grid
- `uzux.txt`: text export of SEM node coordinates and displacement values

The repository already contains sample output files from a previous run.

## Visualize

Use the bundled plotting script:

```bash
python3 visualize_result.py
```

This writes `viscoelastic_overview.png` in the demo directory.

The script produces four panels:

- `uz` on the regular FD output grid
- `ux` on the regular FD output grid
- `uz` on the true curved SEM mesh from `uzux.txt`
- `ux` on the true curved SEM mesh from `uzux.txt`

Topography is handled explicitly:

- for `uz.bin` and `ux.bin`, values above the surface from `topo.txt` are masked
- for `uzux.txt`, the wavefield is plotted on the physical curved mesh using triangulation

## Notes

- Most simulation parameters are hardcoded in [main.c](/home/pyang/Documents/libc_SEM/demo_sem2d_viscoelastic/main.c); there is no runtime parameter parser yet.
- The demo no longer depends on MPI and runs as a single-process executable.
- The default FD output grid written by the code is `501 x 501`, covering `x = 0..3200 m` and `z = 0..3000 m`.
