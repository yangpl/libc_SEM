# Joint Vp/Vs FWI with topography

Edit and run [run.sh](run.sh). It directly builds the C solver, generates the
surface/acquisition/wavelet, runs forward modeling with MPI, and runs joint
Vp/Vs inversion with MPI. The short embedded Python block only creates inputs.
The standard workflow needs no JSON configuration or Python launcher.

From the repository root:

```bash
./run_fwi/run.sh
```

Or from this folder: `./run.sh`. Requirements: MPI, FFTW, a C compiler, Make,
Python and NumPy. Seismic Unix and Matplotlib are not needed.

The default is **four shots, 50 joint Vp/Vs updates, nonflat free surface,
fixed density, no regularization**. For a short run:

```bash
NITER=3 RUN_DIR=./results_short ./run_fwi/run.sh
```

`NPROC` overrides the shot/rank count. To use the Tapenade-generated adjoint
with this same template, run `NITER=3 bash src_tapenade/run_fwi.sh` from the repository
root. Its default output directory is `src_tapenade/results/`; see the
[Tapenade guide](../src_tapenade/README.md). `SEM_SOURCE` and `SEM_BINARY`
can also select an alternative source directory and executable directly.

Relative `run_dir` paths are resolved inside `run_fwi`. The script refuses an
existing output directory to preserve previous results. Choose another name
for another run. The default output is `run_fwi/results/`.

## Edit the experiment

Settings are directly in `run.sh`:

- The first block sets shot count, iteration count, time sampling and mesh size.
- The Python block creates a sinusoidal surface of depth 10–40 m, four source
  positions between x=100 and 600 m, and 45 receivers per shot between x=75 and
  625 m. Source/receiver burial is 10/5 m below the represented surface.
- The `common.par` block sets `topography=1 freesurf=1 computing_box=0`, source
  and receiver components, and `freqmax` (use approximately 2.5 times `fpeak`).
- The forward block uses `models/vp.bin`, `models/vs.bin` and `models/rho.bin`.
- The inversion block uses **both** `models/vp_init.bin` and `models/vs_init.bin`,
  with `idxpar=1,2`. Bounds are in Vp,Vs order. Density remains `models/rho.bin`.
- The two `mpirun` lines are the actual solver invocations. Adjust launcher
  options there for your cluster. The default uses OpenMPI `--oversubscribe`.

Models are native float32 arrays with shape `(n2,n1)`, z fastest. The supplied
models are 141×141 with 5 m spacing. The default SEM mesh has 25×25 elements,
order N=4. The source is an 8 Hz Ricker force; nt=2500, dt=0.0004 s.

To use measured topography, replace the surface generation in the Python block
with your samples. `topo.txt` must contain **z x** pairs, sorted in increasing x,
covering the horizontal domain; depth is positive downward and must satisfy
`zmin <= z < zmax`. The solver resamples the surface at horizontal element
boundaries. Use that same resampled profile when positioning sources/receivers.
For this template the origins are zero. The solid extends down to a flat bottom;
there is no simulated air. The topography file is read without modification.

To use a measured survey, replace the acquisition-generation block with your
six-column `z x y xx yy isreceiver` rows: source (`0`) followed by its receivers
(`1`). Set `nshot` to the number of source blocks, because one MPI rank handles
one shot. All points must be on or below the represented surface. Use zero
burial for sources or receivers exactly on the surface.

Topography is fixed geometry, not an inversion parameter. The supported
nonflat case requires a free top and full-domain propagation; a sloping
absorbing top and expanding computation boxes are not supported by this option.

## Outputs

All generated files stay in the chosen result directory:

| File | Meaning |
|---|---|
| `topo.txt`, `acqui.txt`, `fricker.bin` | Actual generated inputs |
| `common.par`, `forward.par`, `inputpar.txt` | Shared, forward and inversion parameters |
| `forward.log`, `fwi.log` | Solver logs |
| `dat_vzNNNN`, `dat_vxNNNN` | Fresh observations, float32 `(nrec,nt)` displacement |
| `iterate.txt` | Initial state and accepted optimization updates |
| `param_final` | Concatenated log(Vp),log(Vs) on the SEM mesh |
| `gradient_final` | Log-parameter gradient at the accepted final model |

Read the default final model with:

```python
import numpy as np
vp, vs = np.exp(np.fromfile('results/param_final', np.float32).reshape(2, 101, 101))
```

These arrays use nonuniform GLL nodes and terrain-following depths. They cannot
be used as regular-grid model inputs without coordinate-aware interpolation.

## Plot models and convergence

Two independent scripts require NumPy and Matplotlib. From the repository root:

```bash
python3 run_fwi/plot_models.py
python3 run_fwi/plot_convergence.py
```

Both default to `run_fwi/results/`. To plot another run, supply its directory:

```bash
python3 run_fwi/plot_models.py run_fwi/results_short
python3 run_fwi/plot_convergence.py run_fwi/results_short
```

`plot_models.py` reads the true model paths from `forward.par`, the initial model
paths from `inputpar.txt`, and the surface and saved `param_final`. It projects
the true and initial models onto the actual GLL/topographic mesh and
exponentiates the saved log parameters. It saves `models.png` and `models.pdf`
with three columns (true, initial, inverted) and two rows (Vp, Vs), shared color limits per velocity,
and depth positive downward. Relative input paths are resolved from the run
directory, as in the solver. No model smoothing is applied.

`plot_convergence.py` reads accepted updates from `iterate.txt` and saves
`convergence.png` and `convergence.pdf`: normalized objective and gradient norm
against iteration. The objective includes the solver's fixed inversion scaling.
The scripts can be rerun while FWI is active to update the figures; the model
plot uses the latest saved model, and the convergence plot uses complete history
rows. These two files are written separately by the solver, so live plots are
not guaranteed to capture exactly the same update. If a model is being written
and its file is incomplete, rerun the model plot after the update finishes.
Neither script launches or interrupts the solver.

The former generic launcher/helper/configuration, duplicate legacy acquisition
and wavelet, and old generated outputs were removed from this folder. The
original model inputs are preserved. The old acquisition and wavelet also
exist byte-for-byte in `../run_fwd/`. A complete pre-cleanup archive is retained
outside the repository in `../libc_SEM_archives/` relative to the repository root.
The prior three-update topographic workflow check reduced the objective by
94.0%; independent physical validation of nonflat surface scattering remains
separate from the discrete-gradient checks.
