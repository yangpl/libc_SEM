# libc_SEM: 2D elastic spectral-element modeling and FWI

`libc_SEM` is a C/MPI research code for 2D elastic P–SV wave propagation and
full-waveform inversion (FWI). It uses Gauss–Lobatto–Legendre (GLL) spectral
elements, explicit time stepping, and a discrete adjoint for gradients with
respect to density, P-wave velocity and S-wave velocity.

**Status recorded: 2026-11-14.** The numerical repair stage and first forward
accuracy/multishot benchmark stage are complete. The discrete forward/adjoint
implementation passes its regression suite. Analytic homogeneous references
and a four-shot joint Vp/Vs inversion now provide additional physical and
recovery evidence. A joint Vp/Vs template with an input nonflat free surface is
also available in `run_fwi`. Independent topographic accuracy and harder
acquisition/noise tests remain necessary before publication claims are supported.

## Current status

| Component | Current implementation and evidence |
|---|---|
| Elastic forward solver | 2D isotropic P–SV, polynomial orders `N=2..6`, diagonal mass, explicit drift–kick–drift stepping, free or absorbing top boundary |
| Geometry | Structured quadrilateral mesh with flat or input nonflat free surface (`topography=1`); shifted-origin projection, nonflat discrete gradients and replay tested |
| FWI | Discrete derivatives for `rho`, `vp`, `vs`, including GLL quadrature, mass and absorbing-boundary contributions; logarithmic inversion parameters |
| Optimization | L-BFGS; Wolfe search without bounds, projected Armijo search with bounds; optional positive depth preconditioning of search directions |
| Checkpointing | Binomial scheduling; replay and gradients agree bit for bit with full storage in the regression cases |
| Parallelism | One shot per MPI rank; objectives and gradients summed across ranks; two-rank summation and four distinct training shots tested |
| Approximate acceleration | Gradient decimation and expanding computation regions are available but disabled by the verified defaults |
| Viscoelasticity | Separate forward demo with relaxation mechanisms and nonflat geometry; not integrated into main FWI |
| RTM and source inversion | Modes 2 and 3 dispatch to unfinished placeholders; do not use them as working workflows |

The repair stage fixed model interpolation, repeated mass assembly, checkpoint
bounds and replay timing, gradient consistency, optimizer initialization and
rollback, acquisition/data edge cases, and missing final-iteration logging.
Builds are now incremental and track header dependencies.

Validation performed with single-precision wavefields/model parameters:

- Sanitizer and optimized regression runs passed.
- Projection errors were below `2e-6` in the analytic test fields.
- Time-step transpose dot-product errors were below `3e-8`.
- Density, Vp, Vs and joint perturbations showed second-order Taylor remainders;
  the best centered finite-difference error was below 0.12% across tested cases.
- Small bounded and unbounded inversions reduced the objective to approximately
  5.2% of its initial value after three updates.
- A regenerated first-shot experiment on the supplied 141×141 heterogeneous
  model reduced the objective from `0.3552883` to `0.2158547` after three updates
  (39.2%). Global unweighted SEM-node relative Vp RMS error changed from 6.677%
  to 6.597%. This is a workflow check, not a converged survey inversion.
- Independent homogeneous point-force traces agree with the analytic elastic
  Green tensor to 0.228% combined relative L2 error on the finest tested mesh.
  A plane-pulse time sweep shows orders 2.003 and 2.015. Normal-incidence
  free-surface/absorbing-boundary profile errors are below 0.067%.
- Four-shot, 20-update joint Vp/Vs inversion using finer-mesh observations
  reduced the objective by 99.84%. Physical-area model errors fell from
  1.757% to 0.784% (Vp) and 1.726% to 0.654% (Vs). Two held-out shots' relative
  data residual fell from 25.164% to 1.414%. This is a noise-free synthetic
  with surrounding illumination; recovered models still show node-scale artifacts.

See [numerical validation](doc/numerical_validation.md) for the discrete-adjoint
derivation, exact test scope and remaining work. The small regression meshes
test algebraic consistency; they are not dispersion-converged physical references.

## Directory layout

| Directory | Contents |
|---|---|
| `src/` | Main solver, discrete adjoint, checkpointing, optimization and Makefile |
| `include/` | Simulation, acquisition and optimization structures |
| `bin/sem2d` | Main executable produced by the build |
| `tests/` | Analytic, replay, transpose, Taylor, optimizer and MPI regression checks |
| `benchmarks/` | Independent forward references, reproducible multishot experiment, retained reports and figures |
| `run_fwd/` | Supplied forward-modeling inputs, SU-based example script and visualization |
| `run_fwd_topo/` | Topographic forward example and visualization, using `topography=1` |
| `run_fwi/` | Supplied models and a direct shell script for joint Vp/Vs FWI with topography |
| `run_topo/` | Larger legacy example; its name does **not** imply working topographic FWI |
| `demo_checkpointing/` | Standalone checkpoint-scheduling demo |
| `demo_sem2d_viscoelastic/` | Separate viscoelastic forward demo |
| `doc/` | Validation notes, SEM tutorial notes and references |

The standalone demos are separate programs and are not covered by the main
solver's regression results.

## Requirements and build

The main executable requires a C compiler, GNU Make, an MPI implementation with
`mpicc`, and FFTW3 development headers/libraries. The default build uses GCC-style
flags and links FFTW3, MPI, the math library and OpenMP support. MPI parallelism
is over shots; linking OpenMP does not provide domain decomposition.

Python 3 and NumPy are needed for the regression suite and the output-reading
examples below. The current regression launcher uses OpenMPI's `--oversubscribe`
option for its two-rank test. Seismic Unix (SU) is optional: the legacy `run.sh`
scripts use it, but the quick start below does not.

Run from the repository root:

```bash
make -C src -j2
```

This produces `bin/sem2d`. The CMake build from the remote repository is also
available:

```bash
cmake -S . -B build -DCMAKE_C_COMPILER=mpicc -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
```

Both builds produce `bin/sem2d`. To select Make compiler/flags explicitly:

```bash
make -C src clean
make -C src -j2 CC=mpicc CFLAGS='-O2 -g -Wall'
```

`make clean` removes build objects, dependency files and `bin/sem2d`; it does not
remove models or simulation results. Rebuild cleanly when changing compiler or
compiler flags.

## Run the regression suite

From the repository root:

```bash
python3 tests/run_tests.py
```

The suite compiles current sources and generates its inputs in a temporary
directory. It requires no SU and ends with:

```text
All SEM numerical regression tests passed.
```

AddressSanitizer and UndefinedBehaviorSanitizer are enabled by default. MPI runs
disable leak detection for runtime-owned allocations; non-MPI kernel checks keep
it enabled. To test an optimized build without sanitizers:

```bash
TEST_CFLAGS='-O2 -g' python3 tests/run_tests.py
```

## Run forward accuracy and multishot benchmarks

These additional experiments require NumPy, SciPy and Matplotlib. From the
repository root:

```bash
python3 benchmarks/accuracy.py
python3 benchmarks/multishot.py --iterations 20
```

They build the solver, generate all inputs, run the experiments, and write
metrics, plots, logs and provenance under `benchmarks/runs/accuracy` and
`benchmarks/runs/multishot`. Existing output directories are refused; use
`--output PATH` for another run. The multishot launcher uses six local MPI
ranks for observations/predictions and four for inversion. Allow several minutes.

See the [benchmark guide](benchmarks/README.md) for reference equations,
sampling conventions, acceptance checks and analysis commands. Completed
results: [forward accuracy](benchmarks/results/accuracy/REPORT.md) and
[multishot Vp/Vs](benchmarks/results/multishot/REPORT.md).

## Joint Vp/Vs inversion with topography

Run the template from the repository root:

```bash
./run_fwi/run.sh
```

Edit [run.sh](run_fwi/run.sh) directly to set the surface, acquisition, sampling
and optimizer parameters. Its embedded Python block creates input files; the
shell runs `make` and both MPI solver commands. The default uses four shots,
45 receivers per shot, a sinusoidal free surface, and 50 joint Vp/Vs updates
with fixed density. Outputs go to `run_fwi/results/`.

For a short run, set `niter=3` and `run_dir=./results_short` directly in `run_fwi/run.sh`, then run the script normally.

See the [run_fwi guide](run_fwi/README.md) for custom inputs and output formats.
The template uses `topography=1 freesurf=1 computing_box=0 dr=1`, with no
regularization.

## Quick start: regenerate data and invert one shot

This example uses the supplied models, acquisition and source wavelet as inputs,
but creates **new observations** with the repaired solver. Historical `dat_*`
files and inversion outputs should not be treated as results of the repaired
implementation.

Use Bash, start in the repository root, and run the following block. It creates
an isolated scratch directory and uses only the first acquisition shot. Vp is
inverted; Vs and density are held at their supplied true values.

```bash
repo_dir="$PWD"
run_dir=$(mktemp -d)

cp run_fwd/acqui.txt run_fwd/fricker.bin "$run_dir/"
cp run_fwi/models/rho.bin run_fwi/models/vs.bin "$run_dir/"
cp run_fwi/models/vp.bin "$run_dir/vp_true.bin"
cp run_fwi/models/vp_init.bin "$run_dir/vp_init.bin"

cat > "$run_dir/common.par" <<PAR
n1=141
n2=141
d1=5
d2=5
ne1=25
ne2=25
N=4
nt=2000
dt=0.0005
freqmax=20
freesurf=1
computing_box=0
idat_vz=1
idat_vx=1
acquifile=$run_dir/acqui.txt
rhofile=$run_dir/rho.bin
vsfile=$run_dir/vs.bin
wltfile=$run_dir/fricker.bin
topofile=topo.txt
PAR

cd "$run_dir"
mapfile -t common_args < common.par

# Generate observations from the true model.
mpirun -np 1 "$repo_dir/bin/sem2d" "${common_args[@]}" \
  mode=0 vpfile="$run_dir/vp_true.bin" > forward.log 2>&1

# Invert Vp from the supplied initial model using those observations.
mpirun -np 1 "$repo_dir/bin/sem2d" "${common_args[@]}" \
  mode=1 vpfile="$run_dir/vp_init.bin" idxpar=1 \
  niter=3 nls=20 npair=5 bound=0 preco=0 dr=1 \
  dxwdat=100 xwdat=0,0.3,0.7,1,1 muteopt=0 > fwi.log 2>&1

cat iterate.txt
printf 'Results directory: %s\n' "$run_dir"
```

The output directory contains `forward.log`, `fwi.log`, regenerated `dat_vz0000`
and `dat_vx0000`, `iterate.txt`, `param_final` and `gradient_final`. Copy the
scratch directory to a permanent location if you want to retain the experiment.
For longer runs, change `niter`; three updates only check that the workflow works.
Each new run in the same directory overwrites its corresponding output files.

### Evaluate one gradient

Continue in the same Bash session after the quick start. Use a separate output
directory so the diagnostic does not replace the inversion's final model:

```bash
mkdir gradient
cp dat_vz0000 dat_vx0000 gradient/
(
  cd gradient
  mpirun -np 1 "$repo_dir/bin/sem2d" "${common_args[@]}" \
    mode=4 vpfile="$run_dir/vp_init.bin" idxpar=0,1,2 dr=1 preco=1 \
    dxwdat=100 xwdat=0,0.3,0.7,1,1 muteopt=0 > gradient.log 2>&1
)
```

Mode 4 writes the unscaled objective gradient in logarithmic parameters to
`gradient_final`, the corresponding log model to `param_final`, and physical
parameter gradients to `grho.bin`, `gvp.bin`, `gvs.bin`. With `preco=1`, separate
`gradient_*_preco` files are also written for the selected parameters. It does
not produce an iteration history or precondition the raw objective gradient.

### Use the legacy scripts

`run_fwd/run.sh` uses SU to generate a wavelet and models the first shot with
`-np 1`. `run_topo/run.sh` also creates/overwrites homogeneous model files;
its setup is separate from the heterogeneous quick-start example above.
`run_fwi/run.sh` now generates its own topographic acquisition and runs both
forward modeling and joint Vp/Vs inversion directly with four MPI ranks.

## Run multiple shots

Each MPI rank handles exactly one shot. Rank 0 uses the first source block,
rank 1 the second, and so on. The current implementation has no loop distributing
many shots over a smaller pool of ranks.

For a complete survey, use the same acquisition ordering and a process count
equal to its number of shots for both forward modeling and inversion. In the
quick-start scratch directory, count source blocks with:

```bash
awk '$6 == 0 {n++} END {print n+0}' acqui.txt
```

The supplied `run_fwd/acqui.txt` contains 23 shots. To run all of them, repeat the
forward and FWI commands in a **new experiment directory**, replacing `-np 1`
with `-np 23`. Generate every `dat_vz0000` through `dat_vz0022` and the matching
horizontal-component files before inversion. Each rank holds its own model,
wavefields and checkpoints, so provide enough memory and MPI slots.

Using fewer ranks selects only the first shots; it does not eventually process
the remainder. Asking for more ranks than available shots is an error. MPI launch
options for nodes/slots depend on your installation or cluster scheduler.

## Parameters and input formats

Parameters use SU-style `key=value` arguments; vectors are comma-separated.
The executable resolves relative paths against the directory where it runs.
Give each parameter once. For custom parameter files, one `key=value` per line
without comments or blank lines works with the `mapfile` approach above.
The legacy scripts instead use whitespace-split `$(cat inputpar.txt)`.

### Modes

| `mode` | Behavior |
|---|---|
| `0` | Forward modeling; writes synthetic observations |
| `1` | Medium-parameter FWI |
| `4` | One objective/gradient evaluation |
| `2`, `3` | Unfinished RTM/source-inversion dispatch; not operational |

### Simulation parameters

| Parameter | Default | Meaning |
|---|---|---|
| `n1`, `n2` | Required | Regular input-model samples in z and x |
| `d1`, `d2` | Required | Input-model spacing in z and x |
| `ne1`, `ne2` | `60`, `64` | SEM element counts in z and x |
| `N` | `4` | Polynomial order; supported values 2–6 |
| `nt`, `dt` | `600`, `0.001` | Time steps and time interval |
| `itcheck` | `500` | Zero-based step index for the mode 0 snapshot; choose an index below `nt` |
| `freqmax` | Required | Highest relevant source frequency; approximately 2.5 times the Ricker peak frequency |
| `cflmax` | `0.4` | Maximum permitted CFL number |
| `freesurf` | `1` | Free top surface; `0` applies the absorbing boundary at the top |
| `computing_box` | `0` | Full domain; `1` enables the approximate expanding computation region |
| `idat_vz`, `idat_vx` | `1`, `1` | Record/read vertical and horizontal **displacement**, despite legacy names |
| `isrc_vz`, `isrc_vx` | `1`, `0` | Vertical/horizontal point-force switches |
| `acquifile`, `vpfile`, `vsfile`, `rhofile`, `wltfile` | Required | Acquisition, physical models and wavelet |
| `topography` | `0` | `1`: read a fixed nonflat free surface from `topofile`; requires `freesurf=1 computing_box=0` |
| `topofile` | Required | With `topography=1`: read-only ASCII `z x` samples with increasing x covering the domain. With `topography=0`: overwritten with generated flat-surface coordinates |

Domain defaults are `zmin=xmin=0`, `zmax=zmin+(n1-1)*d1`, and
`xmax=xmin+(n2-1)*d2`; these can be overridden. Use consistent units for geometry,
velocity, time and density, conventionally m, m/s, s and kg/m³.
`freqmax` is used for resolution diagnostics; it does not filter the wavelet or
data or implement multiscale inversion. The points-per-wavelength value is
printed but not enforced, so choose the mesh using a convergence study.
The default source is a vertical point force. Moment-tensor source code also
exists, but it is not covered by the present regression suite.

**Acquisition:** an ASCII file with six numeric columns per row:

```text
z x y xx yy isreceiver
```

Do not put that header in the actual file. Use `isreceiver=0` for a source,
followed by its receiver rows with `isreceiver=1`. The next source starts the
next shot. For the unused coordinates/auxiliary columns in this 2D workflow,
use zeros. For example, one source and two receivers:

```text
100 350 0 0 0 0
50 150 0 0 0 1
50 550 0 0 0 1
```

**Models:** native-endian float32, `n1*n2` values, with z fastest. A NumPy array
of shape `(n2, n1)` written using `array.astype(np.float32).tofile(...)` has the
expected ordering. These regular-grid models are interpolated to the SEM mesh.
Models must have finite `rho > 0` and `vp > vs > 0`; the main code is elastic,
not an acoustic/water-domain implementation.

**Wavelet:** native-endian float32, `nt` values sampled at `dt`. The quick start
copies the supplied `fricker.bin`; custom wavelets must match the chosen time
sampling. Example generation with NumPy:

```python
import numpy as np
nt, dt, f0 = 2000, 0.0005, 8.0
q = (np.pi * f0 * (np.arange(nt) * dt - 1.0 / f0))**2
((1.0 - 2.0*q) * np.exp(-q)).astype(np.float32).tofile("fricker.bin")
```

**Observed data:** one native-endian float32 file per shot and enabled component,
`dat_vz%04d` / `dat_vx%04d`, with shape `(nrec, nt)` and time fastest. There are no
trace headers. `idat_su` is parsed but does not enable SU-format input.

### Inversion parameters

| Parameter | Default | Meaning |
|---|---|---|
| `idxpar` | Required | Ordered parameter list: `0=rho`, `1=vp`, `2=vs`; no duplicates |
| `niter` | `50` | Maximum accepted optimization updates |
| `nls` | `5` | Maximum trial evaluations per line search; examples use `20` |
| `npair` | `5` | L-BFGS history length |
| `tol` | `1e-8` | Relative objective stopping threshold |
| `c1`, `c2` | `1e-4`, `0.9` | Line-search constants; bounded search uses projected Armijo |
| `bound` | `0` | Enable parameter clipping with `1` |
| `minpar`, `maxpar` | Required if bounded | Positive physical-unit bounds, in exactly the `idxpar` order |
| `preco` | `0` | Enable positive depth preconditioning of search directions |
| `dr` | `1` | Gradient sampling interval; positive, divides `nt`; greater than 1 is approximate |
| `nc` | Rounded `log2(nt)`, clamped to `[1,nt/dr]` | Checkpoint slots; must satisfy `1 <= nc <= nt/dr` |
| `dxwdat`, `xwdat` | Required | Offset-weight table: weights at offsets `0, dxwdat, 2*dxwdat, ...`; last value extrapolated |
| `muteopt` | `0` | No mute; `1` front, `2` tail, `3` both |
| `ntaper` | `0` | Cosine taper length in samples |
| `xmute1`, `tmute1` | Required for front mute | Offset/time pairs defining the front mute |
| `xmute2`, `tmute2` | Required for tail mute | Offset/time pairs defining the tail mute |

For example, `idxpar=1,2 bound=1 minpar=1400,500 maxpar=3500,2000` requests Vp
and Vs inversion with corresponding bounds. Supply a suitable initial `vsfile`
as well as `vpfile` for that experiment. Parameters absent from `idxpar` remain
fixed at their input values. Use increasing offset coordinates in mute tables.

The unscaled discrete objective is
`0.5 * sum((wdat * (synthetic - observed))^2)`, without a time-quadrature factor.
Mode 1 multiplies both objective and gradient by one fixed factor determined at
the initial model; mode 4 leaves them unscaled. Use normalized `fk/f0` when
comparing convergence within a run. Bound clipping with projected Armijo is
not a full L-BFGS-B implementation.

Use `dr=1 computing_box=0` for baseline validation. Increasing `dr` changes the
gradient approximation. Enabling `computing_box` can change the propagation
operator and introduces model-dependent region selection. Measure these errors
before trading accuracy for speed. `nc=nt` with `dr=1` gives a full-storage
reference but can require substantial memory.

## Read the outputs

| File | Meaning |
|---|---|
| `dat_vz%04d`, `dat_vx%04d` | Mode 0 synthetic displacement data, one file per rank/component |
| `uz.bin`, `ux.bin` | Mode 0 snapshots projected onto the input regular grid, written by rank 0 at `itcheck` (default 500); absent if that index is outside the recording |
| `iterate.txt` | Mode 1 initial state and every accepted update, including the final update |
| `param_final` | Accepted model in **logarithmic parameters on the SEM grid**, concatenated in `idxpar` order; mode 4 writes its evaluated model |
| `gradient_final` | Gradient with respect to those log parameters; includes the fixed objective scaling in mode 1; never depth-preconditioned |
| `grho.bin`, `gvp.bin`, `gvs.bin` | Physical-parameter gradients at the most recent valid evaluation, which can be a trial model; not necessarily the accepted final model |
| `gradient_rho_preco`, `gradient_vp_preco`, `gradient_vs_preco` | Mode 4 preconditioned diagnostic vectors for selected parameters when `preco=1` |
| `data_weights.bin` | Rank 0's data weights, shape `(nrec, nt)` |
| File named by `topofile` | Input surface, preserved with `topography=1`; generated flat-surface output with `topography=0` |

For the quick start (`idxpar=1`, `N=4`, `ne1=ne2=25`), read the final Vp model
from the experiment directory:

```python
import numpy as np
N, ne1, ne2 = 4, 25, 25
ng1, ng2 = ne1*N + 1, ne2*N + 1
log_parameters = np.fromfile("param_final", dtype=np.float32).reshape(1, ng2, ng1)
vp_sem = np.exp(log_parameters[0])
print("SEM shape (x, z):", vp_sem.shape)
print("Vp range:", vp_sem.min(), vp_sem.max())
```

For `idxpar=0,1,2`, reshape to `(3, ng2, ng1)`; the blocks are rho, Vp and Vs.
SEM nodes have nonuniform GLL spacing within each element. `param_final` cannot
be passed directly as a regular-grid `vpfile`: exponentiate the appropriate
block and interpolate it back to the intended input grid first.

To read one gather, set `nrec` to that shot's receiver count:

```python
nt, nrec = 2000, 135  # first shot of the supplied quick-start acquisition
uz = np.fromfile("dat_vz0000", dtype=np.float32).reshape(nrec, nt)
```

## Troubleshooting and remaining work

| Symptom | Check |
|---|---|
| Missing `mpicc`, `mpi.h` or FFTW3 | Install the MPI/compiler and FFTW3 development packages; make sure `mpicc` matches the MPI launcher |
| MPI reports insufficient slots | Request the needed scheduler resources or appropriate local MPI launch options; reducing ranks also reduces the selected shots |
| Missing/short observed-data file | Generate data for every selected rank; verify receiver count, `nt`, enabled components and binary float32 layout |
| CFL failure or invalid initial model | Check grid spacing, GLL order and velocities; reduce `dt` and regenerate matching wavelets/data; ensure positive density and `vp > vs > 0` |
| Line search stops | Inspect `fwi.log`, bounds, source/data units and the initial model; start with `dr=1 computing_box=0`; more line-search trials alone do not resolve cycle skipping |
| No snapshot file | Set `itcheck` to an index below `nt`; the default snapshot index is 500 |
| Unexpected topography behavior | Use `topography=1 freesurf=1 computing_box=0`; supply increasing `z x` samples covering the domain; check the acquisition against the surface sampled at element boundaries |

The next publication-oriented stages are:

1. Independently validate the newly enabled nonflat free-surface propagation,
   then evaluate longer joint Vp/Vs inversions with topographic acquisition.
2. Extend the current analytic checks to oblique free-surface conversion,
   Rayleigh waves, corner/absorbing-boundary reflections and heterogeneous media.
3. Extend the multishot baseline to limited aperture, noise/source uncertainty,
   harder initial models and independent-solver observations. The current
   template cross-talk diagnostic does not establish general identifiability.
4. Accuracy–memory–runtime studies for checkpoint budgets, gradient decimation
   and expanding computation regions against the verified baseline.
5. Attenuation and its memory-variable adjoint if required by the research question.

The main program remains 2D, single precision and elastic. Nonflat free-surface
FWI has discrete consistency and workflow checks, but no independent physical
accuracy validation yet. Viscoelastic FWI, general shot scheduling, operational
RTM/source estimation and publication-level performance claims are not established.

## References and author

1. Komatitsch, D., and Vilotte, J.-P. The spectral element method: An efficient
   tool to simulate the seismic response of 2D and 3D geological structures.
   *Bulletin of the Seismological Society of America*, 88(2), 368–392.
2. Komatitsch, D., and Tromp, J. Introduction to the spectral element method for
   three-dimensional seismic wave propagation. *Geophysical Journal International*,
   139(3), 806–822.
3. Yang, P., Brossier, R., Métivier, L., and Virieux, J. Wavefield reconstruction
   in attenuating media: a checkpointing-assisted reverse-forward simulation
   method. *Geophysics*, 2016.

The [SEM tutorial notes](doc/sem_notes.pdf) provide background derivations;
[numerical_validation.md](doc/numerical_validation.md) describes the repaired
discrete implementation.

Copyright (c) Pengliang Yang, 2018, Université Grenoble Alpes, France;
updated 2023, Harbin Institute of Technology, China.
updated 2026, Laoshan Laboratory, China

Homepage: https://yangpl.wordpress.com

Email: ypl.2100@gmail.com
