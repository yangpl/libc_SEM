# libc_SEM: 2D elastic spectral-element modeling and FWI

`libc_SEM` is a C/MPI research code for 2D elastic P–SV wave propagation and
full-waveform inversion (FWI). It uses Gauss–Lobatto–Legendre (GLL) spectral
elements, explicit time stepping, and a discrete adjoint for gradients with
respect to density, P-wave velocity and S-wave velocity.

**Status recorded: 2026-11-15.** The numerical repair stage and first forward
accuracy/multishot benchmark stage are complete. The discrete forward/adjoint
implementation passes its regression suite. Analytic homogeneous references
and a four-shot joint Vp/Vs inversion now provide additional physical and
recovery evidence. A joint Vp/Vs template with an input nonflat free surface is
also available in `run_fwi`. Independent topographic accuracy and harder
acquisition/noise tests remain necessary before publication claims are supported.

The [full-misfit Tapenade implementation](src_tapenade/README.md) in
`src_tapenade` uses the same L-BFGS-B optimizer outside the differentiated code
and differentiates the complete
elastic Vp/Vs misfit, including Tapenade's binomial checkpointing time loop.
Build it with `make -C src_tapenade`; the executable is `src_tapenade/sem2d`.
It owns its C sources and tests, shares only `include/` with `src`, and builds
without the `src/` directory present.
The complete [Tapenade guide and validation](#tapenade-full-misfit-ad-guide)
are included below, alongside the original solver documentation.

## Contents

- [Choose an implementation](#choose-an-implementation)
- [Key capabilities](#key-capabilities)
- [Current status](#current-status)
- [Directory layout](#directory-layout)
- [Requirements and build](#requirements-and-build)
- [Run the regression suite](#run-the-regression-suite)
- [Run forward accuracy and multishot benchmarks](#run-forward-accuracy-and-multishot-benchmarks)
- [Joint Vp/Vs inversion with topography](#joint-vpvs-inversion-with-topography)
  - [Elastic FWI demonstration](#elastic-fwi-demonstration)
- [Quick start: regenerate data and invert one shot](#quick-start-regenerate-data-and-invert-one-shot)
  - [Evaluate one gradient](#evaluate-one-gradient)
  - [Use the legacy scripts](#use-the-legacy-scripts)
- [Run multiple shots](#run-multiple-shots)
- [Parameters and input formats](#parameters-and-input-formats)
  - [Modes](#modes)
  - [Simulation parameters](#simulation-parameters)
  - [Inversion parameters](#inversion-parameters)
- [Read the outputs](#read-the-outputs)
- [Architecture of the main solver (`src`)](#architecture-of-the-main-solver-src)
- [Tapenade full-misfit AD guide](#tapenade-full-misfit-ad-guide)
  - [Tapenade build and run](#tapenade-build-and-run)
  - [Tapenade runtime call tree](#tapenade-runtime-call-tree)
  - [Tapenade optimizer and AD boundary](#tapenade-optimizer-and-ad-boundary)
  - [Tapenade binomial checkpointing](#tapenade-binomial-checkpointing)
  - [Tapenade files and reproducible generation](#tapenade-files-and-reproducible-generation)
  - [Tapenade requirements and supported controls](#tapenade-requirements-and-supported-controls)
  - [Tapenade validation](#tapenade-validation)
    - [Results](#results)
    - [Observed Tapenade schedule](#observed-tapenade-schedule)
    - [Scope and reproducibility](#scope-and-reproducibility)
- [Troubleshooting and remaining work](#troubleshooting-and-remaining-work)
- [Glossary](#glossary)
- [References and author](#references-and-author)

## Choose an implementation

| Feature | `src` | `src_tapenade` |
|---|---|---|
| Executable | `bin/sem2d` | `src_tapenade/sem2d` |
| Physics | Elastic P–SV | Same elastic P–SV physics |
| Inverted parameters | Density, Vp, Vs (`idxpar=0,1,2`) | Vp, Vs (`idxpar=1,2`); density fixed |
| Optimizer coordinates | Natural logarithms of selected parameters | Natural logarithms of selected velocities |
| Misfit derivatives | Handwritten discrete adjoint and material derivatives | Complete per-shot misfit differentiated by Tapenade |
| Time-loop checkpointing | `src/checkpointing.c` | Tapenade-generated `BINOMIAL-CKP` actions and `adBinomial` runtime |
| Optimizer | L-BFGS-B (`src/lbfgsb.c`): generalized Cauchy point, subspace minimization, strong-Wolfe search | Same L-BFGS-B (`src_tapenade/lbfgsb.c`, identical copy) with the same driver |
| Gradient sampling | `dr=1` exact; `dr>1` approximate | `dr=1` required |
| Checkpoint budget | `1 <= nc <= nt/dr`; `nc=nt` gives full storage at `dr=1` | `nsnap` or alias `nc`: 1–98; `nt=1` also permits zero |
| Build | Make or root CMake | `make -C src_tapenade` |
| Regression command | `python3 tests/run_tests.py` | `make -C src_tapenade check` |

Both implementations support MPI shots, nonflat free surfaces, data weights and
mutes, physical bounds, and depth preconditioning. Their input/output formats
agree for supported controls. Both use the same L-BFGS-B optimizer and controls
(see [Inversion parameters](#inversion-parameters)); trajectories still differ
because the gradients come from a handwritten adjoint in `src` and from
Tapenade in `src_tapenade`. The checkpoint-budget conventions
differ; do not use `nc=nt` as a full-storage setting for the Tapenade executable.

## Key capabilities

- **Forward modeling (`mode=0`):** 2D isotropic elastic P–SV propagation on a
  structured quadrilateral mesh, with flat or input non-flat free surface,
  free or absorbing top boundary, point forces or moment tensors, and
  displacement recordings at arbitrary receiver positions.
- **Full-waveform inversion (`mode=1`):** joint density/Vp/Vs inversion in
  `src` and joint Vp/Vs inversion in `src_tapenade`; logarithmic optimization
  parameters, L-BFGS-B with strong-Wolfe line search in both, optional physical
  bounds and depth preconditioning.
- **Objective/gradient evaluation (`mode=4`):** a single cost/gradient
  evaluation with diagnostic gradient files, without an optimization loop.
- **Two interchangeable gradient engines:** a handwritten discrete adjoint and
  material chain rule in `src`, and a Tapenade-differentiated whole-misfit
  reverse in `src_tapenade` with generated binomial checkpointing.
- **Checkpointed reverse time:** binomial checkpoint scheduling in both
  implementations, trading memory for recomputation without changing the
  exact `dr=1` gradient.
- **Shot-parallel MPI:** each rank owns one source/receiver shot; objective
  and gradients are summed across ranks with `MPI_Allreduce`.
- **Reproducible validation:** an algebraic/sanitizer regression suite,
  analytic homogeneous forward references, a four-shot joint Vp/Vs benchmark,
  and a topographic FWI example.
- **Standalone demos:** a checkpoint-scheduling demo and a viscoelastic
  forward demo, documented but not part of the main regression suite.

**Not implemented as working workflows:** RTM (`mode=2`) and source inversion
(`mode=3`) are placeholders in `src` and are rejected by `src_tapenade`. The
main solver is 2D, single precision and elastic; it is not an acoustic/water
or 3D code. See [Current status](#current-status) and
[Troubleshooting and remaining work](#troubleshooting-and-remaining-work)
for the precise evidence and limitations.

## Current status

| Component | Current implementation and evidence |
|---|---|
| Elastic forward solver | 2D isotropic P–SV, polynomial orders `N=2..6`, diagonal mass, explicit drift–kick–drift stepping, free or absorbing top boundary |
| Geometry | Structured quadrilateral mesh with flat or input nonflat free surface (`topography=1`); shifted-origin projection, nonflat discrete gradients and replay tested |
| FWI in `src` | Discrete derivatives for `rho`, `vp`, `vs`, including GLL quadrature, mass and absorbing-boundary contributions; logarithmic inversion parameters |
| Optimization | `src`: L-BFGS-B from the standalone `demo_lbfgsb` solver (`src/lbfgsb.c`, copied unchanged) — generalized Cauchy point, subspace CG and strong-Wolfe search with `c1=1e-4`, `c2=0.9`; bounds are handled by the algorithm, depth preconditioning by a fixed diagonal change of variables. `src_tapenade`: an identical copy of the solver with the same driver, restricted to Vp/Vs |
| Checkpointing | Handwritten scheduling in `src`; generated binomial scheduling in `src_tapenade`; both validated against their full-storage/full-tape references |
| Full-misfit AD | Tapenade generates Vp/Vs derivatives through material setup, propagation, receiver sampling, weighting and misfit; optimizer outside AD; sanitizer, Taylor and MPI FWI checks pass |
| Parallelism | One shot per MPI rank; objectives and gradients summed across ranks; two-rank summation and four distinct training shots tested |
| Approximate acceleration | In `src`, gradient decimation and expanding computation regions are available but disabled by the verified defaults |
| Viscoelasticity | Separate forward demo with relaxation mechanisms and nonflat geometry; not integrated into main FWI |
| RTM and source inversion | Modes 2 and 3 dispatch to unfinished placeholders; do not use them as working workflows |

The repair stage fixed model interpolation, repeated mass assembly, checkpoint
bounds and replay timing, gradient consistency, optimizer initialization and
rollback, acquisition/data edge cases, and missing final-iteration logging.
Builds are now incremental and track header dependencies.

The `src` optimizer was then replaced by L-BFGS-B (`src/lbfgsb.c`). The
convergence figures recorded below and in `benchmarks/` and `run_fwi/` were
produced with the earlier L-BFGS code; the gradient engine is unchanged, and the
regression suite exercises the L-BFGS-B driver on short bounded, unbounded and
preconditioned inversions.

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
| `src/` | Elastic solver, handwritten discrete adjoint, checkpointing, optimization and Makefile |
| `src_tapenade/` | Complete elastic Vp/Vs misfit AD, generated binomial checkpointing, L-BFGS-B optimizer, call-tree documentation and validation |
| `src_tapenade/generated/` | Reviewable primal kernels, Tapenade adjoints, headers and repair records |
| `src_tapenade/tests/` | Whole-misfit Taylor tests, binomial runtime instrumentation, full-tape equivalence and MPI FWI checks |
| `src_tapenade/sem2d` | Tapenade executable produced by its Makefile |
| `include/` | Simulation, acquisition and optimization structures, and the L-BFGS-B API (`lbfgsb.h`) |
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

| Dependency | Needed for | Notes |
|---|---|---|
| C compiler | All builds | C99; GCC/Clang-style flags are used by the supplied Makefiles |
| GNU Make | `src` and `src_tapenade` builds | GNU Make 4.3+ is additionally required for `src_tapenade` |
| MPI with `mpicc` | Main solver and regression MPI checks | MPI parallelism is over shots, not domain decomposition |
| FFTW3 | Main solver link | Used directly by the legacy mode-3 source-inversion code; still linked by the standard build |
| OpenMP runtime | Default Makefile link | The library is linked; no OpenMP work-sharing is required for correctness |
| CMake 3.16+ | Optional root CMake build | Finds OpenMP and FFTW3 and builds the same `src` sources |
| Python 3 + NumPy | Regression suite, examples and plotting | SciPy and Matplotlib are additionally needed by some benchmarks/plots |
| Java + Tapenade 3.16 | `src_tapenade` only | Set `TAPENADE_HOME` when the generator is not on `PATH` |
| Seismic Unix (SU) | Optional legacy `run.sh` scripts | Not needed for the quick start or the main regression suite |

Python 3 and NumPy are needed for the regression suite and the output-reading
examples below. The current regression launcher uses OpenMPI's `--oversubscribe`
option for its two-rank test. Seismic Unix (SU) is optional: the legacy `run.sh`
scripts use it, but the quick start below does not.

Run from the repository root:

```bash
make -C src -j2
```

This produces `bin/sem2d`. To build the complete Tapenade implementation:

```bash
make -C src_tapenade -j4
```

This produces `src_tapenade/sem2d` and additionally requires GNU Make 4.3+,
Python 3, Java and Tapenade 3.16. Set `TAPENADE_HOME=/path/to/tapenade` if it is
not discoverable on `PATH`; `TAPENADE` can override the generator separately.
See [generation and runtime details](#tapenade-files-and-reproducible-generation).

The root CMake build targets the handwritten `src` implementation:

```bash
cmake -S . -B build -DCMAKE_C_COMPILER=mpicc -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
```

Both `src` Make and root CMake builds produce `bin/sem2d`. To select Make compiler/flags explicitly:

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

Run the separate whole-misfit AD suite with:

```bash
make -C src_tapenade check
```

It generates a full-tape AD reference, tests snapshot budgets and complete
misfit derivatives, and exercises the L-BFGS-B optimizer with MPI. See the
[Tapenade validation results](#tapenade-validation) for its scope and metrics.
Both suites need MPI access to local sockets.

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

For a short run with the handwritten adjoint:

```bash
NITER=3 RUN_DIR=./results_short bash run_fwi/run.sh
```

For the same experiment using the complete Tapenade misfit adjoint:

```bash
NITER=3 bash src_tapenade/run_fwi.sh
```

The latter writes to `src_tapenade/results/`. `NPROC` selects the number of
shots/ranks, and `RUN_DIR` selects a fresh output directory. Relative paths are
resolved by the shared script inside `run_fwi`; use an absolute path to avoid
ambiguity. Existing result directories are refused. `SEM_SOURCE` and
`SEM_BINARY` can select a source directory and executable directly in the shared
script.

See the [run_fwi guide](run_fwi/README.md) for custom inputs and output formats.
The template uses `topography=1 freesurf=1 computing_box=0 dr=1`, with no
regularization.

### Elastic FWI demonstration

The completed default `run_fwi` experiment jointly recovers Vp and Vs from
synthetic horizontal and vertical displacement data, with density and topography
fixed. Four shots and 45 receivers per shot follow a sinusoidal free surface
at depths of 10–40 m. An 8 Hz Ricker source excites the 700 × 700 m domain,
discretized with 25 × 25 order-4 spectral elements; each trace contains 2500
samples at 0.0004 s spacing.

After 50 accepted L-BFGS updates, the objective decreased from `0.41388428` to
`0.0018410259`: a **99.56% reduction**, with a final/initial ratio of
`0.00444817`. The run reached its configured iteration limit.

![Elastic FWI: true, initial and inverted Vp (top) and Vs (bottom) beneath the nonflat free surface](run_fwi/figures/models.png)

True, initial and inverted velocities on the terrain-following GLL mesh.
Each row shares a velocity color scale in m/s; depth increases downward.
The models are displayed without smoothing.

![Elastic FWI convergence over 50 updates: normalized objective and gradient L2 norm](run_fwi/figures/convergence.png)

Normalized objective (left) and gradient L2 norm (right) at accepted updates,
including the initial model at update 0. These synthetic results demonstrate
the inversion workflow; independent physical validation of nonflat free-surface
scattering remains outstanding.

To reproduce the demonstration and generate its plots from the repository root
(plotting additionally requires Matplotlib):

```bash
RUN_DIR=./results_demo bash run_fwi/run.sh
python3 run_fwi/plot_models.py run_fwi/results_demo
python3 run_fwi/plot_convergence.py run_fwi/results_demo
```

Choose a fresh `RUN_DIR` for each run. The plotting scripts save PNG and PDF
figures in that directory. The images above are retained copies in
`run_fwi/figures/` from the completed 50-update run in `run_fwi/results/`.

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

To run this one-shot experiment with Tapenade, build `src_tapenade` and replace
both executable paths with `"$repo_dir/src_tapenade/sem2d"`. Keep `idxpar=1`
(or use `idxpar=1,2` with an initial Vs model), `dr=1`, and a valid Tapenade
snapshot budget. Data must be regenerated for the chosen experiment as above.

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

The command above uses `src` and includes density. For `src_tapenade`, use
`idxpar=1,2` and its executable; it writes `gvp.bin` and `gvs.bin` with fixed
density and does not produce `grho.bin`.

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
| `2`, `3` | Unfinished in `src`; explicitly rejected by `src_tapenade` |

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
The default source is a vertical point force. Moment-tensor strengths are
specified with `mxx`, `mzz` and `mzx`. The full-misfit Tapenade suite checks mixed
force/moment sources and separate receiver components; these discrete-consistency
checks do not replace an independent physical source-validation study.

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

**Both `src` and `src_tapenade` optimize natural-log velocities:**
`x_vp = ln(vp)` and `x_vs = ln(vs)`. Use `idxpar=1,2` for joint Vp/Vs
inversion. Initialization takes the logarithm of the physical SEM-node model;
each objective evaluation recovers `vp = exp(x_vp)` and `vs = exp(x_vs)`
before forward modeling. L-BFGS updates and line searches operate in these
logarithmic coordinates. Density inversion in `src` similarly uses `ln(rho)`.

The optimizer gradient includes the corresponding chain rule:

$$
\frac{\partial J}{\partial x_{vp}} = v_p\frac{\partial J}{\partial v_p},
\qquad
\frac{\partial J}{\partial x_{vs}} = v_s\frac{\partial J}{\partial v_s}.
$$

In `src`, the discrete adjoint supplies the physical-parameter derivatives.
In `src_tapenade`, Tapenade differentiates the complete physical misfit with
respect to Vp/Vs, including its binomial-checkpointed propagation; the optimizer
callback then applies the log-coordinate chain rule. The conversions are in
[src/fg_fwi.c](src/fg_fwi.c) and
[src_tapenade/fg_fwi.c](src_tapenade/fg_fwi.c), with initialization and bounds
handled by each implementation's `do_fwi.c`.

**Supply `vpfile`, `vsfile`, `minpar` and `maxpar` in physical velocity units;
do not take their logarithms yourself.** Both implementations internally
convert positive physical bounds to log bounds. On output, `param_final`
contains natural-log SEM-node parameters and `gradient_final` contains their
log-coordinate gradients (including fixed objective scaling in mode 1).
`gvp.bin` and `gvs.bin` contain physical-velocity derivatives before that
conversion. See [Read the outputs](#read-the-outputs) for layouts and how to
recover physical models.

The defaults below describe `src`. For `src_tapenade`, `idxpar` accepts only
1 and 2, `dr` must be 1, and `nc` aliases the Tapenade `nsnap` budget (1–98;
zero also allowed for `nt=1`). When both `nc` and `nsnap` are provided, they
must agree. Optimizer and data-weight controls are shared.

| Parameter | Default | Meaning |
|---|---|---|
| `idxpar` | Required | Ordered parameter list: `0=rho`, `1=vp`, `2=vs`; no duplicates |
| `niter` | `50` | Maximum accepted optimization updates |
| `nls` | `20` | Maximum trial evaluations per line search |
| `npair` | `5` | L-BFGS history length (`maxcor`) |
| `ftol` | `0` | Stop when an update reduces the misfit by at most `ftol` relative to `max(|f_old|, |f_new|, 1)`; `0` disables |
| `gtol` | `0` | Stop when the projected gradient infinity norm of the scaled objective is at most `gtol`; `0` disables |
| `tol` | `1e-8` | Legacy relative objective threshold of the former optimizer; parsed but ignored, with a warning when given |
| `c1`, `c2` | `1e-4`, `0.9` | Legacy Wolfe constants; parsed but ignored (L-BFGS-B fixes `1e-4` and `0.9`), with a warning when given |
| `bound` | `0` | Enforce `minpar`/`maxpar` with `1`; L-BFGS-B keeps every iterate feasible |
| `minpar`, `maxpar` | Required if bounded | Positive physical-unit bounds, in exactly the `idxpar` order |
| `preco` | `0` | Enable depth preconditioning: L-BFGS-B runs in a fixed depth-weighted diagonal metric |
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
comparing convergence within a run.

In both executables, L-BFGS-B enforces `minpar`/`maxpar` exactly: the generalized Cauchy
point and the subspace step are truncated at the bounds, and variables on a
bound with an outward gradient stay fixed. The line search brackets and
bisects with `c1 = 1e-4` and `c2 = 0.9`; a trial whose model is nonphysical or
violates the CFL limit returns a nonfinite misfit, is rejected, and shortens
the step. A run stops after `niter` accepted updates, when a line search fails
(after one restart from the identity Hessian), or when `ftol`/`gtol` are met:
`(f_old - f_new) / max(|f_old|, |f_new|, 1) <= ftol` and
`max_i |x_i - P(x - g)_i| <= gtol`. Both default to `0` (disabled), so the
default stopping rules are `niter` and line-search failure. Both tests use the
scaled mode-1 objective in the solver coordinates: the fixed scaling sets
`sum_i |g_i| = 5e-4*sum_i |x_i|` at the initial model, so the scaled misfit
magnitude depends on the data units (the regression case starts near 1e-7);
`ftol` is a relative test only while `|f| >= 1` and an absolute decrease
threshold below that, and `gtol` is measured in the depth-weighted coordinates
when `preco=1`. The implicit evaluation budget is
`1 + 2*niter*nls` function/gradient evaluations. With
`preco=1`, the solver minimizes over rescaled coordinates with a fixed
depth-weighted diagonal metric (weights with unit RMS), which plays the role of
the depth-scaled initial inverse Hessian; the first step has about the length
of the unpreconditioned steepest-descent step. `src_tapenade` uses the same
solver, driver and stopping rules on its Vp/Vs vector.

Use `dr=1 computing_box=0` for baseline validation. Increasing `dr` changes the
gradient approximation. Enabling `computing_box` can change the propagation
operator and introduces model-dependent region selection. Measure these errors
before trading accuracy for speed. `nc=nt` with `dr=1` gives a full-storage
reference for `src` but can require substantial memory. The Tapenade regression
instead generates a separate full-tape reverse as its reference; changing
`nsnap` changes the recomputation budget without changing the exact gradient.

## Read the outputs

| File | Meaning |
|---|---|
| `dat_vz%04d`, `dat_vx%04d` | Mode 0 synthetic displacement data, one file per rank/component |
| `uz.bin`, `ux.bin` | Mode 0 snapshots projected onto the input regular grid, written by rank 0 at `itcheck` (default 500); absent if that index is outside the recording |
| `iterate.txt` | Mode 1 initial state and every accepted update, including the final update, then a termination message. Columns: `iter fk fk/f0 ||gk|| alpha nls ngrad`, where `alpha` is the accepted step length, `nls` the rejected trials of that line search and `ngrad` the cumulative function/gradient evaluations |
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

For `src` with `idxpar=0,1,2`, reshape to `(3, ng2, ng1)`; the blocks are rho,
Vp and Vs. For either implementation with `idxpar=1,2`, reshape to
`(2, ng2, ng1)`; the blocks are Vp and Vs. The Tapenade executable writes only
Vp/Vs physical gradients and corresponding preconditioned diagnostic files.
SEM nodes have nonuniform GLL spacing within each element. `param_final` cannot
be passed directly as a regular-grid `vpfile`: exponentiate the appropriate
block and interpolate it back to the intended input grid first.

To read one gather, set `nrec` to that shot's receiver count:

```python
nt, nrec = 2000, 135  # first shot of the supplied quick-start acquisition
uz = np.fromfile("dat_vz0000", dtype=np.float32).reshape(nrec, nt)
```

## Architecture of the main solver (`src`)

This section documents the handwritten-adjoint implementation in `src`. The
Tapenade implementation has its own guide below. The two programs share the
`include/` structures and the public parameter vocabulary, but `src` maintains
its own C sources, checkpoint manager, adjoint kernels and tests.

### Runtime flow

```text
main()                                                     main.c
├── MPI_Init(), initargs()
├── sim_init(), acq_init(), mesh_init()
├── mesh_proj(fd→sem) for rho, vp, vs
├── mode dispatch
│   ├── mode 0: do_modeling()                              do_modeling.c
│   │   ├── timestepping_init(), setup_rho_cij()
│   │   ├── examine_dt_dx(), computing_box_init()
│   │   ├── mass_matrix_init(), mass_matrix_abc(), mass_matrix_inverse()
│   │   ├── [forward time loop]
│   │   │   ├── timestepping_prediction()
│   │   │   ├── timestepping_resolution()
│   │   │   ├── add_source()
│   │   │   ├── apply_abc()
│   │   │   └── timestepping_correction()
│   │   ├── extract_wavefield()
│   │   ├── [at itcheck] mesh_proj(sem→fd), write uz.bin/ux.bin
│   │   └── write_data()                                  dat_vz%04d/dat_vx%04d
│   └── modes 1 and 4: do_fwi()                            do_fwi.c
│       ├── fg_fwi_init()                                 read data, build weights
│       ├── [log selected physical models → optimizer vector x]
│       ├── [optional clip of x into the log-coordinate bounds]
│       ├── fg_fwi(x, g)                                  cost/gradient evaluation (mode 4: once; mode 1: via fwi_objective())
│       │   ├── [exp(x) → rho/vp/vs; validate physics and CFL]
│       │   ├── forward time loop with binomial checkpoints
│       │   ├── fwi_adjoint_source()                       objective and residuals
│       │   ├── [reverse time loop]
│       │   │   ├── add_adjoint_source()
│       │   │   ├── checkpoint_reconstruct()               replay to the target step
│       │   │   └── adjoint_step()                         integrate parameter kernels
│       │   ├── convert_gradient()                         (rho,cij) → (rho,vp,vs)
│       │   ├── MPI_Allreduce()                            sum shot cost and gradients
│       │   ├── [write grho.bin, gvp.bin, gvs.bin]
│       │   └── [multiply by physical parameter; apply fixed mode-1 scaling]
│       ├── mode 1: lbfgsb_minimize()                      lbfgsb.c (double precision on xt = x/D)
│       │   ├── [preco=1: fixed depth-weighted diagonal metric D; bounds divided by D]
│       │   ├── fwi_objective() → fg_fwi(x, g)             float log parameters x = D·xt; gradient gt = D·g
│       │   ├── [generalized Cauchy point, subspace CG, strong-Wolfe line search]
│       │   └── fwi_iteration()                           callback at the start and after each accepted update
│       │       └── [write param_final, gradient_final, iterate.txt]
│       └── mode 4: return after the initial evaluation and diagnostics
└── sim_close(), acq_close(), MPI_Finalize()
```

The forward step is the explicit drift–kick–drift form of the Newmark scheme:
a half displacement update, the elastic stiffness/absorbing-boundary kick, then
the second half displacement update. The discrete adjoint reverses exactly
these operations. Every `dr`-th step integrates the mass and stiffness
derivatives from `build_gradient.c` and the absorbing-edge terms from
`adjoint_step.c`; `checkpointing.c` supplies the stored states. With `dr=1`,
the result is the exact gradient of the implemented discrete objective. With
`dr>1`, only the integration stride changes, so the gradient is approximate.

The objective is `0.5 * sum((wdat * (dcal - dobs))^2)` over enabled components,
receivers and time samples, with no time-quadrature factor. `mode=1`
additionally multiplies both the objective and its gradient by one fixed
factor computed from the initial model; `mode=4` leaves them unscaled. The
optimizer always works in natural-log coordinates, so the callback finally
converts `dJ/dvp` to `vp * dJ/dvp`, and likewise for `vs` and `rho`.

### Source responsibilities

| File(s) | Responsibility |
|---|---|
| `main.c` | MPI initialization, argument parsing, initialization, mode dispatch and cleanup |
| `sim_init_close.c`, `acq_init_close.c` | Parameter defaults, model/wavelet/topography input, shot selection and source/receiver element locations |
| `mesh_init_proj.c`, `langrange_gll.c` | Structured quadrilateral mesh, GLL points/weights/derivatives, regular-grid ↔ SEM interpolation |
| `mass_matrix_init.c` | Diagonal mass assembly, absorbing-boundary mass correction and inverse mass |
| `timestepping.c`, `apply_abc.c` | Elastic drift–kick–drift step, point-force and moment-tensor injection, impedance absorbing boundary |
| `setup_rho_cij.c`, `examine_dt_dx.c`, `computing_box.c` | Elastic constants, CFL/resolution diagnostics, optional expanding computation region |
| `do_modeling.c`, `read_write_data.c`, `extract_wavefield.c` | Forward workflow, receiver sampling, binary data I/O and snapshots |
| `do_fwi.c`, `log_exp_scaling.c` | L-BFGS-B driver: float↔double adapter to `fg_fwi`, bounds, optional depth-weighted diagonal metric (`preco`), iteration log and log-coordinate conversion |
| `lbfgsb.c` | Standalone L-BFGS-B solver copied unchanged from `demo_lbfgsb`; public API in `include/lbfgsb.h`. `src_tapenade/lbfgsb.c` is an identical copy |
| `fg_fwi.c` | Cost/gradient callback: model validation, forward/reverse workflow, MPI reduction and scaling |
| `adjoint_source.c`, `adjoint_step.c`, `build_gradient.c` | Residual injection, discrete reverse time step and material/boundary derivatives |
| `checkpointing.c` | Binomial checkpoint placement, storage and replay |
| `invert_source.c`, `do_rtm.c`, `do_lsrtm.c` | Legacy/unfinished modes; not validated as production workflows |
| `cstd.c` | Allocation, parameter parsing, error handling and numerical helpers |
| `include/sem2d.h` | `sim_t`, `acq_t` and `fwi_t` state shared across the solver |
| `tests/`, `benchmarks/` | Regression checks and independent forward/multishot experiments |

The CMake build compiles the same `src/*.c` files into `bin/sem2d`; it does not
build `src_tapenade` or the standalone demos. `make -C src clean` removes only
`src` objects and the main executable, not models or results.

## Tapenade full-misfit AD guide

This section includes the complete implementation guide, call trees and merged
validation report from [src_tapenade/README.md](src_tapenade/README.md). It applies
to the elastic Vp/Vs executable `src_tapenade/sem2d`, with fixed density and
geometry. Run shell commands from the repository root unless indicated otherwise.

### Tapenade build and run

Run these commands from the repository root:

```bash
make -C src_tapenade -j4
make -C src_tapenade check
NITER=3 bash src_tapenade/run_fwi.sh
```

The executable is `src_tapenade/sem2d`. The launcher uses the existing
`run_fwi` topographic experiment and writes into `src_tapenade/results/`.
`NITER`, `NPROC` and `RUN_DIR` override iteration count, shot count and output
directory. Choose a fresh result directory; the template rejects existing ones.
The small automated tests are much cheaper than this supplied-model experiment.

Existing forward templates can select this executable through `BIN`, e.g.
from `run_fwd`: `BIN=../src_tapenade/sem2d bash run.sh`.

### Tapenade runtime call tree

The following tree shows the main calls and their execution order. Bracketed
entries describe loops or inline operations, rather than additional C functions.
All C sources, including setup, I/O and optimizer functions, are local to
`src_tapenade/`. Only `include/` is shared with `src/`. File labels in the trees
and table below are relative to `src_tapenade/` unless otherwise indicated.

```text
main()                                                    main.c
├── MPI_Init(), initargs()
├── sim_init(), acq_init(), mesh_init()
├── mesh_proj()                                           regular-grid models → SEM nodes
├── [mode=0] do_modeling()                                 do_modeling.c
│   ├── timestepping_init(), setup_rho_cij(), examine_dt_dx()
│   ├── computing_box_init()
│   ├── mass_matrix_init(), mass_matrix_abc(), mass_matrix_inverse()
│   ├── engine_init()                                     fixed acquisition and workspaces
│   ├── [forward time loop]
│   │   ├── engine_step()
│   │   │   └── sem_step()                                generated/sem_step.c (primal)
│   │   ├── extract_wavefield()                           receiver displacement samples
│   │   └── [snapshot time] mesh_proj(), fwrite()
│   ├── write_data()
│   └── engine_close(), computing_box_close(), timestepping_close()
├── [mode=1 or 4] do_fwi()                                 do_fwi.c
│   ├── fg_fwi_init()                                     fg_fwi.c
│   │   ├── engine_init()
│   │   ├── read_data(), setup_data_weight()
│   │   └── mass_matrix_init()                            cache passive geometry
│   ├── log_exp_scaling(), [optional clip of x into the log-coordinate bounds]
│   ├── [mode=4: fg_fwi(x, g)]                             one cost/gradient evaluation and diagnostics
│   ├── [mode=1: lbfgsb_minimize()]                        lbfgsb.c (double precision on xt = x/D)
│   │   ├── [preco=1: fixed depth-weighted diagonal metric D; bounds divided by D]
│   │   ├── fwi_objective() → fg_fwi(x, g)                 float log velocities x = D·xt; gradient gt = D·g
│   │   ├── [generalized Cauchy point, subspace CG, strong-Wolfe line search]
│   │   └── fwi_iteration()                               callback at the start and after each accepted update
│   │       └── [write param_final, gradient_final, iterate.txt]
│   └── fg_fwi_close()
│       └── engine_close()
└── sim_close(), acq_close(), MPI_Finalize()
```

The first optimization iteration uses the negative gradient; later iterations
use the L-BFGS history. Mode 4 returns after the initial cost/gradient evaluation
and output. The complete callback and generated reverse path are:

```text
fg_fwi(x, g)                                              fg_fwi.c
├── [exp(log-velocity), validate physics and CFL]
├── setup_rho_cij(), examine_dt_dx(), computing_box_init()
├── engine_objective(..., gradient=1, gvp, gvs)             engine.c
│   ├── sem_objective()                                   sem_objective.c: primal value
│   │   ├── sem_material()                               stiffness and inverse boundary mass
│   │   ├── [initialize state and scalar cost]
│   │   └── [time loop] misfit_step()
│   │       ├── sem_step()                               elastic propagation and source
│   │       └── [receiver interpolation, weighting and misfit sum]
│   └── sem_objective_b(..., fcostb=1, ...)                generated/sem_objective_b.c
│       ├── sem_material_nodiff()                         primal material setup for reversal
│       ├── [initialize state and scalar cost]
│       ├── adBinomial_init(nt, nsnap, 0)
│       ├── [generated action loop] adBinomial_next()
│       │   ├── [save/restore] adStack push/pop/repeat operations
│       │   ├── [advance] misfit_step_nodiff()
│       │   │   └── sem_step_nodiff()
│       │   ├── [reverse turn] misfit_step_b()
│       │   │   ├── sem_step_nodiff()                     reconstruct state for sampling
│       │   │   ├── [generated misfit and receiver transpose]
│       │   │   └── sem_step_b()                          generated time-step reverse
│       │   └── [if the loop ends during advance] adBinomial_resize()
│       └── sem_material_b()                             generated material chain rule
├── computing_box_close()
├── MPI_Allreduce()                                       sum shot cost, dJ/dVp and dJ/dVs
├── [write gvp.bin and gvs.bin]
└── [convert to log-velocity gradient; apply fixed FWI scaling]
```

The `_b` functions are reverse routines generated by Tapenade; `_nodiff`
functions are generated primal copies used during replay. The action branches
above are selected by the binomial runtime, rather than executed in a fixed
sequence. The optimizer calls only `fg_fwi`; all reverse propagation and
checkpoint actions stay inside the generated whole-objective reverse.

### Tapenade optimizer and AD boundary

```mermaid
flowchart TD
  A[lbfgsb_minimize: L-BFGS-B, bounds, line search] --> B[do_fwi: fwi_objective, double/float adapter]
  B --> C[fg_fwi: optimizer callback]
  C --> D[sem_objective: primal scalar misfit]
  C --> E[sem_objective_b: whole-misfit reverse]
  E --> F[Tapenade-generated binomial schedule and replay]
  F --> G[Generated receiver, time-step and material derivatives]
  C --> H[MPI shot sum and optimizer coordinate scaling]
```

`do_fwi.c` is the same L-BFGS-B driver as in `src`, linked against the local
copy `lbfgsb.c` of the standalone solver. The solver runs in double precision
on the log-velocity vector; the callback `fwi_objective` accepts that vector,
converts it to the float vector of `fg_fwi` (applying the optional fixed
depth-weighted diagonal metric of `preco=1`) and scales the gradient back.
Parameter bounds, trial rejection, preconditioning and line-search decisions
remain outside AD.

`fg_fwi.c` converts logarithmic optimizer coordinates to physical velocities,
validates the model, calls the primal and **one whole-objective reverse routine**,
reduces shot results with MPI, and converts `dJ/dv` to `dJ/dlog(v)` by multiplying
by velocity. There is no reverse-time loop, residual injection, physical
parameter chain rule or checkpoint scheduler in this callback.

The single differentiation command is:

```text
tapenade -reverse -head 'sem_objective(fcost)/(vp,vs)' ...
```

`sem_objective.c` contains the differentiated calculation:

1. Construct stiffness, mass and velocity-dependent absorbing-boundary mass.
2. Initialize displacement, velocity and scratch arrays.
3. Propagate the complete time loop.
4. Sample both enabled receiver components with GLL interpolation.
5. Accumulate `0.5 * sum((weight * (prediction - observation))^2)` in double precision.

It includes the final recorded sample and has no time-quadrature factor, matching
`src`. Tapenade generates the receiver transpose, the two factors of data weight,
the wavefield adjoint, and the complete material chain rule. Absorbing-edge Vp/Vs
are active, with no edge mask.

The optimizer uses an explicit primal evaluation because reverse AD can discard
the returned primal scalar. Both evaluations use the same `sem_objective` code.
This adds a primal pass; no separate objective formula is maintained.

### Tapenade binomial checkpointing

The primal time loop has this directive:

```c
/* $AD BINOMIAL-CKP nt nsnap 0 */
for (it = 0; it < nt; it++) {
    misfit_step(...);
}
```

Tapenade emits the `adBinomial_init`, `adBinomial_next`, save/restore, replay and
reverse actions. The generated code uses `adStack` and `adBinomial` from the
Tapenade runtime. `src/checkpointing.c`, `src/adjoint_step.c`,
`src/adjoint_source.c`, `src/build_gradient.c` are not linked.

`nsnap` sets the Tapenade snapshot budget. `nc` is accepted as an alias for
compatibility with existing parameter files; both must agree when supplied.
For this runtime, use `1..98` snapshots for `nt>1`; `nt=1` also permits zero.
The default is approximately `log2(nt)`, capped at 98. This is Tapenade's budget,
not the checkpoint-slot convention of `src`. Exact gradients require `dr=1`;
other values are rejected instead of producing a sampled gradient.

The checkpoint state consists of explicit contiguous wavefield and scratch
arrays. Density, model parameters, source wavelet, acquisition stencils,
observations, weights and geometry remain available as fixed inputs. The source
interpolation weights are prepared once; the original force and moment-tensor
expressions stay in the differentiated primal step, preserving numerical order.

### Tapenade files and reproducible generation

| File | Responsibility |
|---|---|
| `main.c`, `do_fwi.c` | Dispatch and the L-BFGS-B driver (bounds, optional depth metric, iteration log) |
| `lbfgsb.c`, `cstd.c` | Local copy of the standalone L-BFGS-B solver (unchanged) and allocation/argument utilities |
| `sim_init_close.c`, `acq_init_close.c`, `mesh_init_proj.c`, `langrange_gll.c` | Local simulation, acquisition, mesh and GLL setup |
| `timestepping.c`, `apply_abc.c`, `setup_rho_cij.c`, `mass_matrix_init.c` | Local primal expressions and material/geometry setup |
| `read_write_data.c`, `setup_data_weight.c`, `extract_wavefield.c` | Local data I/O, weights and receiver sampling |
| `fg_fwi.c` | Thin cost/gradient callback, MPI reduction and optimizer scaling |
| `sem_objective.c` | Complete scalar objective and binomial-AD time loop |
| `engine.c`, `shot.h` | Workspaces and fixed survey preparation; calls the whole reverse |
| `do_modeling.c` | Forward workflow using the same primal SEM step |
| `prepare_primal.py` | Adapt local primal expressions to explicit contiguous AD arrays |
| `generate_ad.sh` | Run one whole-objective Tapenade differentiation |
| `repair_generated.py` | Reproducible C storage/API fixes for Tapenade 3.16 |
| `prepare_runtime.py` | Create the local alignment-safe `adStack.c` runtime copy |
| `generated/` | Reviewable primal kernels, generated adjoints, repair counts and diagnostics |
| `tests/` | Whole-objective Taylor tests, L-BFGS-B unit test, runtime instrumentation and FWI regression |

The material primal assembles density mass using cached geometric Jacobians;
stiffness, boundary corrections and the time-step expressions come from the
local C files. These and the geometry, acquisition and I/O utilities
were copied from `src` and are now maintained independently; `lbfgsb.c` is an
unchanged copy of the `demo_lbfgsb` solver that `src` uses as well. Builds and AD
generation read only `src_tapenade`, the shared `include` headers and installed
dependencies, with objects under `src_tapenade/build/`.

The generation and build dependencies are:

```text
make
├── generate_ad.sh
│   ├── prepare_primal.py
│   │   └── local primal expressions → generated/sem_step.c, sem_material.c, sem_primal.h
│   ├── tapenade -reverse -head 'sem_objective(fcost)/(vp,vs)'
│   │   └── sem_objective.c + primal kernels → whole-objective reverse and callees
│   └── repair_generated.py
│       └── repaired generated C, sem_objective_ad.h and repairs.txt
├── prepare_runtime.py
│   └── installed adStack.c → build/adStack.c
└── compile and link local drivers, local utilities, primal/AD code and runtimes
    └── sem2d
```

Tapenade 3.16 emits incomplete scalar snapshots at some nested C calls, even
though the binomial loop checkpoints have correct extents. The repair script
replaces these snapshots with the declared full-array lengths, supplies addresses
to `adBinomial_next`, and removes spurious file-scope `UnknownType n/p`
declarations. It does **not** edit derivative arithmetic, residuals, checkpoint
actions, their ordering or the binomial schedule. Counts are recorded in
`generated/repairs.txt`. `misfit_step` keeps sampling with propagation so every
reverse call recomputes the correct receiver residual.

The packed `adStack` runtime supplied with this Tapenade release also uses
potentially misaligned `double` loads/stores. `prepare_runtime.py` creates a
local runtime source in `build/`, replacing only these two accesses with
`memcpy`. This preserves the tape bytes and behavior while passing alignment
sanitizers. The installed Tapenade runtime is never edited.

Edit primal code or generation scripts rather than `*_b.c`. The Makefile
regenerates adjoints when the primal inputs change. `make -C src_tapenade adjoint` only generates
code; `make -C src_tapenade clean` removes generated code and diagnostics,
build/test binaries, objects and Python caches. The next build regenerates
them from the retained sources and scripts. Simulation results are preserved.

### Tapenade requirements and supported controls

To build and run the regression independently of the rest of the repository,
keep these sibling directories together:

```text
project/
├── include/          shared headers
└── src_tapenade/     local C sources, generator scripts and tests
```

`make -C src_tapenade` and `make -C src_tapenade check` require neither `src/`
nor the root `tests/` directory. The optional `run_fwi.sh` convenience launcher
still uses `run_fwi/run.sh` and its supplied model inputs; this experiment is
separate from the standalone build and synthetic regression tests.

The default regression uses `tests/fixtures.py` within `src_tapenade` and
generates its own full-tape AD reference. To repeat comparisons against a separately built
executable, supply its path explicitly:

```bash
python3 src_tapenade/tests/run_tests.py --reference /absolute/path/to/sem2d
```

The test runner does not build or read that executable's source tree. The
recorded comparisons with `src` below remain historical validation results.

GNU Make 4.3+, MPI C compiler, FFTW3, Python 3, Java and Tapenade 3.16 are required.
Tests additionally use NumPy. Tapenade is discovered on `PATH`, or configure it:

```bash
make -C src_tapenade TAPENADE_HOME=/path/to/tapenade
```

`TAPENADE` can override the generator executable independently. Use `CFLAGS` for
build options and `TEST_CFLAGS` for regression compiler options.

Supported modes are `0` (forward), `1` (FWI) and `4` (gradient). Use `idxpar=1`,
`idxpar=2` or `idxpar=1,2`; density inversion is explicitly rejected. Existing
weighting, mutes, component selection, source mechanisms, bounds and
preconditioning remain available. Nonflat surfaces retain the requirement
`freesurf=1 computing_box=0`. With `computing_box=1`, integer element selections
are held fixed during differentiation, as in `src`; the selection itself can
be nonsmooth when velocity changes. Source, geometry and attenuation inversion
are outside this elastic Vp/Vs implementation.

The gradient files `gvp.bin`/`gvs.bin` contain physical nodal derivatives.
`gradient_final` is the optimizer-coordinate gradient, with the same fixed
objective scaling as the original FWI workflow in mode 1. Mode 4 is unscaled.

### Tapenade validation

Validation recorded on 2026-11-15; the optimizer rows were re-run on
2026-12-10 after switching to L-BFGS-B. `make -C src_tapenade check` regenerates the
full-tape reference in a temporary directory and removes the test outputs
when finished. MPI must be allowed to open local sockets.

Build: `make -C src_tapenade -j4`.
Regression: `make -C src_tapenade check` (the equivalent Python test command
was executed during development).

The independent-source layout was also verified in a temporary project containing
only `src_tapenade/` and `include/`, with no `src/`, root `tests/`, or prebuilt
reference executable. Fresh AD generation, compilation and the full sanitizer
regression passed there, including two-shot topographic FWI. Compiler dependency
files contained no references to the original source tree.

The final run finished with `All full-misfit Tapenade tests passed.` It used
Tapenade 3.16, GCC/Open MPI, float32 model/wavefields, double-precision objective
accumulation, AddressSanitizer and UndefinedBehaviorSanitizer. MPI needed access
to local sockets outside the restricted execution sandbox. MPI-runtime leak
checking was disabled; address, bounds and undefined-behavior checks remained
active. No sanitizer error remained in the final run.

#### Results

| Check | Result |
|---|---|
| Elastic forward versus `src`, absorbing/free top and expanding/full domain cases | Bitwise-identical traces in the recorded cross-implementation run |
| Generated binomial reverse versus separately generated full-tape reverse | Bitwise-identical objective and gradient in all comparisons |
| Repeat evaluations and snapshot budgets 1, 3, 8, 98 | Bitwise-identical objective and gradient |
| Whole-misfit gradient versus `src` | Maximum tested relative L2 difference 5.63e-7 |
| Taylor tests for Vp, Vs, joint boundary-inclusive and oscillatory nodal directions | Second-order remainders; worst best centered-difference relative error below 1.90e-4 |
| Misfit using only the final recorded sample | Directional checks pass; maximum best relative error 5.64e-5 |
| `nt=1`, `nsnap=0` | Matches generated full-tape reference |
| Mixed force/moment sources and individual x/z data components | Pass, including weights and a zero-width mute taper |
| Two distinct MPI shots with nonflat topography | Generated/full-tape equality, Taylor tests and preserved surface input pass |
| L-BFGS-B unit test: strong-Wolfe step, active and fixed bounds, rejected nonfinite trials, failed-search rollback, budgets | Passes under ASan/UBSan |
| L-BFGS-B, joint Vp/Vs, three updates, two topographic shots | Final/initial objective 0.06864843, both bounded and unbounded, preconditioning enabled (0.05999753 with the former optimizer) |
| Invalid density controls, sampled gradients, inconsistent/excessive snapshot budgets | Rejected explicitly |

The executable links the generated `sem_objective_b`, `misfit_step_b` and
Tapenade `adBinomial` routines. It does not link the handwritten checkpoint
manager, wavefield adjoint, residual injection or material gradient from `src`.

#### Observed Tapenade schedule

Link-time instrumentation of the actual `adBinomial_next` calls observed these
counts for a 160-step objective. Counts are runtime actions, not a custom replay
schedule implemented by the test.

| Snapshot budget | ADVANCE actions | Snapshot saves | Snapshot restores | Reverse turns |
|---|---:|---:|---:|---:|
| 1 | 12,720 | 1 | 159 | 160 |
| 3 | 950 | 40 | 159 | 160 |
| 8 | 425 | 115 | 159 | 160 |
| 98 | 220 | 105 | 159 | 160 |

All four budgets produced identical gradients. The count of saves is cumulative;
it is not the number of snapshots simultaneously stored. `ADVANCE` counts omit
the primal work performed inside generated reverse calls and the separate
objective-value pass, so these numbers are not total solver-step timings.

#### Scope and reproducibility

`src_tapenade/tests/run_tests.py` creates small 4×4 order-4-element models (17×17 nodes),
160 samples at dt=0.001 s, off-node acquisition and nonuniform data weights.
It compiles the complete application with sanitizers, generates a second reverse
from the same objective with only the `BINOMIAL-CKP` directive removed, and links
that full-tape reference separately. `src_tapenade/tests/test_gradient.c` checks the complete
misfit and observes the actual binomial runtime.

The test found misaligned double accesses in the installed `adStack.c`.
`prepare_runtime.py` now creates a local copy with two byte-preserving `memcpy`
replacements; the installed runtime is untouched. C checkpoint-extent/API
repairs are generated by `repair_generated.py` and counted in
`generated/repairs.txt`. No derivative formula or scheduler was hand-implemented.

These tests establish discrete differentiation, checkpoint consistency and the
optimizer workflow. They are not independent physical accuracy tests, large-model
performance measurements or evidence of converged survey recovery.

## Troubleshooting and remaining work

| Symptom | Check |
|---|---|
| Tapenade generator or runtime not found | Set `TAPENADE_HOME`; check Java and `ADFirstAidKit`; use the `src_tapenade` Makefile |
| Tapenade rejects `idxpar`, `dr` or snapshot budget | Use Vp/Vs controls, `dr=1`, and consistent `nsnap`/`nc` in the supported range |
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

## Glossary

| Term | Meaning in this code |
|---|---|
| SEM | Spectral element method |
| GLL | Gauss–Lobatto–Legendre points, weights and Lagrange derivatives |
| FWI | Full-waveform inversion |
| RTM | Reverse time migration; a placeholder mode in this code |
| AD | Algorithmic (automatic) differentiation |
| CFL | Courant–Friedrichs–Lewy stability condition |
| ABC | Absorbing boundary condition; here a local impedance boundary, not a PML |
| SU | Seismic Unix; used only by optional legacy scripts |
| shot | One source and its receiver group; one MPI rank owns one shot |
| offset | Source–receiver distance used for data weights and mutes |
| `dr` | Gradient integration stride; `dr=1` is the exact discrete gradient |
| `nc` / `nsnap` | Checkpoint budget; the two implementations use different conventions |
| log parameters | Optimizer coordinates `ln(rho)`, `ln(vp)`, `ln(vs)` |
| free surface | Traction-free top boundary (`freesurf=1`) |
| topography | Input non-flat free surface (`topography=1`) |
| full tape | Reverse AD with no checkpointing, used only as a test reference |
| full storage | `src` checkpointing with enough slots to retain all `dr`-spaced states |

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

### Citing this software

If you use `libc_SEM` in academic work, cite the software together with the
method references relevant to your study, for example:

> Yang, P. (2018–2026). *libc_SEM: 2D elastic spectral-element modeling and
> full-waveform inversion* [Computer software].
> https://yangpl.wordpress.com

For the forward solver, cite Komatitsch and Vilotte (1998) and/or Komatitsch
and Tromp (1999). For checkpointing-assisted adjoints, cite Yang et al. (2016).
For the Tapenade implementation, also describe the exact Tapenade version used
(3.16) and the generated binomial-checkpointing workflow.

### License and reuse

No `LICENSE` file is currently included in this repository. The source headers
carry the copyright notices reproduced below. Contact the author before
redistributing the code or incorporating it into another product; do not assume
an OSI-approved license.

The [SEM tutorial notes](doc/sem_notes.pdf) provide background derivations;
[numerical_validation.md](doc/numerical_validation.md) describes the repaired
discrete implementation.

Copyright (c) Pengliang Yang, 2018, Université Grenoble Alpes, France;
updated 2023, Harbin Institute of Technology, China.
updated 2026, Laoshan Laboratory, China

### Contact

Homepage: https://yangpl.wordpress.com

Email: ypl.2100@gmail.com
