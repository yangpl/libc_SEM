# Elastic SEM FWI with a complete Tapenade misfit adjoint

`src_tapenade` matches the elastic physics and input formats of `src`.
The optimizer (L-BFGS-B, local copy `lbfgsb.c`) is independent of
differentiation. Tapenade differentiates the
**complete per-shot weighted misfit with respect to Vp and Vs**, including
receiver interpolation, material operators, the full time loop, and binomial
checkpointing. Density and geometry are fixed.

This guide covers [building and running](#build-and-run), the
[runtime call tree](#runtime-call-tree), the
[optimizer and AD boundary](#l-bfgs-b-optimizer-and-ad-boundary),
[checkpointing](#tapenade-binomial-checkpointing),
[source files and generation](#files-and-reproducible-generation),
[supported controls](#requirements-and-supported-controls), and
[validation](#validation).

## Build and run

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

## Runtime call tree

The following tree shows the main calls and their execution order. Bracketed
entries describe loops or inline operations, rather than additional C functions.
All C sources, including setup, I/O and optimizer functions, are local to
`src_tapenade`. Only the headers in `../include` are shared with `src`.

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
│   │   └── fwi_iteration()                               rank-0 callback at the start and after each accepted update
│   │       └── [write param_final, gradient_final, iterate.txt]
│   └── fg_fwi_close()
│       └── engine_close()
└── sim_close(), acq_close(), MPI_Finalize()
```

Mode 1 hands the log-velocity vector to L-BFGS-B: the first step is a projected
steepest-descent step with a strong-Wolfe line search, later iterations use
the L-BFGS history. Mode 4 returns after the initial cost/gradient evaluation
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

## L-BFGS-B optimizer and AD boundary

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
copy `lbfgsb.c` of the standalone `demo_lbfgsb` solver (unchanged). The solver
runs in double precision on the log-velocity vector; the callback `fwi_objective`
accepts that vector, converts it to the float vector of `fg_fwi` (applying the
optional fixed depth-weighted diagonal metric of `preco=1`) and scales the
gradient back. Parameter bounds, trial rejection, preconditioning and
line-search decisions remain outside AD. Bounds are enforced by the generalized
Cauchy point and the subspace minimization; a nonphysical or CFL-violating trial
returns a nonfinite misfit and is rejected by the line search. Stopping uses
`niter`, `nls`, `ftol` and `gtol` as in `src`; the legacy `tol`, `c1` and `c2`
are parsed but ignored.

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

## Tapenade binomial checkpointing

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
`src/adjoint_source.c` and `src/build_gradient.c` are not linked.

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

## Files and reproducible generation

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
dependencies.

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
regenerates adjoints when the primal inputs change. `make adjoint` only generates
code; `make clean` removes generated code and diagnostics, build/test binaries,
objects and Python caches. The next build regenerates them from the retained
sources and scripts. Simulation results are preserved.

## Requirements and supported controls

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
preconditioning remain available. The optimizer controls are those of `src`:
`niter`, `nls` (default 20), `npair`, `ftol`, `gtol`, `bound` and `preco`;
the legacy `tol`, `c1` and `c2` are accepted but ignored. Nonflat surfaces retain the requirement
`freesurf=1 computing_box=0`. With `computing_box=1`, integer element selections
are held fixed during differentiation, as in `src`; the selection itself can
be nonsmooth when velocity changes. Source, geometry and attenuation inversion
are outside this elastic Vp/Vs implementation.

The gradient files `gvp.bin`/`gvs.bin` contain physical nodal derivatives.
`gradient_final` is the optimizer-coordinate gradient, with the same fixed
objective scaling as the original FWI workflow in mode 1. Mode 4 is unscaled.

## Validation

Validation recorded on 2026-11-15; the optimizer rows were re-run on
2026-12-10 after switching to L-BFGS-B. `make check` regenerates the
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

### Results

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

### Observed Tapenade schedule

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

### Scope and reproducibility

`tests/run_tests.py` creates small 4×4 order-4-element models (17×17 nodes),
160 samples at dt=0.001 s, off-node acquisition and nonuniform data weights.
It compiles the complete application with sanitizers, generates a second reverse
from the same objective with only the `BINOMIAL-CKP` directive removed, and links
that full-tape reference separately. `tests/test_gradient.c` checks the complete
misfit and observes the actual binomial runtime.

The test found misaligned double accesses in the installed `adStack.c`.
`prepare_runtime.py` now creates a local copy with two byte-preserving `memcpy`
replacements; the installed runtime is untouched. C checkpoint-extent/API
repairs are generated by `repair_generated.py` and counted in
`generated/repairs.txt`. No derivative formula or scheduler was hand-implemented.

These tests establish discrete differentiation, checkpoint consistency and the
optimizer workflow. They are not independent physical accuracy tests, large-model
performance measurements or evidence of converged survey recovery.
