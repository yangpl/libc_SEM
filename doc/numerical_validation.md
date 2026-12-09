# Numerical repairs and validation

The first repair stage establishes a consistent elastic forward/adjoint pair.
It does not establish physical accuracy on an independent benchmark, convergence
of a realistic inversion, or a publication-level efficiency advantage.

## Reproduce the checks

From the repository root:

```sh
python3 tests/run_tests.py
```

Requirements: GCC, an OpenMPI-compatible `mpicc`/`mpirun`, FFTW3, Python and NumPy.
The tests build current sources in a temporary directory and generate all their
inputs without Seismic Unix. By default they use AddressSanitizer and
UndefinedBehaviorSanitizer. Leak detection remains enabled for the non-MPI
kernel tests; it is disabled for MPI executables because the runtime retains
allocations at shutdown. Override compiler flags through `TEST_CFLAGS` if
sanitizers are unavailable. The MPI test uses two ranks and `--oversubscribe`.

The tiny propagation case intentionally tests the algebraic discrete operator;
its mesh is not a dispersion-converged physical reference.

## Repairs

- Separate element-coordinate weights from FD-grid interpolation weights.
  Preserve bilinear interpolation at domain edges and account for coordinate
  origins in both projection directions.
- Rebuild the diagonal mass from zero at every model evaluation, including
  after its storage has held the inverse mass. Reject invalid element Jacobians.
- Store checkpoint states **before** each indexed step, including the initial
  zero state at index 0. Replay with the replay index, handle exhausted slots
  and duplicate checkpoint positions, and accumulate every selected time sample.
- Replace continuous-kernel/valence scaling with derivatives of the implemented
  discrete time step, mass assembly, stiffness assembly and absorbing boundaries.
- Initialize optimizer state and bounds pointers, reject invalid curvature pairs,
  preserve the objective gradient when preconditioning, restore parameters and
  gradient after failed line searches, and reject nonphysical/CFL-violating trials.
  Unbounded steps use Wolfe conditions; bounded steps use projected Armijo.
  These repairs applied to the former independent optimizer; both executables
  were later switched to L-BFGS-B (see the optimizer section below).
- Fix acquisition handling at domain edges and shifted origins, reject malformed
  rows/missing rank-assigned shots, validate data-file lengths, and handle the
  front-mute edge cases of near offsets and zero taper length.
- Record the initial objective and every accepted update, including the final
  update at the iteration limit, with sufficient numeric precision.
- Make builds incremental and restrict `make clean` to actual build products.

## Objective and discrete adjoint

The data are displacement samples after the correction phase, even though the
historical filenames are `dat_vz*` and `dat_vx*`. The unscaled objective is

\[
J(m)=\frac12\sum_{s,r,n,c}\left[W_{srnc}
       (P_{src}u^{n+1}-d_{srnc})\right]^2.
\]

There is no time-quadrature factor in this discrete sum. The residual injected
into the displacement adjoint is therefore \(P^T W^2(Pu-d)\). Injection includes
the final recorded sample, before reversing the corresponding forward step.
FWI mode 1 multiplies the objective and gradient by the same fixed factor chosen
at the initial model. Gradient mode 4 leaves both unscaled.

With \(h=\Delta t\), the implemented step is

\[
u_h=u+\tfrac h2v,\qquad
D a=f-Ku_h-Cv,\qquad
v'=v+ha,\qquad u'=u_h+\tfrac h2v',
\]

where \(D=M+\tfrac h2\operatorname{diag}(C\mathbf1)\) matches the existing
boundary mass modification. Absorbing edges remain axis-aligned in the
supported meshes, including the nonflat free-top case, so their damping is component-diagonal. A physical
extension to sloping absorbing edges needs the coupled boundary solve; that
extension is not provided by this repair.

Given adjoints \(\lambda_u,\lambda_v\) of \((u',v')\), reverse the step as

\[
\widetilde\lambda_v=\lambda_v+\tfrac h2\lambda_u,\qquad
q=hD^{-T}\widetilde\lambda_v,
\]
\[
\lambda_{u,\mathrm{old}}=\lambda_u-K^Tq,\qquad
\lambda_{v,\mathrm{old}}=\widetilde\lambda_v-C^Tq
  +\tfrac h2\lambda_{u,\mathrm{old}}.
\]

The parameter variation for that step is

\[
\delta J_n=-q^T\left[(\delta K)u_h+(\delta M)a
 +(\delta C)v+\tfrac h2\operatorname{diag}((\delta C)\mathbf1)a\right].
\]

`adjoint_step.c` implements the reverse operations. `build_gradient.c` assembles
nodal Euclidean derivatives, including each element's GLL weights and Jacobian.
Contributions at shared nodes are **summed**, not averaged by valence. Boundary
terms differentiate both damping and the modified mass. The existing chain rule
then converts stiffness derivatives to density, P-wave velocity and S-wave
velocity and applies the logarithmic parameter transformation.

## Defaults and approximation controls

- `dr=1` is now the default. It accumulates the exact discrete derivative at every
  step. `dr>1` subsamples parameter contributions and multiplies them by `dr`;
  this is an approximate gradient, not automatically justified by a Nyquist claim.
- `computing_box=0` is now the default. `computing_box=1` uses the existing
  expanding region. Its adjoint uses the same forward element set. Since the
  region also depends on the maximum model velocity and integer rounding, the
  derivative assumes that set is fixed; changing its selection can introduce
  nonsmoothness. Quantify truncation error before using it in a benchmark.
- `preco=0` is the default. Enabling it applies positive depth scaling to the
  initial inverse-Hessian action. In both executables (L-BFGS-B) this is a
  fixed diagonal change of variables of the solver.
- `nc=nt` with `dr=1` stores every pre-step state and provides a full-storage
  reference. The default checkpoint count remains logarithmic, clamped to the
  available number of samples; this is a heuristic memory choice, not a proof
  of the best wall-time/memory tradeoff.

## Results of the regression suite

Validation run: 2026-11-14, single-precision wavefields and model parameters.

| Check | Result |
|---|---|
| Bilinear-field projection: flat/sloping meshes, zero/shifted origins, boundaries | Maximum absolute error below 2e-6 in the test fields |
| Integrated mass and rebuild after inversion/density change | Analytic mass and exact repeatability checks pass |
| Replay: checkpoint counts 1, 3, 8 and full storage; strides 1, 2, 5, 8 and nt; both boundary/box settings | All four state fields bitwise equal to full storage |
| Discrete step transpose, early/intermediate/late times | Relative dot-product error below 3e-8 |
| Repeated objective/gradient and checkpoint versus full storage, dr=1 | Bitwise equal in the test cases |
| Density, Vp, Vs, joint boundary-inclusive and oscillatory nodal perturbations | Second-order Taylor remainders; best centered-derivative error below 0.12% across tested cases |
| Two identical shots on two MPI ranks | Objective and gradient equal twice the single-shot values |
| Optimizer quadratic checks | L-BFGS-B: strong-Wolfe step, projected step to an active bound, fixed variables and starting-point projection, rejected nonfinite trials, failed-search rollback, evaluation/iteration budgets and invalid arguments pass |
| Three-iteration Vp inversion, bounded/unbounded with preconditioning | Final/initial objective approximately 0.05732 in both runs (0.05173 with the former optimizer) |

An additional run used the supplied 141×141 heterogeneous input model, 25×25
order-4 elements, 2000 time samples, the first shot, `dr=1`, and full-domain
propagation. Observations were regenerated from the true model using the repaired
executable. Three accepted Vp updates reduced the objective from 0.3552883 to
0.2158547 (ratio 0.607548). The global, unweighted SEM-node relative Vp RMS error
changed from 6.677% to 6.597%. This is a workflow check, not evidence of adequate
survey illumination or converged recovery. The run outputs and exact parameter
JSON files were retained at `/tmp/sem_repaired_reference_s_pkqas9` for inspection.

These checks establish consistency of the implemented discrete calculation.
They do not replace an independent solution or mesh/time convergence study.

## Independent accuracy and multishot stage (2026-11-14)

The new [benchmark guide](../benchmarks/README.md) documents methods and exact
reproduction commands. Retained reports and figures are available for
[forward accuracy](../benchmarks/results/accuracy/REPORT.md) and
[joint multishot inversion](../benchmarks/results/multishot/REPORT.md).
Both experiment suites pass their explicit acceptance checks. No production
solver changes were needed in this stage.

The forward comparison uses the analytic 2D infinite-space elastic point-force
Green tensor, evaluated through radial Hankel functions and FFT convolution.
It checks absolute amplitudes and phase without fitted scaling or time shifts.
Source samples are placed at midpoint kicks and data at post-step times.
For N=4 and dt=0.25 ms, the combined waveform relative L2 errors at 24, 36,
48, 64 and 80 elements per axis are 56.144%, 17.025%, 5.226%, 0.938% and
0.228%. This explicitly demonstrates why a CFL-stable mesh alone is not an
accuracy guarantee. Doubling reference FFT padding changes traces by only
7.92e-8 relative L2.

A time sweep on the 64-element mesh does not decrease the point-force error
monotonically: spatial and temporal dispersion partly cancel. A separate
analytic reflected plane P pulse on h=25 m elements isolates time accuracy.
Its errors at dt=0.5, 0.25, 0.125 ms are 0.061992%, 0.015465%, 0.003826%,
with observed orders 2.003 and 2.015. At h=50 m, normal-incidence top-boundary
profile errors are 0.01685%/0.01584% for absorbed P/S pulses and
0.06630%/0.02692% for reflected P/S pulses. Free-surface displacement peaks
are 1.999916 and 2.000001 times the incident peak. These results do not cover
oblique conversion, corners, Rayleigh waves or heterogeneous accuracy.

The multishot experiment uses four distinct training shots and two held-out
shots, with 28 two-component receivers per shot. Observations use 24×24
N=4 elements, inversion uses 16×16; density is fixed, and both Vp and Vs start
homogeneous. All runs use full-domain propagation; inversion uses `dr=1`,
`nc=40`, no preconditioning, no regularization and unit data weights.

After 20 accepted updates (22 objective/gradient evaluations), the objective
ratio is 0.0015712. Full-domain physical-area model errors decrease from
1.7574% to 0.7837% for Vp and 1.7257% to 0.6535% for Vs. Training data residual
decreases from 15.0005% to 0.5946%, held-out residual from 25.1643% to 1.4144%.
The true model evaluated on the inversion mesh differs from fine observations
by 0.3390%/0.3080% for training/held-out data. This quantifies mesh mismatch,
not a strict achievable-misfit floor. Native-SEM final predictions reproduce
the optimizer's residual ratio without a regular-grid interpolation round trip.

The true-anomaly template coefficient matrix is approximately
`[[0.84756, 0.02046], [-0.02526, 0.96612]]` (ideal: identity). The unsmoothed
recovered models still exhibit element/node-scale oscillations. Small data
residual and low template leakage do not imply artifact-free recovery. A
smooth parameterization or regularization could address these artifacts; it is
deferred while developing topographic workflows. The current survey is
noise-free, uses surrounding illumination,
and shares the solver/source/boundary physics between observations and
inversion; it is not an independent heterogeneous or field-data validation.

## Topographic joint Vp/Vs template (2026-11-14)

The [run_fwi template](../run_fwi/README.md) now generates or reads a fixed
nonflat free surface, places sources/receivers relative to its represented
geometry, models fresh observations, and inverts both supplied initial Vp and
Vs models with fixed density. No regularization was introduced.

`topography=1` reads finite ASCII `z x` samples, requires strictly increasing x
covering the domain and `zmin <= z < zmax`, and leaves the input file unchanged.
Samples are interpolated onto horizontal element edges; the existing bilinear
mapping builds the terrain-following mesh with vertical sides and a flat
bottom. The free top remains a natural zero-traction boundary in the weak form.
`freesurf=1 computing_box=0` is required for this option: sloping absorbing
edges need a coupled mass treatment, and expanding boxes are not validated
for warped cells. The surface itself is not an inverted parameter.

The forward and optimizer CFL checks now use twice the smallest singular
value of the mapping Jacobian at element corners, including skew/compression.
This remains the code's CFL diagnostic, not a proof of stability for arbitrary
mesh distortion. Acquisition coordinates within a few float ulps of a boundary
are snapped onto it to avoid rejecting rounded surface coordinates; points
genuinely above the surface are still rejected.

The sanitizer regression suite now also covers explicit flat-input equivalence
(bitwise), nonflat two-distinct-shot transpose/Taylor tests, exact replay on
warped cells, preserved input files, and invalid topography/unsupported-option
rejection. Nonflat transpose errors were 3.77e-8; best centered Vp/Vs derivative
errors were 4.78e-5 and 3.99e-5, with second-order Taylor remainders. Rounded
surface acquisition was exercised in both a small regression case and the
four-shot template geometry.

A four-shot, three-update smoke run uses 25×25 N=4 elements, nt=2500,
dt=0.0004 s, the supplied heterogeneous models, an 8 Hz source, sinusoidal
surface depths of 10–40 m, and 45 receivers per shot. Its objective decreased
from 0.4138843 to 0.02480458 (ratio 0.0599312). Physical-area relative model
errors changed from 6.92536% to 6.92427% (Vp) and 6.92536% to 6.92079% (Vs).
Both parameter blocks updated; this short run checks the workflow, not
convergence or independent topographic scattering accuracy. Local inputs,
outputs, checksums and launch records were archived with the former
`run_fwi/topography_smoke` directory in
`/home/yangp/Documents/libc_SEM_archives/run_fwi_before_simplification_20261115_062857.tar.gz`.
The current template is a direct `run_fwi/run.sh` workflow; generated files
now stay in `run_fwi/results/`.

## L-BFGS-B optimizer (2026-12-09, `src_tapenade` 2026-12-10)

Neither executable contains the former independent L-BFGS/line-search
implementation. `src` calls the standalone L-BFGS-B solver (`src/lbfgsb.c`, copied unchanged from
`demo_lbfgsb`) through the driver in `src/do_fwi.c`: generalized Cauchy point,
subspace conjugate-gradient minimization and a strong-Wolfe line search with
fixed `c1=1e-4`, `c2=0.9`. The solver works in double precision on the
logarithmic parameters; each evaluation converts to the float vector of
`fg_fwi` and scales the gradient back. A nonphysical or CFL-violating trial
returns a nonfinite misfit and is rejected by the line search; a nonfinite
initial model aborts the run. Bounds are enforced by the algorithm (the initial
model is projected into the box), and `preco=1` is a fixed depth-weighted
diagonal change of variables with unit-RMS weights. The legacy `tol`, `c1`,
`c2` parameters are parsed but ignored (with a warning); `ftol` and `gtol` map
to the library stopping tests and default to disabled, and `nls` defaults to
20. `src_tapenade` was switched the same way on 2026-12-10, with an identical
local copy of the solver and the same driver restricted to Vp/Vs, so
`include/opt.h` was removed as well. Its standalone regression
(`make -C src_tapenade check`) passes with sanitizers: forward parity,
full-tape equality, checkpoint and Taylor results are unchanged, the two-shot
topographic three-update ratio is 0.06864843 both bounded and unbounded
(0.05999753 with the former optimizer), and the optimizer unit test runs there
too.

The gradient engine is unchanged; `fg_fwi.c` only factored the depth-weight
computation out of `precondition()` with the same expression order. The
optimizer unit test (ASan/UBSan) and the sanitizer regression suite pass, and
`iterate.txt`, `param_final` and `gradient_final` keep their formats.
Two-rank mode-1 runs log once per accepted update on rank 0. Short runs reach
an active upper bound exactly, and `ftol`/`gtol` terminate with the convergence
message. The convergence figures retained in `benchmarks/` and `run_fwi/` were
produced with the former optimizer and have not been regenerated.

## Next stages toward publication

1. Independently validate nonflat free-surface propagation and run longer joint
   Vp/Vs inversions with the new topographic acquisition template.
2. Extend independent accuracy checks to oblique conversion, Rayleigh waves,
   absorbing-boundary/corner reflections and heterogeneous media. Regenerate
   the full supplied survey before interpreting its old outputs. Existing
   binary outputs used the old interpolation/gradient and are not validation of
   the repaired solver. Generate every shot before a survey-wide inversion; the
   supplied scripts currently select only the first shot with `-np 1`.
3. Extend multishot Vp/Vs recovery to limited aperture, harder starting models,
   noise and source errors, and independent-solver observations. Establish
   broader parameter identifiability before interpreting density inversion.
4. Quantify gradient/model error versus memory and wall time for checkpoint
   budgets, `dr>1`, and `computing_box=1`, relative to the verified baseline.
5. The viscoelastic demo remains separate; attenuation and its memory-variable adjoint are later
   extensions. RTM/source-estimation dispatch also remains unfinished.
