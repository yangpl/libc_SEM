# Forward accuracy and multishot FWI experiments

These experiments complement the algebraic tests in `tests/`. They use current
production operators, deterministic generated inputs, and isolated output
directories. No Seismic Unix or external model download is required.

From the repository root, with MPI/FFTW/compiler requirements from the main
README and Python packages NumPy, SciPy and Matplotlib installed:

```bash
python3 benchmarks/accuracy.py
python3 benchmarks/multishot.py --iterations 20
```

Default outputs are `benchmarks/runs/accuracy` and `benchmarks/runs/multishot`.
Each command refuses an existing output directory. For another experiment:

```bash
python3 benchmarks/accuracy.py --output benchmarks/runs/accuracy-02
python3 benchmarks/multishot.py --output benchmarks/runs/multishot-02 --iterations 30
```

The multishot launcher uses OpenMPI `--oversubscribe`: six ranks for observation
and prediction runs, four for inversion. One rank owns one shot. Allow several
minutes on a workstation; no performance scaling claim is attached to the
recorded wall times. Results from the completed 2026-11-14 runs are retained in
[accuracy](results/accuracy/REPORT.md) and
[multishot](results/multishot/REPORT.md). Raw binary products remain locally;
the ignore file excludes them from version control. Regenerate raw products
with the commands above when using a checkout containing only reports.

Each run stores solver logs, argument vectors and wall times in `run.json`.
`provenance.json` records source and executable hashes, compiler/MPI versions
and the dirty Git state; `analysis_provenance.json` separately identifies the
analysis scripts and Python packages. `results.json` contains metrics and
acceptance checks; `REPORT.md` and PNG figures provide readable results.
The scripts exit unsuccessfully on solver failure or a failed acceptance check,
retaining the outputs for diagnosis. These gates apply to these cases, not to
arbitrary media, meshes or acquisitions.

To recompute plots/metrics without repeating simulations, use an output folder
that still contains its raw solver outputs:

```bash
python3 benchmarks/accuracy.py --output benchmarks/runs/accuracy --analyze
python3 benchmarks/multishot.py --output benchmarks/runs/multishot --analyze
```

## Independent forward reference

`accuracy.py` compares the production executable with the analytic
infinite-space, homogeneous 2D elastic Green tensor. For the Fourier convention
`exp(+i omega t)`, the scalar outgoing Green function is
`g_c(r) = -i H_0^(2)(omega r/c)/4`. With `ks=omega/Vs`, the tensor is

```text
G_ij = [ks² gs delta_ij + partial_i partial_j(gs-gp)] / (rho omega²).
```

The implementation differentiates the radial Hankel functions analytically,
then convolves the tensor with a Ricker force through a padded FFT. The source
has effectively zero DC; the zero-frequency tensor bin is set to zero. Doubling
FFT padding checks periodic-tail contamination. Neither amplitude nor timing
is fitted to the numerical traces.

- Medium: Vp=2400 m/s, Vs=1200 m/s, rho=2000 kg/m³; 2400 m square domain.
- Vertical point force at its center; 12 Hz Ricker, delayed 0.15 s.
- Receivers at relative `(z,x)` offsets `(200,0)`, `(0,200)`, `(150,200)` m.
  These sample P-dominated, S-dominated and mixed radiation, including `ux`.
- Recording ends at 0.5 s, before a boundary reflection can return.
- N=4 mesh sweep: 24, 36, 48, 64, 80 elements per axis at dt=0.25 ms.
- Point-force time sweep: dt=1, 0.5, 0.25 ms at 64 elements per axis.
  This reaches a spatial-error floor and shows space/time error cancellation;
  it must not be used to infer the integrator's time order.

Force samples are generated at `(n+1/2)dt`, the time of the solver's kick;
recorded displacement sample `n` is at `(n+1)dt`. The reference accounts for
that half-sample difference. Treating both as `n dt` would add a spurious
first-order phase error. Existing example wavelets need not be reinterpreted
for internally consistent FWI, but this convention matters for physical timing.

`plane_pulse.c` initializes analytic upgoing plane Gaussian displacement and
velocity, then calls production mass, stiffness, ABC and time-step functions.
For normal incidence at a traction-free top, the displacement reflection
coefficient is +1 for both P and S polarization; at an ideal impedance top,
it is zero. The center-column profile is evaluated before lateral boundaries
can affect it. Gaussian center/width are 240/40 m, domain depth/width
1000/2400 m, P/S speeds as above. At the final time (0.2 s for P, 0.4 s for S),
the incident pulse has exited the top and the free-surface reflected pulse
has returned to depth 240 m. Surface displacement should peak at twice the
incident peak for the free top, once for the impedance top.

Boundary checks use h=50 m, N=4 and dt=0.5 ms. A separate reflected P-pulse
experiment uses h=25 m and dt=0.5, 0.25, 0.125 ms to isolate temporal convergence.
Errors use physical-depth GLL quadrature. These are normal-incidence tests;
oblique conversion, corners, Rayleigh waves and heterogeneous forward accuracy
remain future checks. Local impedance absorption is not a PML.

## Multishot benchmark

`multishot.py` generates an 800 m square, constant-density model. The true
model has a +10% Gaussian Vp anomaly and a separate -10% Gaussian Vs anomaly;
both velocities start homogeneous at 2000/1000 m/s. There are four surrounding
training sources, two held-out sources, and 28 two-component receivers per
shot. The source is a 6 Hz vertical Ricker force delayed 0.25 s. The recording
has 2000 steps of 0.5 ms, with a free top and absorbing other edges.

Observations use 24×24 elements; inversion uses 16×16, N=4 in both. Density,
wavelet, time step and boundary treatment are known exactly. The differing
meshes reduce the spatial inverse crime; this is still a noise-free, same-solver
experiment with favorable surrounding illumination, not a realistic field
survey or independent heterogeneous reference.

Joint logarithmic Vp/Vs inversion uses bounded L-BFGS, 20 accepted updates by
default, `dr=1`, `computing_box=0`, `nc=40`, `preco=0`, unit data weights and
no mute or regularization. Vp bounds are 1600–2500 m/s; Vs bounds are
750–1250 m/s. Neither held-out shot contributes to the objective or its
gradient. The retained results and figures were produced with the earlier
projected-Armijo L-BFGS recorded in their `provenance.json`; the current `src`
runs L-BFGS-B, so re-running changes trajectories, evaluation counts and the
reported numbers.

`forward_sem.c` loads the accepted native SEM log(Vp),log(Vs) arrays and calls
production forward modeling. This avoids errors from a SEM-to-regular-grid
round trip. It is a benchmark-only driver, not a general restart interface.
The training residual ratio from these predictions must reproduce the
optimizer's ratio. Initial, final and true-model predictions on the inversion
mesh are compared with observations for both training and held-out shots.
The true-model discrepancy measures mesh mismatch, not a strict misfit floor.

Model errors are relative physical-area L2 norms using assembled GLL weights,
reported over the full domain and an interior 200–600 m region. A least-squares
projection onto the two true fractional-anomaly templates reports recovery
and cross-talk coefficients (ideal matrix: identity). The figures deliberately
show the unsmoothed nodal model: visible element/node-scale oscillations remain.
Smooth parameterization or regularization is the next recovery-quality step,
followed by noise/source uncertainty and limited-aperture experiments.
