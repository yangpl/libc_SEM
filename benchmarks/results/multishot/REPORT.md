# Multishot Vp/Vs benchmark

Four distinct training shots; two held-out shots. Density fixed. Noise-free observations use 24 x 24 elements; inversion uses 16 x 16, both N=4. Same solver, source, time step and boundary conditions: this reduces the spatial inverse crime but is not independent-solver validation.

Accepted updates: 20; objective ratio: 0.0015712.

| Parameter | Full-domain initial model error | Final model error | Interior initial error | Interior final error |
|---|---:|---:|---:|---:|
| vp | 1.7574% | 0.7837% | 3.3698% | 1.2563% |
| vs | 1.7257% | 0.6535% | 3.3605% | 1.0925% |

Model errors use physical-area GLL quadrature, not equal weight per nonuniform node. Interior includes nodes in [200,600] m in both axes.

| Data set | Initial relative residual | Final relative residual | True model on inversion mesh |
|---|---:|---:|---:|
| training | 15.0005% | 0.5946% | 0.3390% |
| held_out | 25.1643% | 1.4144% | 0.3080% |

The true-coarse residual measures discretization mismatch; it is not a strict lower bound on an unconstrained inversion's residual. Final predictions load the saved SEM model directly, without interpolation loss.

Anomaly-template coefficients (rows: recovered Vp, Vs; columns: true fractional Vp, Vs templates; ideal identity):

```text
[[ 0.84756  0.02046]
 [-0.02526  0.96612]]
```

These two coefficients per model summarize template recovery/leakage; they do not measure all artifacts or establish identifiability.

Inversion wall time: 80.79 s on four local MPI ranks (no scaling claim).

Acceptance checks: PASS

The recovered models retain visible oscillations at the element/node scale despite the small data residual. Smooth model parameterization or regularization, with checks that the gradient remains consistent, is the next recovery-quality priority.

Remaining work: limited-aperture surveys, noise and source errors, regularization, harder initial models, multi-frequency continuation, oblique boundary accuracy, and independent heterogeneous observations. Timings are descriptive only; other experiments ran concurrently.

![Models](models.png)
![Convergence](convergence.png)
![Traces](traces.png)
