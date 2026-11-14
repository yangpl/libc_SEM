# Independent forward accuracy results

Errors use analytic amplitudes and timing, with no fitted scale or shift.

| Elements per axis | dt (ms) | Waveform relative L2 error |
|---:|---:|---:|
| 24 | 0.25 | 56.14360% |
| 36 | 0.25 | 17.02456% |
| 48 | 0.25 | 5.22634% |
| 64 | 0.25 | 0.93778% |
| 64 | 0.5 | 0.90965% |
| 64 | 1 | 0.90702% |
| 80 | 0.25 | 0.22783% |

The point-force time sweep reaches a spatial error floor with partial space/time dispersion cancellation; it is not evidence of temporal convergence.

| P-pulse dt (ms), h=25 m | Relative profile error | Observed time order |
|---:|---:|---:|
| 0.5 | 0.061992% | — |
| 0.25 | 0.015465% | 2.003 |
| 0.125 | 0.003826% | 2.015 |

| Normal-incidence test | Profile error / incident norm | Surface peak / incident peak |
|---|---:|---:|
| plane_P_free0 | 0.01685% | 0.999988 |
| plane_P_free1 | 0.06630% | 1.999916 |
| plane_S_free0 | 0.01584% | 0.999987 |
| plane_S_free1 | 0.02692% | 2.000001 |

Doubling reference FFT padding changes traces by 7.92e-08 relative L2.

Acceptance checks: PASS

These boundary tests cover normal incidence on a flat top. Oblique incidence, mode conversion, corners and Rayleigh waves remain unvalidated.

![Point traces](point_traces.png)
![Refinement](refinement.png)
![Boundary profiles](boundary_profiles.png)
