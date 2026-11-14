# run_fwd_topo

Forward-modeling example for [`src`](../src) with non-flat topography.

This example uses a milder sinusoidal topography inspired by the hardcoded setup in [`demo_sem2d_viscoelastic/main.c`](../demo_sem2d_viscoelastic/main.c):

```text
z_top(x) = 60 + 20 * cos(2 * pi * 2.5 * x / Lx)
```

with `Lx = 700 m` for this smaller forward-modeling case.

## Contents

- `generate_inputs.py`: writes `topo.txt` and `acqui.txt`
- `run.sh`: generates a wavelet, writes `inputpar.txt`, and runs `sem2d`
- `visualize_result.py`: plots the models, geometry, gathers, snapshots, and topography

This example reuses the regular-grid elastic models from [`run_fwd/models`](../run_fwd/models).

## Build

Build the main solver first:

```bash
cd ../src
make
```

## Run

From this directory:

```bash
bash run.sh
```

Environment overrides supported by `run.sh`:

```bash
NPROC=1 NT=2000 DT=0.0005 FPEAK=8 bash run.sh
```

Notes:

- `run.sh` uses Seismic Unix commands `suwaveform` and `sustrip`.
- The example is configured for one shot by default, so `NPROC=1` is the intended launch.

## Visualize

```bash
python3 visualize_result.py
```

This writes `forward_topography_overview.png`.

The merged solver requires `topography=1 freesurf=1 computing_box=0` to read
this nonflat surface. These settings are included in `run.sh` and `inputpar.txt`.
Historical binary outputs/figures predate the discrete-adjoint repairs; rerun
forward modeling before using this example as a numerical reference.
