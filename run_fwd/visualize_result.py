#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def parse_inputpar(path: Path) -> dict[str, str]:
    params: dict[str, str] = {}
    for raw_line in path.read_text().splitlines():
        line = raw_line.split("//", 1)[0].strip()
        if not line or line.startswith("=") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        params[key.strip()] = value.strip()
    return params


def load_float_grid(path: Path, nz: int, nx: int) -> np.ndarray | None:
    if not path.exists():
        return None
    data = np.fromfile(path, dtype=np.float32)
    expected = nz * nx
    if data.size != expected:
        raise ValueError(f"{path} contains {data.size} floats, expected {expected}")
    # The C code allocates regular grids as field_fd[ix][iz], with z as the
    # fastest dimension in memory. Reshape as (nx, nz) first, then transpose to
    # the plotting-friendly (nz, nx) layout.
    return data.reshape(nx, nz).T


def read_acquisition(path: Path) -> list[dict[str, np.ndarray | tuple[float, float, float]]]:
    shots: list[dict[str, np.ndarray | tuple[float, float, float]]] = []
    current_source: tuple[float, float, float] | None = None
    receivers: list[tuple[float, float, float]] = []

    with path.open() as f:
        for line in f:
            stripped = line.strip()
            if not stripped:
                continue
            z, x, y, _, _, isreceiver = stripped.split()
            point = (float(z), float(x), float(y))
            if int(isreceiver) == 0:
                if current_source is not None:
                    shots.append(
                        {
                            "source": current_source,
                            "receivers": np.asarray(receivers, dtype=float),
                        }
                    )
                current_source = point
                receivers = []
            else:
                receivers.append(point)

    if current_source is not None:
        shots.append(
            {
                "source": current_source,
                "receivers": np.asarray(receivers, dtype=float),
            }
        )
    return shots


def load_gather(path: Path, nt: int, nrec: int) -> np.ndarray | None:
    if not path.exists():
        return None
    data = np.fromfile(path, dtype=np.float32)
    expected = nt * nrec
    if data.size != expected:
        raise ValueError(f"{path} contains {data.size} floats, expected {expected}")
    # The solver stores gathers as data[irec][it], so the raw binary is laid
    # out as (nrec, nt). Transpose to (nt, nrec) for plotting.
    return data.reshape(nrec, nt).T


def imshow_field(ax, data: np.ndarray | None, title: str, extent=None, cmap="seismic") -> None:
    if data is None:
        ax.set_title(f"{title}\nmissing")
        ax.axis("off")
        return
    vmax = np.max(np.abs(data))
    if vmax == 0:
        vmax = 1.0
    im = ax.imshow(data, aspect="auto", cmap=cmap, extent=extent, vmin=-vmax, vmax=vmax)
    ax.set_title(title)
    plt.colorbar(im, ax=ax, shrink=0.8)


def plot_model(ax, data: np.ndarray | None, title: str, x: np.ndarray, z: np.ndarray) -> None:
    if data is None:
        ax.set_title(f"{title}\nmissing")
        ax.axis("off")
        return
    im = ax.imshow(
        data,
        extent=[x.min(), x.max(), z.max(), z.min()],
        aspect="auto",
        cmap="viridis",
    )
    ax.set_title(title)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("z (m)")
    plt.colorbar(im, ax=ax, shrink=0.8)


def main() -> None:
    parser = argparse.ArgumentParser(description="Visualize run_fwd outputs from sem2d.")
    parser.add_argument("--dir", default=".", help="run directory containing inputpar.txt")
    parser.add_argument("--shot", type=int, default=0, help="shot index to visualize")
    parser.add_argument(
        "--output",
        default="forward_modeling_overview.png",
        help="output PNG filename",
    )
    args = parser.parse_args()

    base = Path(args.dir).resolve()
    params = parse_inputpar(base / "inputpar.txt")

    nt = int(params["nt"])
    dt = float(params["dt"])
    n1 = int(params["n1"])
    n2 = int(params["n2"])
    d1 = float(params["d1"])
    d2 = float(params["d2"])

    x = np.arange(n2) * d2
    z = np.arange(n1) * d1
    t = np.arange(nt) * dt

    shots = read_acquisition(base / params["acquifile"])
    if args.shot < 0 or args.shot >= len(shots):
        raise ValueError(f"shot index {args.shot} out of range 0..{len(shots)-1}")
    shot = shots[args.shot]
    receivers = shot["receivers"]
    nrec = int(receivers.shape[0])
    rx = receivers[:, 1] if nrec else np.arange(1)

    wavelet = np.fromfile(base / params["wltfile"], dtype=np.float32)
    if wavelet.size != nt:
        raise ValueError(f"wavelet has {wavelet.size} samples, expected {nt}")

    vp = load_float_grid(base / params["vpfile"], n1, n2)
    vs = load_float_grid(base / params["vsfile"], n1, n2)
    rho = load_float_grid(base / params["rhofile"], n1, n2)
    uz = load_float_grid(base / "uz.bin", n1, n2)
    ux = load_float_grid(base / "ux.bin", n1, n2)
    vz = load_gather(base / f"dat_vz{args.shot:04d}", nt, nrec)
    vx = load_gather(base / f"dat_vx{args.shot:04d}", nt, nrec)

    fig, axes = plt.subplots(3, 3, figsize=(15, 11), constrained_layout=True)

    axes[0, 0].plot(t, wavelet, color="black", linewidth=1.2)
    axes[0, 0].set_title("Source wavelet")
    axes[0, 0].set_xlabel("Time (s)")
    axes[0, 0].set_ylabel("Amplitude")
    axes[0, 0].grid(True, alpha=0.25)

    plot_model(axes[0, 1], vp, "vp model (m/s)", x, z)
    plot_model(axes[0, 2], vs, "vs model (m/s)", x, z)
    plot_model(axes[1, 0], rho, "rho model", x, z)

    gather_extent = [rx.min(), rx.max(), t.max(), t.min()] if nrec else None
    imshow_field(axes[1, 1], vz, f"vz gather, shot {args.shot}", extent=gather_extent)
    axes[1, 1].set_xlabel("Receiver x (m)")
    axes[1, 1].set_ylabel("Time (s)")

    imshow_field(axes[1, 2], vx, f"vx gather, shot {args.shot}", extent=gather_extent)
    axes[1, 2].set_xlabel("Receiver x (m)")
    axes[1, 2].set_ylabel("Time (s)")

    snapshot_extent = [x.min(), x.max(), z.max(), z.min()]
    imshow_field(axes[2, 0], uz, "uz snapshot", extent=snapshot_extent)
    axes[2, 0].set_xlabel("x (m)")
    axes[2, 0].set_ylabel("z (m)")

    imshow_field(axes[2, 1], ux, "ux snapshot", extent=snapshot_extent)
    axes[2, 1].set_xlabel("x (m)")
    axes[2, 1].set_ylabel("z (m)")

    src_z, src_x, _ = shot["source"]
    axes[2, 2].plot(receivers[:, 1], receivers[:, 0], ".", ms=3, label="receivers")
    axes[2, 2].plot([src_x], [src_z], "r*", ms=12, label="source")
    axes[2, 2].set_xlim(x.min(), x.max())
    axes[2, 2].set_ylim(z.max(), z.min())
    axes[2, 2].set_title(f"Geometry, shot {args.shot}")
    axes[2, 2].set_xlabel("x (m)")
    axes[2, 2].set_ylabel("z (m)")
    axes[2, 2].legend(loc="best")
    axes[2, 2].grid(True, alpha=0.25)

    fig.suptitle("SEM 2D forward-modeling overview", fontsize=14)
    output = base / args.output
    fig.savefig(output, dpi=180)
    print(f"saved {output}")


if __name__ == "__main__":
    main()
