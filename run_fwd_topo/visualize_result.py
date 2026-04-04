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


def load_regular_grid(path: Path, nz: int, nx: int) -> np.ndarray | None:
    if not path.exists():
        return None
    data = np.fromfile(path, dtype=np.float32)
    expected = nz * nx
    if data.size != expected:
        raise ValueError(f"{path} contains {data.size} floats, expected {expected}")
    return data.reshape(nx, nz).T


def load_gather(path: Path, nt: int, nrec: int) -> np.ndarray | None:
    if not path.exists():
        return None
    data = np.fromfile(path, dtype=np.float32)
    expected = nt * nrec
    if data.size != expected:
        raise ValueError(f"{path} contains {data.size} floats, expected {expected}")
    return data.reshape(nrec, nt).T


def read_topography(path: Path) -> tuple[np.ndarray, np.ndarray]:
    topo = np.loadtxt(path)
    z_top = topo[:, 0]
    x_top = topo[:, 1]
    order = np.argsort(x_top)
    return x_top[order], z_top[order]


def read_acquisition(path: Path) -> tuple[tuple[float, float], np.ndarray]:
    source = None
    receivers = []
    with path.open() as f:
        for line in f:
            if not line.strip():
                continue
            z, x, _, _, _, isreceiver = line.split()
            pair = (float(x), float(z))
            if int(isreceiver) == 0:
                source = pair
            else:
                receivers.append(pair)
    if source is None:
        raise ValueError(f"no source found in {path}")
    return source, np.asarray(receivers, dtype=float)


def mask_above_topography(field: np.ndarray, x: np.ndarray, z: np.ndarray, x_top: np.ndarray, z_top: np.ndarray) -> np.ma.MaskedArray:
    topo_on_grid = np.interp(x, x_top, z_top)
    mask = z[:, None] < topo_on_grid[None, :]
    return np.ma.array(field, mask=mask)


def plot_masked_field(ax, field: np.ndarray | None, title: str, x: np.ndarray, z: np.ndarray, x_top: np.ndarray, z_top: np.ndarray) -> None:
    if field is None:
        ax.set_title(f"{title}\nmissing")
        ax.axis("off")
        return
    masked = mask_above_topography(field, x, z, x_top, z_top)
    vmax = float(np.max(np.abs(masked.compressed()))) if masked.count() else 1.0
    if vmax == 0.0:
        vmax = 1.0
    im = ax.imshow(masked, extent=[x.min(), x.max(), z.max(), z.min()], aspect="auto", cmap="seismic", vmin=-vmax, vmax=vmax)
    ax.plot(x_top, z_top, "k-", linewidth=1.0)
    ax.set_title(title)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("z (m)")
    plt.colorbar(im, ax=ax, shrink=0.8)


def plot_model(ax, field: np.ndarray | None, title: str, x: np.ndarray, z: np.ndarray, x_top: np.ndarray, z_top: np.ndarray) -> None:
    if field is None:
        ax.set_title(f"{title}\nmissing")
        ax.axis("off")
        return
    masked = mask_above_topography(field, x, z, x_top, z_top)
    im = ax.imshow(masked, extent=[x.min(), x.max(), z.max(), z.min()], aspect="auto", cmap="viridis")
    ax.plot(x_top, z_top, "w-", linewidth=1.0)
    ax.set_title(title)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("z (m)")
    plt.colorbar(im, ax=ax, shrink=0.8)


def main() -> None:
    parser = argparse.ArgumentParser(description="Visualize topographic forward-modeling outputs.")
    parser.add_argument("--dir", default=".", help="run directory")
    parser.add_argument("--output", default="forward_topography_overview.png", help="output PNG filename")
    args = parser.parse_args()

    base = Path(args.dir).resolve()
    params = parse_inputpar(base / "inputpar.txt")

    nt = int(params["nt"])
    dt = float(params["dt"])
    n1 = int(params["n1"])
    n2 = int(params["n2"])
    d1 = float(params["d1"])
    d2 = float(params["d2"])
    xmin = float(params.get("xmin", "0"))
    xmax = float(params.get("xmax", str(xmin + (n2 - 1) * d2)))

    x = np.linspace(xmin, xmax, n2)
    z = np.arange(n1) * d1
    t = np.arange(nt) * dt

    x_top, z_top = read_topography(base / "topo.txt")
    source, receivers = read_acquisition(base / "acqui.txt")
    nrec = receivers.shape[0]
    rx = receivers[:, 0]

    vp = load_regular_grid((base / params["vpfile"]).resolve(), n1, n2)
    vs = load_regular_grid((base / params["vsfile"]).resolve(), n1, n2)
    uz = load_regular_grid(base / "uz.bin", n1, n2)
    ux = load_regular_grid(base / "ux.bin", n1, n2)
    vz = load_gather(base / "dat_vz0000", nt, nrec)
    vx = load_gather(base / "dat_vx0000", nt, nrec)
    wavelet = np.fromfile(base / "fricker.bin", dtype=np.float32)

    fig, axes = plt.subplots(3, 3, figsize=(15, 11), constrained_layout=True)

    axes[0, 0].plot(t, wavelet, color="black", linewidth=1.2)
    axes[0, 0].set_title("Source wavelet")
    axes[0, 0].set_xlabel("Time (s)")
    axes[0, 0].set_ylabel("Amplitude")
    axes[0, 0].grid(True, alpha=0.25)

    plot_model(axes[0, 1], vp, "vp model (m/s)", x, z, x_top, z_top)
    plot_model(axes[0, 2], vs, "vs model (m/s)", x, z, x_top, z_top)

    gather_extent = [rx.min(), rx.max(), t.max(), t.min()]
    for ax, data, title in [(axes[1, 0], vz, "vz gather"), (axes[1, 1], vx, "vx gather")]:
        vmax = float(np.max(np.abs(data))) if data is not None else 1.0
        if vmax == 0.0:
            vmax = 1.0
        im = ax.imshow(data, extent=gather_extent, aspect="auto", cmap="seismic", vmin=-vmax, vmax=vmax)
        ax.set_title(title)
        ax.set_xlabel("Receiver x (m)")
        ax.set_ylabel("Time (s)")
        plt.colorbar(im, ax=ax, shrink=0.8)

    axes[1, 2].plot(x_top, z_top, "k-", linewidth=1.5, label="topography")
    axes[1, 2].plot(receivers[:, 0], receivers[:, 1], ".", ms=3, label="receivers")
    axes[1, 2].plot([source[0]], [source[1]], "r*", ms=12, label="source")
    axes[1, 2].set_xlim(x.min(), x.max())
    axes[1, 2].set_ylim(z.max(), z.min())
    axes[1, 2].set_title("Geometry")
    axes[1, 2].set_xlabel("x (m)")
    axes[1, 2].set_ylabel("z (m)")
    axes[1, 2].legend(loc="best")
    axes[1, 2].grid(True, alpha=0.25)

    plot_masked_field(axes[2, 0], uz, "uz snapshot", x, z, x_top, z_top)
    plot_masked_field(axes[2, 1], ux, "ux snapshot", x, z, x_top, z_top)

    axes[2, 2].plot(x_top, z_top, color="black", linewidth=1.5)
    axes[2, 2].fill_between(x_top, 0.0, z_top, color="lightgray")
    axes[2, 2].set_xlim(x.min(), x.max())
    axes[2, 2].set_ylim(z.max(), z.min())
    axes[2, 2].set_title("Topography profile")
    axes[2, 2].set_xlabel("x (m)")
    axes[2, 2].set_ylabel("z (m)")
    axes[2, 2].grid(True, alpha=0.25)

    fig.suptitle("SEM 2D forward modeling with topography", fontsize=14)
    output = base / args.output
    fig.savefig(output, dpi=180)
    print(f"saved {output}")


if __name__ == "__main__":
    main()
