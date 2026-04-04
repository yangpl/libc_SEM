#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri


def load_fd_grid(path: Path, nz: int, nx: int) -> np.ndarray:
    data = np.fromfile(path, dtype=np.float32)
    expected = nz * nx
    if data.size != expected:
        raise ValueError(f"{path} contains {data.size} floats, expected {expected}")
    # The C writer stores field_fd[ix][iz], so raw memory is (nx, nz).
    return data.reshape(nx, nz).T


def load_topography(path: Path) -> tuple[np.ndarray, np.ndarray]:
    topo = np.loadtxt(path)
    if topo.ndim != 2 or topo.shape[1] < 2:
        raise ValueError(f"invalid topography file: {path}")
    z_top = topo[:, 0]
    x_top = topo[:, 1]
    order = np.argsort(x_top)
    return x_top[order], z_top[order]


def mask_above_topography(field: np.ndarray, x: np.ndarray, z: np.ndarray, x_top: np.ndarray, z_top: np.ndarray) -> np.ma.MaskedArray:
    topo_on_grid = np.interp(x, x_top, z_top)
    mask = z[:, None] < topo_on_grid[None, :]
    return np.ma.array(field, mask=mask)


def load_sem_wavefield(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    data = np.loadtxt(path)
    if data.ndim != 2 or data.shape[1] < 4:
        raise ValueError(f"invalid SEM wavefield file: {path}")
    z = data[:, 0]
    x = data[:, 1]
    uz = data[:, 2]
    ux = data[:, 3]
    return x, z, uz, ux


def plot_fd(ax, field: np.ndarray, title: str, x: np.ndarray, z: np.ndarray, x_top: np.ndarray, z_top: np.ndarray) -> None:
    masked = mask_above_topography(field, x, z, x_top, z_top)
    vmax = float(np.max(np.abs(masked.compressed()))) if masked.count() else 1.0
    if vmax == 0.0:
        vmax = 1.0
    im = ax.imshow(
        masked,
        extent=[x.min(), x.max(), z.max(), z.min()],
        aspect="auto",
        cmap="seismic",
        vmin=-vmax,
        vmax=vmax,
    )
    ax.plot(x_top, z_top, "k-", linewidth=1.0)
    ax.set_title(title)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("z (m)")
    plt.colorbar(im, ax=ax, shrink=0.8)


def plot_sem(ax, x: np.ndarray, z: np.ndarray, field: np.ndarray, title: str, x_top: np.ndarray, z_top: np.ndarray) -> None:
    triang = mtri.Triangulation(x, z)
    vmax = float(np.max(np.abs(field)))
    if vmax == 0.0:
        vmax = 1.0
    tcf = ax.tricontourf(triang, field, levels=200, cmap="seismic", vmin=-vmax, vmax=vmax)
    ax.plot(x_top, z_top, "k-", linewidth=1.0)
    ax.set_title(title)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("z (m)")
    ax.set_xlim(x.min(), x.max())
    ax.set_ylim(z.max(), z.min())
    plt.colorbar(tcf, ax=ax, shrink=0.8)


def infer_square_size(path: Path) -> int:
    n = np.fromfile(path, dtype=np.float32).size
    side = int(round(np.sqrt(n)))
    if side * side != n:
        raise ValueError(f"cannot infer square grid dimensions from {path}: {n} samples")
    return side


def main() -> None:
    parser = argparse.ArgumentParser(description="Visualize the viscoelastic SEM demo results.")
    parser.add_argument("--dir", default=".", help="demo directory")
    parser.add_argument("--nnz", type=int, default=None, help="number of FD grid points in z")
    parser.add_argument("--nnx", type=int, default=None, help="number of FD grid points in x")
    parser.add_argument("--xmax", type=float, default=3200.0, help="physical x extent in meters")
    parser.add_argument("--zmax", type=float, default=3000.0, help="physical z extent in meters")
    parser.add_argument("--output", default="viscoelastic_overview.png", help="output PNG filename")
    args = parser.parse_args()

    base = Path(args.dir).resolve()
    uz_bin = base / "uz.bin"
    ux_bin = base / "ux.bin"
    topo_file = base / "topo.txt"
    sem_file = base / "uzux.txt"

    if args.nnz is None or args.nnx is None:
        side = infer_square_size(uz_bin)
        nnz = side if args.nnz is None else args.nnz
        nnx = side if args.nnx is None else args.nnx
    else:
        nnz = args.nnz
        nnx = args.nnx

    x = np.linspace(0.0, args.xmax, nnx)
    z = np.linspace(0.0, args.zmax, nnz)

    uz_fd = load_fd_grid(uz_bin, nnz, nnx)
    ux_fd = load_fd_grid(ux_bin, nnz, nnx)
    x_top, z_top = load_topography(topo_file)
    x_sem, z_sem, uz_sem, ux_sem = load_sem_wavefield(sem_file)

    fig, axes = plt.subplots(2, 2, figsize=(14, 10), constrained_layout=True)

    plot_fd(axes[0, 0], uz_fd, "uz on regular FD output grid", x, z, x_top, z_top)
    plot_fd(axes[0, 1], ux_fd, "ux on regular FD output grid", x, z, x_top, z_top)
    plot_sem(axes[1, 0], x_sem, z_sem, uz_sem, "uz on curved SEM mesh", x_top, z_top)
    plot_sem(axes[1, 1], x_sem, z_sem, ux_sem, "ux on curved SEM mesh", x_top, z_top)

    fig.suptitle("2D viscoelastic SEM modeling result", fontsize=14)
    output = base / args.output
    fig.savefig(output, dpi=180)
    print(f"saved {output}")


if __name__ == "__main__":
    main()
