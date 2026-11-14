#!/usr/bin/env python3
"""Plot true, initial and inverted Vp/Vs on the topographic SEM mesh."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read_parameters(path):
    parameters = {}
    for line in path.read_text().splitlines():
        line = line.split("//", 1)[0].split("#", 1)[0].strip()
        if "=" in line:
            key, value = line.split("=", 1)
            parameters[key.strip()] = value.strip()
    return parameters


def input_path(directory, name):
    path = Path(name)
    return path if path.is_absolute() else directory / path


def gll_coordinates(elements, order):
    polynomial = np.polynomial.legendre.Legendre.basis(order)
    local = np.r_[-1., polynomial.deriv().roots(), 1.]
    # Keep each shared element interface only once, followed by the last node.
    return np.r_[np.concatenate([(e+(local[:-1]+1)/2)/elements
                                 for e in range(elements)]), 1.]


def mesh(parameters, directory):
    p = parameters
    n1, n2 = int(p["n1"]), int(p["n2"])
    xmin, zmin = float(p.get("xmin", 0)), float(p.get("zmin", 0))
    xmax = float(p.get("xmax", xmin+(n2-1)*float(p["d2"])))
    zmax = float(p.get("zmax", zmin+(n1-1)*float(p["d1"])))
    ne1, ne2, order = int(p["ne1"]), int(p["ne2"]), int(p.get("N", 4))
    edge_x = np.linspace(xmin, xmax, ne2+1)
    if int(p.get("topography", 0)):
        samples = np.loadtxt(input_path(directory, p["topofile"]), ndmin=2)
        if (samples.shape[1] != 2 or len(samples) < 2 or not np.isfinite(samples).all()
                or np.any(np.diff(samples[:, 1]) <= 0)
                or samples[0, 1] > xmin or samples[-1, 1] < xmax):
            raise ValueError("topofile must contain increasing z,x samples covering the domain")
        edge_z = np.interp(edge_x, samples[:, 1], samples[:, 0])
    else:
        edge_z = np.full(ne2+1, zmin)
    if np.any(edge_z < zmin) or np.any(edge_z >= zmax):
        raise ValueError("Surface must satisfy zmin <= z < zmax")
    axis = xmin+(xmax-xmin)*gll_coordinates(ne2, order)
    depth = gll_coordinates(ne1, order)
    surface = np.interp(axis, edge_x, edge_z)
    x = np.broadcast_to(axis[:, None], (len(axis), len(depth)))
    z = surface[:, None]+(zmax-surface[:, None])*depth[None, :]
    return x, z, edge_x, edge_z


def model_on_mesh(path, p, x, z):
    """Bilinear interpolation matching the solver's regular-grid projection."""
    n1, n2 = int(p["n1"]), int(p["n2"])
    values = np.fromfile(path, np.float32)
    if values.size != n1*n2 or not np.isfinite(values).all():
        raise ValueError(f"Invalid model size or values: {path}")
    values = values.reshape(n2, n1)
    u = np.clip((x-float(p.get("xmin", 0)))/float(p["d2"]), 0, n2-1)
    v = np.clip((z-float(p.get("zmin", 0)))/float(p["d1"]), 0, n1-1)
    ix, iz = np.minimum(u.astype(int), n2-2), np.minimum(v.astype(int), n1-2)
    wx, wz = u-ix, v-iz
    return ((1-wx)*((1-wz)*values[ix, iz]+wz*values[ix, iz+1])
            + wx*((1-wz)*values[ix+1, iz]+wz*values[ix+1, iz+1]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent/"results",
                        help="run directory containing forward.par, inputpar.txt and param_final")
    args = parser.parse_args()
    directory = args.directory.resolve()
    p = read_parameters(directory/"inputpar.txt")
    forward = read_parameters(directory/"forward.par")
    ids = [int(value) for value in p["idxpar"].split(",")]
    if len(set(ids)) != len(ids) or not {1, 2}.issubset(ids):
        raise ValueError("idxpar must include Vp (1) and Vs (2), without duplicates")
    x, z, edge_x, edge_z = mesh(p, directory)
    values = np.fromfile(directory/"param_final", np.float32)
    if values.size != len(ids)*x.size or not np.isfinite(values).all():
        raise ValueError("Incomplete/invalid param_final; if FWI is writing it, rerun this plot")
    with np.errstate(over="raise", invalid="raise"):
        inverted = np.exp(values.reshape(len(ids), *x.shape).astype(float))
    fig, axes = plt.subplots(2, 3, figsize=(14, 9), layout="constrained")
    for row, (name, parameter_id) in enumerate((("Vp", 1), ("Vs", 2))):
        true = model_on_mesh(input_path(directory, forward[name.lower()+"file"]), forward, x, z)
        initial = model_on_mesh(input_path(directory, p[name.lower()+"file"]), p, x, z)
        final = inverted[ids.index(parameter_id)]
        models = (("True", true), ("Initial", initial), ("Inverted", final))
        lower = min(model.min() for _, model in models)
        upper = max(model.max() for _, model in models)
        if lower == upper:
            lower, upper = lower-.5, upper+.5
        for col, (label, model) in enumerate(models):
            ax = axes[row, col]
            # Display interpolation only: no filtering or smoothing of models.
            im = ax.pcolormesh(x.T, z.T, model.T, shading="gouraud", cmap="viridis",
                               vmin=lower, vmax=upper, rasterized=True)
            ax.plot(edge_x, edge_z, color="black", linewidth=1)
            ax.set(title=f"{label} {name}", xlabel="x (m)", ylabel="Depth z (m)",
                   xlim=(x.min(), x.max()), ylim=(z.max(), min(0., z.min())), aspect="equal")
        fig.colorbar(im, ax=axes[row, :], label=f"{name} (m/s)", shrink=.85)
        print(f"{name}: true {true.min():.2f}–{true.max():.2f} m/s; "
              f"initial {initial.min():.2f}–{initial.max():.2f} m/s; "
              f"inverted {final.min():.2f}–{final.max():.2f} m/s")
    fig.suptitle("True, initial and inverted velocities — latest saved model")
    for extension in ("png", "pdf"):
        path = directory/f"models.{extension}"
        fig.savefig(path, dpi=200)
        print(path)
    plt.close(fig)


if __name__ == "__main__":
    main()
