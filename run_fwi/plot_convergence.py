#!/usr/bin/env python3
"""Plot accepted-update objective and gradient history from iterate.txt."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np


def read_history(path):
    rows = []
    # Ignore an unfinished trailing line when plotting an active inversion.
    for line in path.read_text().splitlines(keepends=True):
        fields = line.split()
        if not fields or not fields[0].isdigit() or not line.endswith("\n"):
            continue
        if len(fields) != 7:
            raise ValueError(f"Expected seven history columns: {line.strip()}")
        rows.append([float(value) for value in fields])
    history = np.asarray(rows)
    if history.size == 0 or not np.isfinite(history).all():
        raise ValueError("No complete finite iteration records in iterate.txt")
    if history[0, 0] != 0 or np.any(np.diff(history[:, 0]) != 1):
        raise ValueError("History must start at zero and contain consecutive accepted updates")
    if np.any(history[:, 1:4] < 0):
        raise ValueError("Objective and gradient norm must be nonnegative")
    return history


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path,
                        default=Path(__file__).resolve().parent/"results",
                        help="run directory containing iterate.txt")
    args = parser.parse_args()
    directory = args.directory.resolve()
    history = read_history(directory/"iterate.txt")
    iteration, objective, ratio, gradient = history[:, :4].T
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), layout="constrained")
    for ax, values, label, title in (
            (axes[0], ratio, "Objective / initial objective", "Data misfit"),
            (axes[1], gradient, "Gradient L2 norm", "Accepted-model gradient")):
        ax.plot(iteration, values, "o-", markersize=4, linewidth=1.5)
        # Preserve exact zeros by switching to a linear axis when needed.
        if np.all(values > 0):
            ax.set_yscale("log")
        ax.set(xlabel="Accepted update (0 = initial)", ylabel=label, title=title)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.grid(True, which="both", alpha=.25)
    reduction = (1-ratio[-1])*100 if objective[0] > 0 else 0.
    fig.suptitle(f"FWI convergence through update {int(iteration[-1])} | "
                 f"objective reduction {reduction:.2f}%")
    for extension in ("png", "pdf"):
        path = directory/f"convergence.{extension}"
        fig.savefig(path, dpi=200)
        print(path)
    plt.close(fig)
    print(f"Accepted updates: {int(iteration[-1])}; objective: {objective[0]:.8g} → "
          f"{objective[-1]:.8g}; final/initial: {ratio[-1]:.8g}; "
          f"objective/gradient evaluations: {int(history[-1, 6])}")


if __name__ == "__main__":
    main()
