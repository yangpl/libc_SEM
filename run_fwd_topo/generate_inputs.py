#!/usr/bin/env python3

from __future__ import annotations

import math
from pathlib import Path


LX = 700.0
TOPO_SAMPLES = 201
TOPO_MEAN = 60.0
TOPO_AMPLITUDE = 50.0
REC_X0 = 50.0
REC_X1 = 650.0
REC_DX = 10.0
SRC_X = 350.0
SRC_DEPTH = 20.0
REC_DEPTH = 15.0


def topo_z(x: float) -> float:
    return TOPO_MEAN + TOPO_AMPLITUDE * math.cos(2.0 * math.pi * 2.5 * x / LX)


def write_topography(path: Path) -> None:
    with path.open("w") as f:
      for i in range(TOPO_SAMPLES):
        x = LX * i / (TOPO_SAMPLES - 1)
        f.write(f"{topo_z(x):.6f}\t{x:.6f}\n")


def write_acquisition(path: Path) -> None:
    xs = []
    x = REC_X0
    while x <= REC_X1 + 1e-6:
        xs.append(x)
        x += REC_DX

    with path.open("w") as f:
        f.write(f"{topo_z(SRC_X) + SRC_DEPTH:.6f} {SRC_X:.6f} 0 0 0 0\n")
        for xr in xs:
            f.write(f"{topo_z(xr) + REC_DEPTH:.6f} {xr:.6f} 0 0 0 1\n")


def main() -> None:
    base = Path(__file__).resolve().parent
    write_topography(base / "topo.txt")
    write_acquisition(base / "acqui.txt")


if __name__ == "__main__":
    main()
