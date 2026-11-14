"""Shared, reproducible experiment I/O; all solver outputs stay in run folders."""
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shlex
import subprocess
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT / "bin/sem2d"


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def prepare(output):
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    subprocess.run(["make", "-C", str(ROOT / "src"), "-j2"], check=True)
    files = [*sorted((ROOT / "src").glob("*.c")),
             *sorted((ROOT / "include").glob("*.h")),
             *sorted((ROOT / "benchmarks").glob("*.py")),
             *sorted((ROOT / "benchmarks").glob("*.c")), ROOT / "src/Makefile"]
    write_json(output / "provenance.json", {
        "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "platform": platform.platform(), "python": platform.python_version(),
        "numpy": np.__version__, "binary_sha256": sha256(BIN),
        "source_sha256": {str(p.relative_to(ROOT)): sha256(p) for p in files},
        "git_head": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "git_status": subprocess.check_output(["git", "status", "--short"], cwd=ROOT, text=True),
        "compiler": subprocess.check_output(["mpicc", "--version"], text=True).splitlines()[0],
        "mpi": subprocess.check_output(["mpirun", "--version"], text=True).splitlines()[0],
    })
    return output


def run(directory, parameters, ranks=1, binary=BIN):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    command = [str(binary), *[f"{key}={value}" for key, value in parameters.items()]]
    if ranks > 1:
        command = ["mpirun", "--oversubscribe", "-np", str(ranks), *command]
    metadata = {"command": command, "shell_command": shlex.join(command),
                "binary_sha256": sha256(binary), "OMP_NUM_THREADS": "1",
                "parameters": {k: str(v) for k, v in parameters.items()}, "ranks": ranks}
    write_json(directory / "run.json", metadata)
    print(f"Running {directory.name} ({ranks} rank(s))", flush=True)
    start = time.perf_counter()
    with (directory / "solver.log").open("w") as log:
        result = subprocess.run(command, cwd=directory, stdout=log, stderr=subprocess.STDOUT,
                                env=dict(os.environ, OMP_NUM_THREADS="1"))
    metadata.update(wall_seconds=time.perf_counter()-start, returncode=result.returncode)
    write_json(directory / "run.json", metadata)
    if result.returncode:
        raise RuntimeError(f"Solver failed: {directory / 'solver.log'}")
    return metadata


def analysis_provenance(output):
    """Retain analysis-code identity separately from the original run identity."""
    write_json(Path(output)/"analysis_provenance.json", {
        "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "packages": {name:importlib.metadata.version(name) for name in ("numpy","scipy","matplotlib")},
        "script_sha256": {p.name:sha256(p) for p in sorted((ROOT/"benchmarks").glob("*.py"))},
    })


def binary_file(path, array):
    np.asarray(array, dtype=np.float32).tofile(path)
    return Path(path).resolve()


def acquisition(path, sources, receivers):
    lines = []
    for z, x in sources:
        lines.append(f"{z} {x} 0 0 0 0\n")
        lines.extend(f"{rz} {rx} 0 0 0 1\n" for rz, rx in receivers)
    Path(path).write_text("".join(lines))
    return Path(path).resolve()


def ricker(nt, dt, frequency, delay, amplitude=1e8):
    # Force samples are used at the midpoint kick. Output samples are at (n+1)dt.
    q = (np.pi * frequency * ((np.arange(nt)+.5)*dt-delay))**2
    return amplitude*(1-2*q)*np.exp(-q)


def gathers(directory, shots, receivers, nt):
    return np.array([[np.fromfile(Path(directory) / f"dat_v{c}{s:04d}", np.float32)
                      .reshape(receivers, nt) for c in ("z", "x")] for s in range(shots)], dtype=float)


def gll_axis(elements, length, order=4):
    polynomial = np.polynomial.legendre.Legendre.basis(order)
    xi = np.r_[-1., polynomial.deriv().roots(), 1.]
    wi = 2 / (order*(order+1)*polynomial(xi)**2)
    coordinates = np.empty(elements*order+1)
    weights = np.zeros_like(coordinates)
    for element in range(elements):
        sl = slice(element*order, element*order+order+1)
        coordinates[sl] = (element+(xi+1)/2)*length/elements
        weights[sl] += wi*length/elements/2
    return coordinates, weights


def build_driver(name, output):
    target = Path(output) / name
    sources = [str(p) for p in sorted((ROOT / "src").glob("*.c")) if p.name != "main.c"]
    command = ["mpicc", "-O2", "-g", "-Wall", "-I"+str(ROOT / "include"),
               str(ROOT / "benchmarks" / (name+".c")), *sources,
               "-lfftw3", "-lm", "-o", str(target)]
    subprocess.run(command, check=True)
    write_json(Path(output) / (name+"_build.json"),
               {"command": command, "binary_sha256": sha256(target)})
    return target
