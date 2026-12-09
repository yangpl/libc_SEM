#!/usr/bin/env python3
"""Build numerical regression tests in a temporary directory; no SU required."""
import os
import math
import struct
from pathlib import Path
import subprocess
import tempfile
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def write_case(directory):
    """Small elastic case with a time-varying source and off-node acquisition."""
    directory = Path(directory)
    for name, value in (("rho", 1800.), ("vp", 1800.), ("vs", 900.)):
        (directory / (name + ".bin")).write_bytes(struct.pack("=525f", *([value]*525)))
    wavelet = [1.e8*(1-2*(math.pi*20*(i*.001-.04))**2)*math.exp(-(math.pi*20*(i*.001-.04))**2) for i in range(160)]
    (directory / "wavelet.bin").write_bytes(struct.pack("=160f", *wavelet))
    (directory / "acqui.txt").write_text("80 95 0 0 0 0\n35 40 0 0 0 1\n35 170 0 0 0 1\n")
    return ["n1=21", "n2=25", "d1=10", "d2=10", "ne1=4", "ne2=4", "N=4",
            "nt=160", "dt=.001", "freqmax=50", "rhofile=rho.bin", "vpfile=vp.bin",
            "vsfile=vs.bin", "wltfile=wavelet.bin", "topofile=topo.txt", "acquifile=acqui.txt"]


def main():
    with tempfile.TemporaryDirectory(prefix="sem_tests_") as tmp:
        binary = Path(tmp) / "test_kernels"
        flags = os.environ.get("TEST_CFLAGS", "-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -fno-pie -no-pie").split()
        subprocess.run(["gcc", *flags, "-I" + str(ROOT / "include"),
                        str(ROOT / "tests/test_kernels.c"),
                        *[str(ROOT / "src" / name) for name in
                          ("cstd.c", "langrange_gll.c", "mesh_init_proj.c", "mass_matrix_init.c")],
                        "-lm", "-o", str(binary)], check=True)
        subprocess.run([str(binary)], check=True)
        replay = Path(tmp) / "test_checkpoint"
        sources = ("cstd.c", "langrange_gll.c", "mesh_init_proj.c", "mass_matrix_init.c",
                   "sim_init_close.c", "acq_init_close.c", "setup_rho_cij.c", "examine_dt_dx.c",
                   "timestepping.c", "apply_abc.c", "computing_box.c", "checkpointing.c")
        subprocess.run(["gcc", *flags, "-I" + str(ROOT / "include"),
                        str(ROOT / "tests/test_checkpoint.c"),
                        *[str(ROOT / "src" / name) for name in sources],
                        "-lm", "-o", str(replay)], check=True)
        optimizer = Path(tmp) / "test_optimizer"
        subprocess.run(["gcc", *flags, "-I" + str(ROOT / "include"),
                        str(ROOT / "tests/test_optimizer.c"), str(ROOT / "src/lbfgsb.c"),
                        str(ROOT / "src/cstd.c"), "-lm", "-o", str(optimizer)], check=True)
        subprocess.run([str(optimizer)], check=True)
        args = write_case(tmp)
        for freesurf in (0, 1):
            for box in (0, 1):
                subprocess.run([str(replay), *args, f"freesurf={freesurf}",
                                f"computing_box={box}"], cwd=tmp, check=True)

        # Real forward/FWI path and discrete-adjoint tests, built from current sources.
        sources = sorted((ROOT / "src").glob("*.c"))
        common = [str(p) for p in sources if p.name != "main.c"]
        sem = Path(tmp) / "sem2d"
        gradient = Path(tmp) / "test_gradient"
        for target, entry in ((sem, ROOT / "src/main.c"), (gradient, ROOT / "tests/test_gradient.c")):
            subprocess.run(["mpicc", *flags, "-I" + str(ROOT / "include"), str(entry),
                            *common, "-lfftw3", "-lm", "-o", str(target)], check=True)
        # MPI runtimes retain their own allocations at exit; kernel tests above
        # still use LeakSanitizer. ASan/UBSan remain active for these MPI runs.
        env = dict(os.environ, ASAN_OPTIONS="detect_leaks=0")

        def run_mpi(executable, extra, ranks=1):
            cmd = [str(executable), *args, *extra]
            if ranks > 1:
                cmd = ["mpirun", "--oversubscribe", "-np", str(ranks), *cmd]
            result = subprocess.run(cmd, cwd=tmp, env=env, text=True, capture_output=True, timeout=120)
            if result.returncode:
                print(result.stdout[-8000:] + result.stderr)
                raise RuntimeError(f"{executable.name} failed with exit {result.returncode}")
            if "runtime error:" in result.stderr or "AddressSanitizer:" in result.stderr:
                raise RuntimeError(result.stderr)
            for line in result.stdout.splitlines():
                if line.startswith("PASS"):
                    print(line)
            return result

        fwi_args = ["idxpar=0,1,2", "dr=1", "nc=3", "dxwdat=100", "xwdat=0.5,1"]
        for freesurf in (0, 1):
            for box in (0, 1):
                args = write_case(tmp)
                flags_case = [f"freesurf={freesurf}", f"computing_box={box}"]
                run_mpi(sem, ["mode=0", *flags_case])
                (Path(tmp) / "vp.bin").write_bytes(struct.pack("=525f", *([1700.]*525)))
                print(f"Discrete adjoint: freesurf={freesurf}, computing_box={box}")
                run_mpi(gradient, [*fwi_args, *flags_case])

        # The same two-component shot on two ranks must sum to twice its
        # single-rank objective and gradient. Also exercise nontrivial MPI reduction.
        acquire = Path(tmp) / "acqui.txt"
        acquire.write_text(acquire.read_text()*2)
        for component in ("vx", "vz"):
            (Path(tmp) / f"dat_{component}0001").write_bytes((Path(tmp) / f"dat_{component}0000").read_bytes())
        extra = ["mode=4", *fwi_args, "computing_box=1"]
        first = run_mpi(sem, extra)
        g1 = np.fromfile(Path(tmp) / "gradient_final", dtype=np.float32).copy()
        second = run_mpi(sem, extra, ranks=2)
        g2 = np.fromfile(Path(tmp) / "gradient_final", dtype=np.float32)
        objective = lambda output: float(next(line.split("=")[1] for line in output.splitlines() if line.startswith("obj =")))
        assert np.allclose(g2, 2*g1, rtol=2.e-6, atol=0)
        assert abs(objective(second.stdout)/(2*objective(first.stdout))-1) < 2.e-6
        print("PASS two-rank objective and gradient summation")
        run_mpi(gradient, [*fwi_args, "computing_box=1"], ranks=2)

        # Short inversions cover initialized optimizer state, both cleanup paths,
        # preconditioning, bound projection and a zero-width front mute taper.
        for bound in (0, 1):
            inversion = ["mode=1", "idxpar=1", "dr=1", "nc=3", "computing_box=1",
                         "dxwdat=100", "xwdat=1", "niter=3", "nls=20", "preco=1",
                         f"bound={bound}", "minpar=1400", "maxpar=2100",
                         "muteopt=1", "ntaper=0", "xmute1=100,200", "tmute1=0,0"]
            result = run_mpi(sem, inversion)
            costs = [float(line.split("=")[1]) for line in result.stdout.splitlines() if line.startswith("obj =")]
            assert len(costs) > 1 and costs[-1] < costs[0]
            log = (Path(tmp) / "iterate.txt").read_text()
            assert "Line search failed" not in log and "Maximum iteration number reached" in log
            history = [line.split() for line in log.splitlines()
                       if line.split() and line.split()[0].isdigit()]
            assert len(history) == 4 and int(history[-1][0]) == 3
            assert abs(float(history[-1][1])/costs[-1]-1) < 2.e-6
            assert np.isfinite(np.fromfile(Path(tmp) / "param_final", dtype=np.float32)).all()
            print(f"PASS FWI smoke: bound={bound}, final/initial objective={costs[-1]/costs[0]:.4g}")

        # Production topography input: flat equivalence, input preservation,
        # distinct-shot discrete gradients and checkpoint replay on warped cells.
        args = write_case(tmp)
        run_mpi(sem, ["mode=0", "freesurf=1", "computing_box=0"])
        flat = [(Path(tmp)/f"dat_v{c}0000").read_bytes() for c in ("z","x")]
        topo = Path(tmp)/"topo.txt"
        topo.write_text("0 0\n0 240\n")
        original = topo.read_bytes()
        topoflags = ["topography=1", "freesurf=1", "computing_box=0"]
        run_mpi(sem, ["mode=0", *topoflags])
        assert topo.read_bytes() == original
        assert flat == [(Path(tmp)/f"dat_v{c}0000").read_bytes() for c in ("z","x")]
        print("PASS explicit flat topography equals legacy flat propagation bitwise")
        topo.write_text("# depth z, horizontal x\n8 0\n15 60\n5 120\n12 180\n6 240\n")
        original = topo.read_bytes()
        acquire = Path(tmp)/"acqui.txt"
        acquire.write_text(acquire.read_text()+"90 145 0 0 0 0\n35 40 0 0 0 1\n35 170 0 0 0 1\n")
        run_mpi(sem, ["mode=0", *topoflags], ranks=2)
        assert topo.read_bytes() == original
        assert flat != [(Path(tmp)/f"dat_v{c}0000").read_bytes() for c in ("z","x")]
        binary_vp = Path(tmp)/"vp.bin"
        binary_vp.write_bytes(struct.pack("=525f", *([1700.]*525)))
        (Path(tmp)/"vs.bin").write_bytes(struct.pack("=525f", *([850.]*525)))
        run_mpi(gradient, [*fwi_args, *topoflags], ranks=2)
        subprocess.run([str(replay), *args, *topoflags], cwd=tmp, check=True)
        assert topo.read_bytes() == original
        print("PASS nonflat topography: preserved input, distinct-shot gradients and exact replay")

        surface = lambda x: np.interp(x,[0,60,120,180,240],[8,15,5,12,6])
        acquire.write_text(f"{surface(95):.9g} 95 0 0 0 0\n"+
                           "".join(f"{surface(x):.9g} {x} 0 0 0 1\n" for x in np.linspace(0,240,49)))
        run_mpi(sem, ["mode=0", *topoflags])
        assert np.isfinite(np.fromfile(Path(tmp)/"dat_vz0000",np.float32)).all()
        # A true above-surface point must still be rejected, not clamped.
        acquire.write_text("7.99 0 0 0 0 0\n8 0 0 0 0 1\n")
        rejected = subprocess.run([str(sem), *args, "mode=0", *topoflags],
                                  cwd=tmp, env=env, text=True, capture_output=True, timeout=30)
        assert rejected.returncode != 0 and "acquisition z outside mesh" in rejected.stderr
        print("PASS rounded surface coordinates accepted, above-surface coordinates rejected")

        def reject_topography(contents, extra=()):
            topo.write_text(contents)
            # Replace flag values instead of passing duplicate getpar keys.
            flags = [f for f in topoflags if f.split('=')[0] not in
                     {e.split('=')[0] for e in extra}]
            result = subprocess.run([str(sem), *args, "mode=0", *flags, *extra],
                                    cwd=tmp, env=env, text=True, capture_output=True, timeout=30)
            assert result.returncode != 0
            assert "topo" in result.stderr.lower(), result.stderr
            assert topo.read_text() == contents

        for malformed in ("5 0\n6 0\n", "5 10\n6 230\n", "200 0\n5 240\n",
                          "nan 0\n6 240\n", "0 0 7\n0 240\n", "-1 0\n0 240\n"):
            reject_topography(malformed)
        reject_topography("0 0\n5 240\n", ["freesurf=0"])
        reject_topography("0 0\n5 240\n", ["computing_box=1"])
        print("PASS malformed topography and unsupported boundary/box settings rejected")
        print("All SEM numerical regression tests passed.")


if __name__ == "__main__":
    main()
