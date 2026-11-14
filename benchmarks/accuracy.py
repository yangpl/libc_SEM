#!/usr/bin/env python3
"""Independent homogeneous Green-function and normal-incidence boundary checks."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import hankel2

from common import (ROOT, acquisition, analysis_provenance, binary_file, build_driver, gathers,
                    gll_axis, prepare, ricker, run, write_json)

OFFSETS = np.array([[200., 0.], [0., 200.], [150., 200.]])  # z,x


def green_reference(nt, dt, padding=32):
    """2D infinite-space elastic Green tensor convolved with midpoint force.

    For exp(+i omega t), g_c=-i H_0^(2)(omega*r/c)/4 solves
    (laplacian+k_c^2)g_c=-delta. G_ij=[k_s^2 g_s delta_ij +
    partial_i partial_j(g_s-g_p)]/(rho omega^2). A vertical force selects j=z.
    No fitted scale or fitted time shift. DC is set to zero for the zero-mean
    Ricker pulse; padding convergence is measured separately.
    """
    nfft = 2**int(np.ceil(np.log2(nt*padding)))
    omega = 2*np.pi*np.fft.rfftfreq(nfft, dt)[1:]
    force = np.fft.rfft(ricker(nt, dt, 12., .15), nfft)
    # The input's index 0 represents dt/2; output's index 0 represents dt.
    force[1:] *= np.exp(1j*omega*dt/2)
    result = np.zeros((2, len(OFFSETS), nt))
    for rec, offset in enumerate(OFFSETS):
        radius = np.linalg.norm(offset)
        nz, nx = offset/radius
        terms = []
        for speed in (1200., 2400.):
            k = omega/speed
            g = -.25j*hankel2(0, k*radius)
            d1 = .25j*k*hankel2(1, k*radius)
            d2 = .125j*k*k*(hankel2(0, k*radius)-hankel2(2, k*radius))
            terms.append((g, d1, d2))
        gs, ds, dds = terms[0]
        _, dp, ddp = terms[1]
        a, b = (dds-ddp), (ds-dp)/radius
        tensors = ((omega/1200.)**2*gs + a*nz*nz+b*(1-nz*nz), (a-b)*nx*nz)
        for component, tensor in enumerate(tensors):
            spectrum = np.zeros(len(omega)+1, complex)
            spectrum[1:] = force[1:]*tensor/(2000.*omega**2)
            result[component, rec] = np.fft.irfft(spectrum, nfft)[:nt]
    return result


def trace_metrics(data, reference, dt):
    output = []
    # Three nonzero vertical traces plus the mixed-direction horizontal trace.
    for component, rec in ((0, 0), (0, 1), (0, 2), (1, 2)):
        observed, exact = data[component, rec], reference[component, rec]
        output.append({"component": "uz" if component == 0 else "ux", "receiver": rec,
                       "relative_l2": float(np.linalg.norm(observed-exact)/np.linalg.norm(exact)),
                       "peak_amplitude_ratio": float(np.max(np.abs(observed))/np.max(np.abs(exact))),
                       "peak_time_error_seconds": float((np.argmax(np.abs(observed))-
                                                          np.argmax(np.abs(exact)))*dt)})
    return output


def execute(output):
    out = prepare(output)
    inputs = out / "inputs"
    inputs.mkdir()
    models = {name+"file": binary_file(inputs / (name+".bin"), np.full((49,49), value))
              for name, value in (("rho",2000), ("vp",2400), ("vs",1200))}
    acq = acquisition(inputs / "acqui.txt", [[1200,1200]], OFFSETS+1200)
    base = dict(n1=49, n2=49, d1=50, d2=50, N=4, freqmax=30, freesurf=0,
                computing_box=0, topofile="topo.txt", acquifile=acq, mode=0, **models)
    cases = [(24,.00025),(36,.00025),(48,.00025),(64,.00025),(80,.00025),
             (64,.001),(64,.0005)]
    # At h=37.5 m, dt=.001 gives CFL=.371 < .4.
    for ne, dt in cases:
        nt = round(.5/dt)
        wave = binary_file(inputs / f"wave_{dt}.bin", ricker(nt,dt,12.,.15))
        run(out / f"point_ne{ne}_dt{dt}", dict(base,ne1=ne,ne2=ne,dt=dt,nt=nt,wltfile=wave))
    driver = build_driver("plane_pulse", out)
    for shear in (0,1):
        for free in (0,1):
            dt = .0005
            nt = round((.4 if shear else .2)/dt)
            wave = binary_file(inputs / f"zero_{nt}.bin", np.zeros(nt))
            # Model dimensions remain 49x49; adjust the regular spacing to a
            # 1000 m deep, 2400 m wide rectangle. Models are homogeneous.
            params = dict(base,n1=49,n2=49,d1=1000/48,d2=50,ne1=20,ne2=48,
                          nt=nt,dt=dt,wltfile=wave,shear=shear,freesurf=free)
            params["acquifile"] = acquisition(inputs / "plane_acqui.txt", [[240,1200]], [[240,1200]])
            run(out / f"plane_{'S' if shear else 'P'}_free{free}", params, binary=driver)
    run_time_refinement(out, driver)
    analyze(out)


def run_time_refinement(out, driver):
    """Resolve the spatial error before assessing temporal convergence."""
    params=json.loads((out/"plane_P_free1/run.json").read_text())["parameters"]
    for dt in (.0005,.00025,.000125):
        nt=round(.2/dt)
        wave=binary_file(out/"inputs"/f"zero_time_{nt}.bin",np.zeros(nt))
        run(out/f"time_P_dt{dt}",dict(params,ne1=40,ne2=96,dt=dt,nt=nt,wltfile=wave),binary=driver)


def analyze(out):
    out = Path(out).resolve()
    analysis_provenance(out)
    results = {"point_force": [], "plane_pulse": [], "time_refinement": []}
    references = {}
    fig, axes = plt.subplots(2,2,figsize=(11,7),constrained_layout=True)
    for folder in sorted(out.glob("point_ne*")):
        meta = json.loads((folder / "run.json").read_text())
        dt, nt, ne = float(meta["parameters"]["dt"]), int(meta["parameters"]["nt"]), int(meta["parameters"]["ne1"])
        if dt not in references:
            references[dt] = green_reference(nt, dt)
        ref = references[dt]
        data = gathers(folder,1,3,nt)[0]
        metrics = trace_metrics(data,ref,dt)
        combined = float(np.linalg.norm(data-ref)/np.linalg.norm(ref))
        results["point_force"].append(dict(elements=ne, dt=dt, relative_l2=combined,
                                           traces=metrics, wall_seconds=meta["wall_seconds"]))
        if ne==80 and dt==.00025:
            np.savez_compressed(out / "point_traces.npz", numerical=data, reference=ref, dt=dt, offsets=OFFSETS)
            for ax,(component,rec) in zip(axes.flat,((0,0),(0,1),(0,2),(1,2))):
                t = (np.arange(nt)+1)*dt
                ax.plot(t,ref[component,rec],label="analytic",lw=2)
                ax.plot(t,data[component,rec],"--",label="SEM",lw=1)
                ax.set(title=f"{'uz' if component==0 else 'ux'}, offset (z,x)={OFFSETS[rec]}",xlabel="Time (s)",ylabel="Displacement (m)")
                ax.legend()
    fig.savefig(out / "point_traces.png",dpi=160); plt.close(fig)
    dt = .00025; nt = 2000
    ref2 = green_reference(nt,dt,padding=64)
    results["reference_padding_relative_change"] = float(np.linalg.norm(ref2-references[dt])/np.linalg.norm(ref2))
    for folder in sorted(out.glob("time_P_dt*")):
        z,u,exact,_=np.loadtxt(folder/"profile.txt").T
        params=json.loads((folder/"run.json").read_text())["parameters"]
        _,w=gll_axis(int(params["ne1"]),1000)
        error=float(np.sqrt(np.sum(w*(u-exact)**2)/np.sum(w*exact**2)))
        results["time_refinement"].append({"dt":float(params["dt"]),"relative_l2":error})
    time_pulse=sorted(results["time_refinement"],key=lambda m:m["dt"],reverse=True)
    for a,b in zip(time_pulse,time_pulse[1:]):
        b["observed_order"]=float(np.log(a["relative_l2"]/b["relative_l2"])/np.log(a["dt"]/b["dt"]))
    fig,axes=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
    spatial = sorted((m for m in results["point_force"] if m["dt"]==.00025),key=lambda m:m["elements"])
    temporal = sorted((m for m in results["point_force"] if m["elements"]==64),key=lambda m:m["dt"],reverse=True)
    axes[0].loglog([2400/m["elements"] for m in spatial],[m["relative_l2"] for m in spatial],"o-")
    axes[0].set(xlabel="Element size (m)",ylabel="Relative waveform L2 error",title="Mesh refinement, dt=0.25 ms")
    axes[1].loglog([m["dt"] for m in temporal],[m["relative_l2"] for m in temporal],"o-",label="Point force: spatial error floor")
    axes[1].loglog([m["dt"] for m in time_pulse],[m["relative_l2"] for m in time_pulse],"s-",label="P pulse: h=25 m")
    axes[1].set(xlabel="Time step (s)",ylabel="Relative L2 error",title="Time refinement against analytic solutions")
    axes[1].legend(fontsize=8)
    for ax in axes: ax.grid(True,which="both",alpha=.3)
    fig.savefig(out / "refinement.png",dpi=160); plt.close(fig)
    fig,axes=plt.subplots(2,2,figsize=(10,7),constrained_layout=True)
    for folder,ax in zip(sorted(out.glob("plane_*_free*")),axes.flat):
        z,u,exact,cross = np.loadtxt(folder / "profile.txt").T
        t,surface = np.loadtxt(folder / "surface.txt").T
        meta = json.loads((folder / "run.json").read_text())
        free=int(meta["parameters"]["freesurf"])
        _,weights=gll_axis(20,1000)
        initial=np.exp(-.5*((z-240)/40)**2)
        metric=float(np.sqrt(np.sum(weights*(u-exact)**2)/np.sum(weights*initial**2)))
        results["plane_pulse"].append({"case":folder.name,"relative_profile_error":metric,
                                       "surface_peak":float(np.max(surface)),
                                       "max_residual_displacement":float(np.max(np.abs(u-exact))),
                                       "max_cross_component":float(np.max(np.abs(cross)))})
        ax.plot(z,exact,label="analytic"); ax.plot(z,u,"--",label="SEM")
        ax.set(xlabel="Depth (m)",ylabel="Displacement / initial peak",title=folder.name)
        ax.legend()
    fig.savefig(out / "boundary_profiles.png",dpi=160); plt.close(fig)
    # Fixed acceptance gates, chosen for the tested mesh/bandwidth, not a
    # universal resolution rule. Keep all failed measurements in results.json.
    checks = {
        "finest_point_error_below_1_percent": spatial[-1]["relative_l2"] < .01,
        "finest_individual_trace_errors_below_1_percent": all(m["relative_l2"]<.01 for m in spatial[-1]["traces"]),
        "mesh_refinement_reduces_error": all(a["relative_l2"]>b["relative_l2"] for a,b in zip(spatial,spatial[1:])),
        "time_refinement_reduces_error": len(time_pulse)==3 and all(a["relative_l2"]>b["relative_l2"] for a,b in zip(time_pulse,time_pulse[1:])),
        "time_refinement_second_order": len(time_pulse)==3 and all(1.6<m["observed_order"]<2.4 for m in time_pulse[1:]),
        "reference_padding_change_below_1e_5": results["reference_padding_relative_change"] < 1e-5,
        "normal_boundary_profile_errors_below_1_percent": all(m["relative_profile_error"]<.01 for m in results["plane_pulse"]),
        "free_surface_displacement_doubles": all(abs(m["surface_peak"]-2)<.02 for m in results["plane_pulse"] if "free1" in m["case"]),
    }
    results["acceptance_checks"] = checks
    write_json(out / "results.json",results)
    rows=["# Independent forward accuracy results", "", "Errors use analytic amplitudes and timing, with no fitted scale or shift.", "",
          "| Elements per axis | dt (ms) | Waveform relative L2 error |", "|---:|---:|---:|"]
    rows += [f"| {m['elements']} | {1000*m['dt']:g} | {100*m['relative_l2']:.5f}% |" for m in results["point_force"]]
    rows += ["", "The point-force time sweep reaches a spatial error floor with partial space/time dispersion cancellation; it is not evidence of temporal convergence.", "",
             "| P-pulse dt (ms), h=25 m | Relative profile error | Observed time order |", "|---:|---:|---:|"]
    for m in time_pulse:
        order=f"{m['observed_order']:.3f}" if "observed_order" in m else "—"
        rows.append(f"| {1000*m['dt']:g} | {100*m['relative_l2']:.6f}% | {order} |")
    rows += ["", "| Normal-incidence test | Profile error / incident norm | Surface peak / incident peak |", "|---|---:|---:|"]
    rows += [f"| {m['case']} | {100*m['relative_profile_error']:.5f}% | {m['surface_peak']:.6f} |" for m in results["plane_pulse"]]
    rows += ["", f"Doubling reference FFT padding changes traces by {results['reference_padding_relative_change']:.3g} relative L2.",
             "", "Acceptance checks: " + ("PASS" if all(checks.values()) else "FAIL; see results.json"),
             "", "These boundary tests cover normal incidence on a flat top. Oblique incidence, mode conversion, corners and Rayleigh waves remain unvalidated.",
             "", "![Point traces](point_traces.png)", "![Refinement](refinement.png)", "![Boundary profiles](boundary_profiles.png)"]
    (out / "REPORT.md").write_text("\n".join(rows)+"\n")
    print(json.dumps(results,indent=2),flush=True)
    if not all(checks.values()):
        raise RuntimeError("Forward accuracy acceptance check failed; see results.json")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=ROOT/"benchmarks/runs/accuracy")
    parser.add_argument("--analyze",action="store_true",help="recompute reports from existing outputs")
    args=parser.parse_args()
    analyze(args.output) if args.analyze else execute(args.output)
