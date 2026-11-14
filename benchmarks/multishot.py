#!/usr/bin/env python3
"""Four-shot joint Vp/Vs inversion, finer-mesh observations, two held-out shots."""
import argparse
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RegularGridInterpolator

from common import (ROOT, acquisition, analysis_provenance, binary_file, build_driver, gathers,
                    gll_axis, prepare, ricker, run, sha256, write_json)

LENGTH, NE, OBS_NE, NT, DT = 800., 16, 24, 2000, .0005
SOURCES = np.array([[160,160],[160,640],[640,160],[640,640], [400,160],[400,640]])
EDGE = np.arange(120,681,80)
RECEIVERS = np.unique(np.array([[z,x] for z in EDGE for x in (120,680)] +
                               [[z,x] for z in (120,680) for x in EDGE]),axis=0)


def execute(output, iterations):
    out = prepare(output)
    inputs = out / "inputs"; inputs.mkdir()
    axis=np.linspace(0,LENGTH,161)
    x,z=np.meshgrid(axis,axis,indexing="ij")
    vp=2000*(1+.10*np.exp(-.5*(((x-300)/75)**2+((z-380)/85)**2)))
    vs=1000*(1-.10*np.exp(-.5*(((x-510)/80)**2+((z-460)/75)**2)))
    true = {"vpfile":binary_file(inputs/"vp_true.bin",vp),
            "vsfile":binary_file(inputs/"vs_true.bin",vs)}
    initial = {"vpfile":binary_file(inputs/"vp_initial.bin",np.full_like(vp,2000)),
               "vsfile":binary_file(inputs/"vs_initial.bin",np.full_like(vs,1000))}
    rho=binary_file(inputs/"rho.bin",np.full_like(vp,2000))
    wave=binary_file(inputs/"wavelet.bin",ricker(NT,DT,6.,.25))
    acq=acquisition(inputs/"acqui.txt",SOURCES,RECEIVERS)
    base=dict(n1=161,n2=161,d1=5,d2=5,ne1=NE,ne2=NE,N=4,nt=NT,dt=DT,freqmax=15,
              freesurf=1,computing_box=0,idat_vz=1,idat_vx=1,rhofile=rho,wltfile=wave,
              acquifile=acq,topofile="topo.txt")
    config={"length":LENGTH,"ne":NE,"observation_ne":OBS_NE,"nt":NT,"dt":DT,
            "sources_zx":SOURCES.tolist(),"receivers_zx":RECEIVERS.tolist(),
            "training_shots":[0,1,2,3],"held_out_shots":[4,5],"iterations":iterations,
            "source_frequency":6.,"source_delay":.25,"noise":0.,
            "input_sha256":{p.name:sha256(p) for p in inputs.iterdir()}}
    write_json(out/"config.json",config)
    run(out/"observations",dict(base,mode=0,ne1=OBS_NE,ne2=OBS_NE,**true),ranks=6)
    run(out/"initial_predictions",dict(base,mode=0,**initial),ranks=6)
    run(out/"true_coarse_predictions",dict(base,mode=0,**true),ranks=6)
    fwi=out/"inversion"; fwi.mkdir()
    for shot in range(4):
        for component in ("z","x"):
            name=f"dat_v{component}{shot:04d}"
            shutil.copy2(out/"observations"/name,fwi/name)
    run(fwi,dict(base,mode=1,idxpar="1,2",niter=iterations,nls=20,npair=7,preco=0,
                 bound=1,minpar="1600,750",maxpar="2500,1250",dr=1,nc=40,
                 dxwdat=100,xwdat=1,muteopt=0,**initial),ranks=4)
    driver=build_driver("forward_sem",out)
    run(out/"final_predictions",dict(base,mode=0,sem_model=fwi/"param_final",**initial),
        ranks=6,binary=driver)
    analyze(out)


def relative_error(model,truth,weights):
    return float(np.sqrt(np.sum(weights*(model-truth)**2)/np.sum(weights*truth**2)))


def analyze(out):
    out=Path(out).resolve()
    analysis_provenance(out)
    config=json.loads((out/"config.json").read_text())
    ne,nt,dt=config["ne"],config["nt"],config["dt"]
    ns,nr=len(config["sources_zx"]),len(config["receivers_zx"])
    obs=gathers(out/"observations",ns,nr,nt)
    predictions={name:gathers(out/(name+"_predictions"),ns,nr,nt)
                 for name in ("initial","true_coarse","final")}
    history=np.array([[float(v) for v in line.split()] for line in
                      (out/"inversion/iterate.txt").read_text().splitlines()
                      if line.split() and line.split()[0].isdigit()])
    axis,weights=gll_axis(ne,config["length"])
    x,z=np.meshgrid(axis,axis,indexing="ij")
    volume=weights[:,None]*weights[None,:]
    roi=volume*((x>=200)&(x<=600)&(z>=200)&(z<=600))
    truth=[]; initial=[]
    for parameter in ("vp","vs"):
        for target,suffix in ((truth,"true"),(initial,"initial")):
            fd=np.fromfile(out/"inputs"/f"{parameter}_{suffix}.bin",np.float32).reshape(161,161)
            target.append(RegularGridInterpolator((np.linspace(0,800,161),)*2,fd)(np.stack((x,z),axis=-1)))
    truth,initial=np.array(truth),np.array(initial)
    # Match the solver's expf mapping from log parameters to physical values.
    final=np.exp(np.fromfile(out/"inversion/param_final",np.float32).reshape(2,len(axis),len(axis))).astype(float)
    metrics={"accepted_iterations":int(history[-1,0]),"gradient_evaluations":int(history[-1,6]),
             "objective_final_over_initial":float(history[-1,2]),"model":{},"data":{},
             "wall_seconds":{},"geometry":config}
    for i,name in enumerate(("vp","vs")):
        metrics["model"][name]={}
        for region,w in (("full_domain",volume),("interior_200_600m",roi)):
            metrics["model"][name][region]={"initial_relative_l2":relative_error(initial[i],truth[i],w),
                                             "final_relative_l2":relative_error(final[i],truth[i],w),
                                             "anomaly_error_ratio":float(np.sqrt(np.sum(w*(final[i]-truth[i])**2)/
                                                                                   np.sum(w*(initial[i]-truth[i])**2)))}
    # Two-template least squares: diagonal=desired anomaly, off diagonal=leakage.
    templates=((truth-initial)/initial).reshape(2,-1).T
    matrix=templates*np.sqrt(volume.ravel())[:,None]
    coefficients=[]
    for i in range(2):
        fitted=((final[i]-initial[i])/initial[i]).ravel()*np.sqrt(volume.ravel())
        coefficients.append(np.linalg.lstsq(matrix,fitted,rcond=None)[0].tolist())
    metrics["anomaly_template_coefficients_vp_vs"]=coefficients
    for group,indices in (("training",[0,1,2,3]),("held_out",[4,5])):
        reference=obs[indices]
        errors={name:float(np.linalg.norm(data[indices]-reference)/np.linalg.norm(reference))
                for name,data in predictions.items()}
        errors["final_over_initial_squared_residual"]=(errors["final"]/errors["initial"])**2
        metrics["data"][group]=errors
    for folder in ("observations","inversion","initial_predictions","true_coarse_predictions","final_predictions"):
        metrics["wall_seconds"][folder]=json.loads((out/folder/"run.json").read_text())["wall_seconds"]
    metrics["checkpoint_state_bytes_per_rank"]=4*4*(ne*4+1)**2*40
    checks={"all_requested_updates_accepted":metrics["accepted_iterations"]==config["iterations"],
            "training_residual_decreased":metrics["data"]["training"]["final"]<metrics["data"]["training"]["initial"],
            "held_out_residual_decreased":metrics["data"]["held_out"]["final"]<metrics["data"]["held_out"]["initial"],
            "both_model_errors_decreased":all(metrics["model"][p]["full_domain"]["anomaly_error_ratio"]<1 for p in ("vp","vs")),
            "forward_reproduces_optimizer_ratio":abs(metrics["data"]["training"]["final_over_initial_squared_residual"]-
                                                      metrics["objective_final_over_initial"])<5e-4}
    metrics["acceptance_checks"]=checks
    write_json(out/"results.json",metrics)
    np.savez_compressed(out/"models.npz",axis=axis,weights=weights,initial=initial,truth=truth,final=final)
    fig,axes=plt.subplots(2,3,figsize=(12,7),constrained_layout=True)
    for i,name in enumerate(("Vp","Vs")):
        for j,(label,model) in enumerate((("True",truth),("Initial",initial),("Recovered",final))):
            ax=axes[i,j]
            limits=(min(truth[i].min(),final[i].min()),max(truth[i].max(),final[i].max()))
            im=ax.pcolormesh(axis,axis,model[i].T,shading="nearest",cmap="viridis",vmin=limits[0],vmax=limits[1])
            ax.set(xlabel="x (m)",ylabel="z (m)",title=f"{label} {name}",aspect="equal")
            ax.invert_yaxis(); fig.colorbar(im,ax=ax,label="m/s")
            if j==0:
                ax.scatter(SOURCES[:4,1],SOURCES[:4,0],marker="*",c="white",edgecolors="black",s=80,label="Training")
                ax.scatter(SOURCES[4:,1],SOURCES[4:,0],marker="D",c="white",edgecolors="black",s=30,label="Held out")
                ax.legend(fontsize=7)
    fig.savefig(out/"models.png",dpi=160); plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
    axes[0].semilogy(history[:,0],history[:,2],"o-")
    axes[0].set(xlabel="Accepted iteration",ylabel="Objective / initial objective",title="Four training shots")
    positions=np.arange(2)
    for j,name in enumerate(("initial","final","true_coarse")):
        axes[1].bar(positions+(j-1)*.25,[metrics["data"][g][name] for g in ("training","held_out")],width=.25,label=name)
    axes[1].set(xticks=positions,xticklabels=["Training","Held out"],ylabel="Relative data L2 residual",title="Finer-mesh observations")
    axes[1].legend(); fig.savefig(out/"convergence.png",dpi=160); plt.close(fig)
    # Fixed representative trace selection: far receiver, training and held-out.
    fig,axes=plt.subplots(2,2,figsize=(11,7),constrained_layout=True)
    for row,shot in enumerate((0,4)):
        rec=int(np.argmax(np.linalg.norm(RECEIVERS-SOURCES[shot],axis=1)))
        for c,ax in enumerate(axes[row]):
            t=(np.arange(nt)+1)*dt
            ax.plot(t,obs[shot,c,rec],"k",lw=1.6,label="Observed (fine mesh)")
            ax.plot(t,predictions["initial"][shot,c,rec],alpha=.7,label="Initial")
            ax.plot(t,predictions["final"][shot,c,rec],"--",label="Final")
            ax.set(xlabel="Time (s)",ylabel="Displacement (m)",title=f"{'Training' if shot==0 else 'Held out'} shot {shot}, receiver {rec}, u{'z' if c==0 else 'x'}")
            ax.legend(fontsize=8)
    fig.savefig(out/"traces.png",dpi=160); plt.close(fig)
    rows=["# Multishot Vp/Vs benchmark", "", "Four distinct training shots; two held-out shots. Density fixed. Noise-free observations use 24 x 24 elements; inversion uses 16 x 16, both N=4. Same solver, source, time step and boundary conditions: this reduces the spatial inverse crime but is not independent-solver validation.", "",
          f"Accepted updates: {metrics['accepted_iterations']}; objective ratio: {metrics['objective_final_over_initial']:.6g}.", "",
          "| Parameter | Full-domain initial model error | Final model error | Interior initial error | Interior final error |", "|---|---:|---:|---:|---:|"]
    for p in ("vp","vs"):
        m=metrics["model"][p]; full=m["full_domain"]; interior=m["interior_200_600m"]
        rows.append(f"| {p} | {100*full['initial_relative_l2']:.4f}% | {100*full['final_relative_l2']:.4f}% | {100*interior['initial_relative_l2']:.4f}% | {100*interior['final_relative_l2']:.4f}% |")
    rows += ["", "Model errors use physical-area GLL quadrature, not equal weight per nonuniform node. Interior includes nodes in [200,600] m in both axes.", "",
             "| Data set | Initial relative residual | Final relative residual | True model on inversion mesh |", "|---|---:|---:|---:|"]
    for group in ("training","held_out"):
        m=metrics["data"][group]
        rows.append(f"| {group} | {100*m['initial']:.4f}% | {100*m['final']:.4f}% | {100*m['true_coarse']:.4f}% |")
    rows += ["", "The true-coarse residual measures discretization mismatch; it is not a strict lower bound on an unconstrained inversion's residual. Final predictions load the saved SEM model directly, without interpolation loss.", "",
             "Anomaly-template coefficients (rows: recovered Vp, Vs; columns: true fractional Vp, Vs templates; ideal identity):", "", "```text", np.array2string(np.array(coefficients),precision=5), "```", "",
             "These two coefficients per model summarize template recovery/leakage; they do not measure all artifacts or establish identifiability.", "",
             f"Inversion wall time: {metrics['wall_seconds']['inversion']:.2f} s on four local MPI ranks (no scaling claim).",
             "", "Acceptance checks: "+("PASS" if all(checks.values()) else "FAIL; see results.json"), "",
             "The recovered models retain visible oscillations at the element/node scale despite the small data residual. Smooth model parameterization or regularization, with checks that the gradient remains consistent, is the next recovery-quality priority.", "",
             "Remaining work: limited-aperture surveys, noise and source errors, regularization, harder initial models, multi-frequency continuation, oblique boundary accuracy, and independent heterogeneous observations. Timings are descriptive only; other experiments ran concurrently.", "",
             "![Models](models.png)", "![Convergence](convergence.png)", "![Traces](traces.png)"]
    (out/"REPORT.md").write_text("\n".join(rows)+"\n")
    print(json.dumps(metrics,indent=2),flush=True)
    if not all(checks.values()):
        raise RuntimeError("Multishot acceptance check failed; see results.json")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=ROOT/"benchmarks/runs/multishot")
    parser.add_argument("--iterations",type=int,default=20)
    parser.add_argument("--analyze",action="store_true")
    args=parser.parse_args()
    if args.iterations<1: parser.error("--iterations must be positive")
    analyze(args.output) if args.analyze else execute(args.output,args.iterations)
