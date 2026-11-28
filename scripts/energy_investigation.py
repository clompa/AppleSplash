"""Focused solver-tolerance/resolution study; never overwrites an existing output."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]

def read(run):
    return np.atleast_1d(np.genfromtxt(run / "diagnostics.csv", delimiter=",", names=True))

def measure(run):
    d=read(run)
    e0=float(d["total_energy"][0])
    density=float(d["density_projection_delta_ke"].sum())
    divergence=float(d["divergence_projection_delta_ke"].sum())
    contact=float(d["contact_delta_ke"].sum())
    split="density_contact_delta_ke" in d.dtype.names
    dc=float(d["density_contact_delta_ke"].sum()) if split else None
    vc=float(d["divergence_contact_delta_ke"].sum()) if split else None
    post=d["post_advection_contact_delta_ke"] if "post_advection_contact_delta_ke" in d.dtype.names else 0
    summary=json.loads((run/"summary.json").read_text())
    result={"status":summary["status"],"time_s":float(d["time"][-1]),
        "energy_change_percent":float(100*d["energy_change"][-1]/abs(e0)),
        "density_including_contact_J":density,"divergence_including_contact_J":divergence,
        "contact_J":contact,"density_contact_J":dc,"divergence_contact_J":vc,
        "density_excluding_contact_J":density-dc if split else None,
        "divergence_excluding_contact_J":divergence-vc if split else None,
        "post_advection_contact_J":float(np.sum(post)),
        "phase_contact_closure_error_J":float(np.max(np.abs(d["density_contact_delta_ke"]+d["divergence_contact_delta_ke"]+post-d["contact_delta_ke"]))) if split else None,
        "peak_compression":float(d["compression_max"].max()),
        "density_nonconverged_steps":summary["density_nonconverged_steps"],
        "divergence_nonconverged_steps":summary["divergence_nonconverged_steps"],
        "wall_crossing_steps":summary["wall_penetration_steps"],
        "max_density_iterations":int(d["density_iterations"].max()),
        "max_divergence_iterations":int(d["divergence_iterations"].max())}
    config=json.loads((run/"config.json").read_text())
    with (run/"frames.csv").open() as index:
        entries=list(csv.DictReader(index))
    if entries:
        f=np.atleast_1d(np.genfromtxt(run/entries[-1]["file"],delimiter=",",names=True))
        lo,hi=config["scene"]["tank"]["min"],config["scene"]["tank"]["max"]
        epsilon=1e-10*config["sampling"]["particle_spacing"]
        outside=(f["x"]<lo[0]-epsilon)|(f["x"]>hi[0]+epsilon)|(f["y"]<lo[1]-epsilon)|(f["y"]>hi[1]+epsilon)
        mass=config["fluid"]["rest_density"]*config["sampling"]["particle_spacing"]**2*config["fluid"]["slice_depth"]
        gx,gy=config["fluid"]["gravity"]
        K=.5*mass*(f["vx"]**2+f["vy"]**2)
        U=-mass*(gx*(f["x"]-lo[0])+gy*(f["y"]-lo[1]))
        result["last_saved_frame"]={"time_s":float(entries[-1]["time"]),
            "outside_count":int(outside.sum()),"inside_kinetic_J":float(K[~outside].sum()),
            "inside_potential_J":float(U[~outside].sum()),"outside_kinetic_J":float(K[outside].sum()),
            "outside_potential_J":float(U[outside].sum()),"lowest_y_m":float(f["y"].min()),
            "fastest_particle_speed_m_s":float(np.hypot(f["vx"],f["vy"]).max())}
    return result,d

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=ROOT/"outputs/energy_investigation")
    p.add_argument("--binary",type=Path,default=ROOT/"build/dam_break")
    p.add_argument("--resume",action="store_true",help="Reuse matching completed configurations; do not rerun them")
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=a.resume)
    base=json.loads((ROOT/"experiments/clompa_experiments/dam_break.json").read_text())
    base["scene"]={"tank":{"min":[0,0],"max":[1,2]},
                   "fluid_block":{"min":[0.3,0.3],"max":[0.6,0.6]},"initial_velocity":[1,0]}
    base["sampling"]={"particle_spacing":0.025,"expected_particle_count":144}
    base["fluid"].update(rest_density=1000,slice_depth=1,gravity=[0,0])
    base["kernel"]["support_radius"]=0.1
    base["boundaries"]["sample_spacing"]=0.025
    base["time"].update(initial_dt=0.00025,min_dt=1e-6,max_dt=0.001,duration=0.8,adaptive=False)
    base["solver"].update(density_tolerance=1e-5,divergence_tolerance=2.5e-6,relaxation=0.5)
    base["output"]["write_frames"]=True
    base["solver"]["max_iterations"]=1000
    base["output"]["frame_interval"]=0.04
    cases={"baseline":base}
    for name,factor in [("tolerance_10x",0.1),("tolerance_100x",0.01)]:
        c=json.loads(json.dumps(base))
        c["solver"]["density_tolerance"]*=factor
        c["solver"]["divergence_tolerance"]*=factor
        cases[name]=c
    for spacing in [0.0125,0.00625]:
        c=json.loads(json.dumps(base));c["sampling"]={"particle_spacing":spacing}
        c["kernel"]["support_radius"]=4*spacing
        c["boundaries"]["sample_spacing"]=spacing
        cases[f"spacing_{spacing}"]=c
    for relaxation in [0.25,0.75]:
        c=json.loads(json.dumps(base));c["solver"]["relaxation"]=relaxation
        cases[f"relaxation_{relaxation}"]=c
    for tight in [False,True]:
        c=json.loads(json.dumps(cases["spacing_0.00625"]))
        c["time"]["initial_dt"]*=0.5
        c["solver"]["divergence_tolerance"]*=0.5
        if tight:
            c["solver"]["density_tolerance"]*=0.1
            c["solver"]["divergence_tolerance"]*=0.1
        cases["fine_half_dt_tight" if tight else "fine_half_dt"]=c
    def execute(item):
        name,c=item;config=a.out/(name+".json")
        if a.resume and (a.out/name/"summary.json").exists():
            if json.loads(config.read_text()) != c:
                raise RuntimeError("Saved configuration differs: "+name)
            old=json.loads((a.out/name/"summary.json").read_text())
            return name,0 if old["status"]=="completed" else 1
        config.write_text(json.dumps(c,indent=2)+"\n")
        with (a.out/(name+".log")).open("w") as log:
            process=subprocess.run([str(a.binary.resolve()),str(config),str(a.out/name)],stdout=log,stderr=subprocess.STDOUT)
        subprocess.run([sys.executable,str(ROOT/"scripts/provenance.py"),str(a.out/name),str(a.binary.resolve().parent)],check=True)
        print(name,"exit",process.returncode,flush=True)
        return name,process.returncode
    with ThreadPoolExecutor(max_workers=2) as pool:
        exit_codes=dict(pool.map(execute,cases.items()))
    results={}; curves={}
    for name in cases:
        results[name],curves[name]=measure(a.out/name)
        results[name]["exit_code"]=exit_codes[name]
    references={}
    for name in ["dam_break_adaptive_checked","long_tmp_test"]:
        run=ROOT/"outputs"/name
        if not run.exists():continue
        metrics,d=measure(run);references[name]=metrics
        fig,axes=plt.subplots(2,1,figsize=(10,8),layout="constrained")
        for key,label in [("density_projection_delta_ke","Density stage (includes contact)"),
                          ("divergence_projection_delta_ke","Divergence stage (includes contact)"),
                          ("contact_delta_ke","Contact subset: do not add again")]:
            axes[0].plot(d["time"],np.cumsum(d[key]),label=label)
        axes[0].plot(d["time"],d["energy_change"],color="black",label="Total mechanical change")
        axes[0].set(ylabel="Cumulative change [J]",xlabel="Time [s]",title=name)
        axes[0].legend();axes[0].grid(alpha=.3)
        axes[1].plot(d["time"],d["kinetic_energy"],label="Kinetic")
        axes[1].plot(d["time"],d["potential_energy"],label="Potential")
        axes[1].plot(d["time"],d["total_energy"],label="Mechanical total")
        axes[1].set(ylabel="Energy [J]",xlabel="Time [s]");axes[1].legend();axes[1].grid(alpha=.3)
        fig.savefig(a.out/(name+"_stages.png"),dpi=160);plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(14,5),layout="constrained")
    for name,d in curves.items():
        axes[0].plot(d["time"],100*d["energy_change"]/abs(d["total_energy"][0]),label=name)
    axes[0].set(xlabel="Time [s]",ylabel="Mechanical-energy change [%]",title="Normal impact: tolerances, spacing and relaxation")
    axes[0].legend(fontsize=8);axes[0].grid(alpha=.3)
    names=list(results);x=np.arange(len(names));width=.25
    for offset,key,label in [(-width,"density_excluding_contact_J","Density correction"),(0,"divergence_excluding_contact_J","Divergence correction"),(width,"contact_J","Geometric contact")]:
        axes[1].bar(x+offset,[-results[n][key] for n in names],width,label=label)
    axes[1].set_xticks(x,names,rotation=45,ha="right")
    axes[1].set(ylabel="Net energy removed [J]",title="Contributions with contact separated")
    axes[1].legend();axes[1].grid(axis="y",alpha=.3)
    fig.savefig(a.out/"sensitivity.png",dpi=160);plt.close(fig)
    checks={"all_completed":all(r["status"]=="completed" and r["exit_code"]==0 for r in results.values()),
            "contact_split_closes":all(r["phase_contact_closure_error_J"]<1e-9 for r in results.values()),
            "baseline_unchanged":abs(results["baseline"]["energy_change_percent"]-(-22.15574785714655))<1e-8}
    (a.out/"report.json").write_text(json.dumps({"checks":checks,"cases":results,"references":references},indent=2)+"\n")
    print(json.dumps({"checks":checks,"cases":results},indent=2),flush=True)
    return 0 if all(checks.values()) else 1

if __name__=="__main__":raise SystemExit(main())
