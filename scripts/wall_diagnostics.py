"""Reproducible wall-dissipation experiments and discrete energy accounting."""
import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def analyze(run):
    config = json.loads((run / "config.json").read_text())
    data = np.atleast_1d(np.genfromtxt(run / "diagnostics.csv", delimiter=",", names=True))
    energy0 = float(data["total_energy"][0])
    contact = np.cumsum(data["contact_delta_ke"])
    # Historical files have contact only inside projections. A density-only run
    # can also apply standalone post-advection contact; do not subtract that twice.
    post_contact = data["post_advection_contact_delta_ke"] if "post_advection_contact_delta_ke" in data.dtype.names else 0
    pressure = np.cumsum(data["density_projection_delta_ke"] + data["divergence_projection_delta_ke"] + post_contact) - contact
    gx, gy = config["fluid"]["gravity"]
    px = np.r_[data["momentum_x"][0], data["momentum_x"][:-1]]
    py = np.r_[data["momentum_y"][0], data["momentum_y"][:-1]]
    gravity_ke = data["dt"] * (gx*px + gy*py) + 0.5*data["mass"]*(gx*gx+gy*gy)*data["dt"]**2
    potential_change = np.diff(data["potential_energy"], prepend=data["potential_energy"][0])
    other = np.cumsum(gravity_ke + potential_change)
    closure = data["energy_change"] - (contact + pressure + other)
    contacts = np.flatnonzero(data["wall_contact_projections"] > 0)
    support_time = None
    with (run / "frames.csv").open() as stream:
        for frame in csv.DictReader(stream):
            points = np.atleast_1d(np.genfromtxt(run / frame["file"], delimiter=",", names=True))
            if points["x"].max() >= config["scene"]["tank"]["max"][0] - config["kernel"]["support_radius"]:
                support_time = float(frame["time"])
                break
    summary = json.loads((run / "summary.json").read_text())
    metrics = {
        "status": summary["status"], "steps": int(data["step"][-1]),
        "initial_energy_J": energy0, "energy_change_J": float(data["energy_change"][-1]),
        "energy_change_percent": float(100*data["energy_change"][-1]/abs(energy0)),
        "contact_change_J": float(contact[-1]), "pressure_change_excluding_contact_J": float(pressure[-1]),
        "gravity_and_advection_change_J": float(other[-1]),
        "energy_accounting_max_abs_error_J": float(np.max(np.abs(closure))),
        "peak_compression": float(data["compression_max"].max()),
        "max_courant_number": float(data["courant_number"].max()),
        "first_geometric_contact_time_s": float(data["time"][contacts[0]]) if len(contacts) else None,
        "first_saved_frame_with_right_wall_kernel_support_s": support_time,
        "density_nonconverged_steps": summary["density_nonconverged_steps"],
        "divergence_nonconverged_steps": summary["divergence_nonconverged_steps"],
        "wall_penetration_steps": summary["wall_penetration_steps"],
    }
    curves = {"time": data["time"], "energy": data["energy_change"], "contact": contact,
              "pressure": pressure, "other": other, "kinetic": data["kinetic_energy"]}
    return metrics, curves


def accounting_plot(name, metrics, curves, destination):
    fig, ax = plt.subplots(figsize=(10, 5), layout="constrained")
    scale = 100/abs(metrics["initial_energy_J"])
    for field, label in [("energy", "Total mechanical-energy change"),
                         ("contact", "Geometric contact"),
                         ("pressure", "DFSPH corrections, excluding contact"),
                         ("other", "Gravity predictor + potential-energy change")]:
        ax.plot(curves["time"], curves[field]*scale, label=label)
    ax.set(title=name, xlabel="Physical time [s]", ylabel="Change / initial energy [%]")
    ax.grid(alpha=0.25)
    ax.legend()
    fig.savefig(destination / f"{name}_accounting.png", dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    out = args.out or ROOT / "outputs" / ("walls_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S"))
    out.mkdir(parents=True, exist_ok=False)
    (out / "plots").mkdir()
    base = json.loads((ROOT / "experiments/clompa_experiments/dam_break.json").read_text())
    base["sampling"] = {"particle_spacing": 0.025}
    base["kernel"]["support_radius"] = 0.1
    base["boundaries"]["sample_spacing"] = 0.025
    base["time"].update(duration=0.8, adaptive=False, initial_dt=0.001)
    base["output"].update(frame_interval=0.02, write_frames=True)
    cases = {}
    for width in (2, 4):
        config = json.loads(json.dumps(base))
        config["scene"]["tank"]["max"][0] = width
        cases[f"dam_width_{width}"] = config
    block = json.loads(json.dumps(base))
    block["fluid"]["gravity"] = [0, 0]
    block["scene"] = {"tank": {"min": [0, 0], "max": [1, 2]},
                      "fluid_block": {"min": [0.3, 0.3], "max": [0.6, 0.6]},
                      "initial_velocity": [1, 0]}
    for dt in (0.001, 0.0005, 0.00025):
        config = json.loads(json.dumps(block))
        config["time"]["initial_dt"] = dt
        # Residual is dt * (D rho / Dt) / rho0: keep the rate threshold fixed.
        config["solver"]["divergence_tolerance"] = block["solver"]["divergence_tolerance"] * dt / block["time"]["initial_dt"]
        cases[f"normal_dt_{dt:g}"] = config
    config = json.loads(json.dumps(block))
    config["scene"]["tank"]["max"][0] = 3
    cases["normal_free_control"] = config
    for near in (False, True):
        config = json.loads(json.dumps(block))
        config["scene"]["initial_velocity"] = [0, 1]
        if near:
            config["scene"]["fluid_block"] = {"min": [0.7, 0.3], "max": [1.0, 0.6]}
        cases["tangential_near_wall" if near else "tangential_free_control"] = config
    results, curves = {}, {}
    for name, config in cases.items():
        path = out / f"{name}.json"
        path.write_text(json.dumps(config, indent=2) + "\n")
        print("Running", name, flush=True)
        with (out / f"{name}.log").open("w") as log:
            process = subprocess.run([str(args.binary.resolve()), str(path), str(out / name)], stdout=log, stderr=subprocess.STDOUT)
        subprocess.run([sys.executable, str(ROOT / "scripts/provenance.py"), str(out / name), str(args.binary.resolve().parent)], check=True)
        metrics, values = analyze(out / name)
        metrics["exit_code"] = process.returncode
        results[name], curves[name] = metrics, values
        accounting_plot(name, metrics, values, out / "plots")
        print(f'  status={metrics["status"]} energy={metrics["energy_change_percent"]:+.4f}% contact={metrics["contact_change_J"]:+.5g} J pressure={metrics["pressure_change_excluding_contact_J"]:+.5g} J', flush=True)
    references = {}
    for name in ("dam_break_adaptive_checked", "dam_break_checked", "clompa_test"):
        run = ROOT / "outputs" / name
        if (run / "diagnostics.csv").exists():
            metrics, values = analyze(run)
            references[name] = metrics
            accounting_plot(name, metrics, values, out / "plots")
    fig, axes = plt.subplots(2, 2, figsize=(13, 9), layout="constrained")
    groups = [("Dam break: opposite wall distance", ["dam_width_2", "dam_width_4"], "energy"),
              ("Gravity-free normal impact: timestep sensitivity", [n for n in cases if n.startswith("normal_")], "energy"),
              ("Direct contact loss in normal impact", [n for n in cases if n.startswith("normal_dt_")], "contact"),
              ("Tangential motion: near wall and free control", [n for n in cases if n.startswith("tangential_")], "energy")]
    for ax, (title, names, field) in zip(axes.flat, groups):
        for name in names:
            ax.plot(curves[name]["time"], 100*curves[name][field]/abs(results[name]["initial_energy_J"]), label=name)
        ax.set(title=title, xlabel="Physical time [s]", ylabel="Change / initial energy [%]")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8)
    fig.savefig(out / "plots/comparison.png", dpi=160)
    plt.close(fig)
    checks = {"all_runs_completed": all(m["status"] == "completed" and m["exit_code"] == 0 for m in results.values()),
              "energy_accounting_closes": all(m["energy_accounting_max_abs_error_J"] < 1e-8*max(1, abs(m["initial_energy_J"])) for m in [*results.values(), *references.values()]),
              "normal_free_control_has_no_contacts": results["normal_free_control"]["first_geometric_contact_time_s"] is None,
              "long_dam_has_no_right_wall_support": results["dam_width_4"]["first_saved_frame_with_right_wall_kernel_support_s"] is None}
    early = curves["dam_width_2"]["time"] <= 0.45
    comparisons = {"dam_max_energy_difference_before_0_45_s_J": float(np.max(np.abs(
        curves["dam_width_2"]["energy"][early] - curves["dam_width_4"]["energy"][early])))}
    report = {"comparisons": comparisons, "checks": checks, "experiments": results, "references": references,
              "interpretation": "A discrete operation budget, not calibrated physical dissipation. Pressure and geometric contact interact; this partition does not establish counterfactual causality. Initial normal block kinetic energy is 45 J. Fixed particle spacing and density tolerance; normal-impact divergence tolerance scales with dt to hold the normalized density-rate stopping threshold fixed. No spatial or formal temporal convergence claim."}
    (out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"output": str(out), "checks": checks}, indent=2))
    return 0 if all(checks.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
