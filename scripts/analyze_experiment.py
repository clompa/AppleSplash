"""Analyze one managed experiment; keep all derived files inside its run folder.

  .venv/bin/python scripts/analyze_experiment.py 01_hydrostatic
The operation budget subtracts contact from each projection before counting it
once separately. Its closure checks accounting, not physical energy conservation.
"""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def analyze(run):
    records = run / "records"
    c = json.loads((records / "config.json").read_text())
    summary = json.loads((records / "summary.json").read_text())
    if summary["status"] == "running":
        raise RuntimeError("Wait for the run to finish before analyzing it")
    d = np.atleast_1d(np.genfromtxt(records / "diagnostics.csv", delimiter=",", names=True))
    out = run / "analysis"
    out.mkdir(exist_ok=True)

    # Recorded projection work includes contact. Remove the matching stage's
    # contact subset, then count total geometric-contact work exactly once.
    density = np.cumsum(d["density_projection_delta_ke"] - d["density_contact_delta_ke"])
    divergence = np.cumsum(d["divergence_projection_delta_ke"] - d["divergence_contact_delta_ke"])
    contact = np.cumsum(d["contact_delta_ke"])
    gravity = np.asarray(c["fluid"]["gravity"])
    previous_px = np.r_[d["momentum_x"][0], d["momentum_x"][:-1]]
    previous_py = np.r_[d["momentum_y"][0], d["momentum_y"][:-1]]
    gravity_work = d["dt"] * (gravity[0]*previous_px + gravity[1]*previous_py)
    gravity_work += 0.5*d["mass"]*np.dot(gravity, gravity)*d["dt"]**2
    potential_change = np.diff(d["potential_energy"], prepend=d["potential_energy"][0])
    integration = np.cumsum(gravity_work + potential_change)
    closure = d["energy_change"] - density - divergence - contact - integration

    # Compare early and late motion without assuming hydrostatic pressure was
    # initialized. Fractional windows use physical time, not numbers of adaptive steps.
    early = d["time"] <= 0.25*d["time"][-1]
    late = d["time"] >= 0.75*d["time"][-1]
    contacts = np.flatnonzero(d["wall_contact_projections"] > 0)
    initial_energy = float(d["total_energy"][0])
    metrics = {
        "experiment_id": run.name, "status": summary["status"], "time_s": float(d["time"][-1]),
        "steps": summary["steps"], "particles": summary["particle_count"],
        "initial_energy_J": initial_energy,
        "energy_change_percent": summary["final_energy_change_percent"],
        "peak_energy_gain_percent": float(100*d["energy_change"].max()/abs(initial_energy)) if abs(initial_energy)>1e-12 else None,
        "peak_compression_percent": float(100*d["compression_max"].max()),
        "final_kinetic_J": float(d["kinetic_energy"][-1]),
        "peak_kinetic_J": float(d["kinetic_energy"].max()),
        "early_peak_kinetic_J": float(d["kinetic_energy"][early].max()),
        "late_peak_kinetic_J": float(d["kinetic_energy"][late].max()),
        "late_min_kinetic_J": float(d["kinetic_energy"][late].min()),
        "late_mean_kinetic_J": (float(np.trapezoid(d["kinetic_energy"][late], d["time"][late]) /
                                      (d["time"][late][-1] - d["time"][late][0]))
                                if np.count_nonzero(late) > 1 else float(d["kinetic_energy"][late][0])),
        "late_center_y_range_m": float(np.ptp(d["center_y"][late])),
        "peak_kinetic_percent_initial_energy": float(100*d["kinetic_energy"].max()/abs(initial_energy)) if abs(initial_energy)>1e-12 else None,
        "peak_speed_m_s": float(d["speed_max"].max()),
        "density_nonconverged_steps": summary["density_nonconverged_steps"],
        "divergence_nonconverged_steps": summary["divergence_nonconverged_steps"],
        "max_density_iterations": summary["max_density_iterations"],
        "max_divergence_iterations": summary["max_divergence_iterations"],
        "wall_crossing_steps": summary["wall_penetration_steps"],
        "contact_applications": int(d["wall_contact_projections"].sum()),
        "first_contact_time_s": float(d["time"][contacts[0]]) if len(contacts) else None,
        "density_pressure_work_J": float(density[-1]),
        "divergence_pressure_work_J": float(divergence[-1]),
        "contact_work_J": float(contact[-1]),
        "gravity_and_advection_work_J": float(integration[-1]),
        "budget_max_error_J": float(np.max(np.abs(closure))),
        "initial_center_m": [float(d["center_x"][0]), float(d["center_y"][0])],
        "final_center_m": [float(d["center_x"][-1]), float(d["center_y"][-1])],
        "final_mass_outside_tank_kg": float(d["mass_outside_tank"][-1]),
        "peak_mass_outside_tank_kg": float(d["mass_outside_tank"].max()),
    }
    # Partition the last SAVED frame, whose timestamp is explicit. Escaped droplets
    # remain simulated; global energy and speed can eventually be dominated by them.
    with (records / "frames.csv").open() as stream:
        frames = list(csv.DictReader(stream))
    if frames:
        frame = frames[-1]
        p = np.atleast_1d(np.genfromtxt(records / frame["file"], delimiter=",", names=True))
        lo, hi = np.asarray(c["scene"]["tank"]["min"]), np.asarray(c["scene"]["tank"]["max"])
        outside = (p["x"]<lo[0]) | (p["x"]>hi[0]) | (p["y"]<lo[1]) | (p["y"]>hi[1])
        mass = c["fluid"]["rest_density"] * c["sampling"]["particle_spacing"]**2 * c["fluid"]["slice_depth"]
        kinetic = 0.5*mass*(p["vx"]**2+p["vy"]**2)
        potential = -mass*(gravity[0]*(p["x"]-lo[0]) + gravity[1]*(p["y"]-lo[1]))
        metrics["last_saved_frame"] = {"time_s": float(frame["time"]),
            "outside_particles": int(outside.sum()), "outside_kinetic_J": float(kinetic[outside].sum()),
            "outside_potential_J": float(potential[outside].sum()), "inside_kinetic_J": float(kinetic[~outside].sum())}
        if "hydrostatic" in run.name:
            # A particle-based surface proxy: mean height of the highest nx
            # particles. It measures motion without claiming surface reconstruction.
            nx = max(1, int(np.floor(
                (c["scene"]["fluid_block"]["max"][0] - c["scene"]["fluid_block"]["min"][0]) /
                c["sampling"]["particle_spacing"] + 1e-9)))
            surface = []
            for entry in frames:
                if float(entry["time"]) >= 0.75*d["time"][-1]:
                    points = np.atleast_1d(np.genfromtxt(records / entry["file"], delimiter=",", names=True))
                    surface.append((float(entry["time"]), float(np.sort(points["y"])[-nx:].mean())))
            metrics["late_surface_proxy_range_m"] = float(np.ptp([height for _, height in surface]))
            metrics["final_surface_proxy_m"] = surface[-1][1]
            with (out / "surface_proxy.csv").open("w") as stream:
                writer = csv.writer(stream)
                writer.writerow(["time", "mean_height_highest_nx_particles"])
                writer.writerows(surface)

    checks = {"completed": summary["status"] == "completed",
              "no_detected_crossings": summary["wall_penetration_steps"] == 0,
              "compression_below_one_percent": metrics["peak_compression_percent"] < 1,
              "no_energy_gain_above_one_percent": metrics["peak_energy_gain_percent"] is None or metrics["peak_energy_gain_percent"] < 1,
              "constant_mass": bool(np.allclose(d["mass"], d["mass"][0], rtol=0, atol=1e-12)),
              "operation_budget_closes": metrics["budget_max_error_J"] < 1e-8*max(1, abs(initial_energy))}
    if "hydrostatic" in run.name:
        checks["hydrostatic_peak_kinetic_below_one_percent_initial_energy"] = metrics["peak_kinetic_percent_initial_energy"] < 1
    # Archive the analysis source separately from the original simulation snapshot;
    # analyzing a run must never rewrite its original provenance or records.
    shutil.copy2(Path(__file__), out / "analysis_source.py")
    report = {"analyzed_at": datetime.now(timezone.utc).isoformat(),
              "analysis_source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "checks": checks, "metrics": metrics,
              "interpretation": "Regression criteria and operation accounting, not physical calibration or proof of convergence. Contact remains enabled."}
    (out / "report.json").write_text(json.dumps(report, indent=2) + "\n")

    # Plot motion and the signed operation budget separately to keep small residual
    # hydrostatic kinetic energy visible beside a much larger potential energy.
    fig, axes = plt.subplots(1, 2, figsize=(12, 4), layout="constrained")
    axes[0].plot(d["time"], d["kinetic_energy"], label="Kinetic energy")
    axes[0].set(title=run.name, ylabel="Kinetic energy [J]")
    for values, label in [(d["energy_change"], "Total"), (density, "Density pressure"),
                           (divergence, "Divergence pressure"), (contact, "Geometric contact"),
                           (integration, "Gravity + advection")]:
        axes[1].plot(d["time"], values, label=label)
    axes[1].set(title="Applied-operation energy budget", ylabel="Energy change [J]")
    for ax in axes:
        ax.set_xlabel("Physical time [s]")
        ax.grid(alpha=0.2)
        ax.legend(fontsize=8)
    fig.savefig(out / "energy_budget.png", dpi=170)
    plt.close(fig)
    subprocess.run([sys.executable, str(ROOT / "scripts/plot.py"), str(records), "--out", str(out)], check=True)
    print(json.dumps(report, indent=2))
    return all(checks.values())


def compare(run, reference):
    """Overlay physical-time curves; retain the comparison in the current run only."""
    out = run / "analysis"
    fig, axes = plt.subplots(1, 3, figsize=(14, 4), layout="constrained")
    comparison = {}
    configs = []
    references = [json.loads((folder / "records/summary.json").read_text())["initial_energy"]
                  for folder in (reference, run)]
    relative_energy = all(abs(value) > 1e-12 for value in references)
    for folder in (reference, run):
        d = np.atleast_1d(np.genfromtxt(folder / "records/diagnostics.csv", delimiter=",", names=True))
        c = json.loads((folder / "records/config.json").read_text())
        configs.append(c)
        report = json.loads((folder / "analysis/report.json").read_text())
        comparison[folder.name] = report["metrics"]
        label = f"{folder.name} (dt={c['time']['initial_dt']} s)"
        axes[0].plot(d["time"], d["kinetic_energy"], label=label)
        energy = 100*d["energy_change"]/abs(d["total_energy"][0]) if relative_energy else d["energy_change"]
        axes[1].plot(d["time"], energy, label=label)
        axes[2].plot(d["time"], 100*d["compression_max"], label=label)
    for ax, title, units in zip(axes, ("Kinetic energy", "Mechanical-energy change", "Maximum compression"),
                                ("J", "% of initial energy" if relative_energy else "J", "% of rest density")):
        ax.set(title=title, ylabel=units, xlabel="Physical time [s]")
        ax.grid(alpha=0.2)
        ax.legend(fontsize=7)
    fig.savefig(out / "comparison.png", dpi=170)
    plt.close(fig)
    same_spacing = configs[0]["sampling"]["particle_spacing"] == configs[1]["sampling"]["particle_spacing"]
    interpretation = ("Timestep sensitivity at fixed resolution; not a convergence proof." if same_spacing else
                      "Resolution comparison; fluid, kernel and boundary spacing change together. Not a convergence proof.")
    (out / "comparison.json").write_text(json.dumps({"runs": comparison,
        "interpretation": interpretation}, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("experiment_id")
    parser.add_argument("--output-root", type=Path, default=ROOT / "outputs")
    parser.add_argument("--compare-to", help="Compare against an already analyzed experiment ID")
    args = parser.parse_args()
    run = args.output_root / args.experiment_id
    passed = analyze(run)
    if args.compare_to:
        compare(run, args.output_root / args.compare_to)
    raise SystemExit(0 if passed else 1)
