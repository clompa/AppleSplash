"""Compare wall offsets using gravity-free startup, impact and translation controls.

Build first, then run with the project's analysis Python:
  .venv/bin/python scripts/offset_experiment.py --out outputs/new_offset_experiment
All cases keep the production solver controls. The half-dt case scales divergence
tolerance with dt to preserve the same physical density-rate stopping threshold.
"""
import argparse
import copy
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


def make_cases():
    """Specify physical scenes independently of the production example defaults."""
    base = json.loads((ROOT / "experiments/clompa_experiments/dam_break.json").read_text())
    base["sampling"] = {"particle_spacing": 0.025}
    base["kernel"]["support_radius"] = 0.1
    base["boundaries"]["sample_spacing"] = 0.025
    base["fluid"]["gravity"] = [0, 0]
    base["time"].update(adaptive=False, initial_dt=0.001, max_dt=0.001, duration=0.02)
    base["output"].update(write_frames=True, frame_interval=0.01)
    cases = {}
    for offset in (0.5, 1.3):
        c = copy.deepcopy(base)
        c["boundaries"]["inward_offset_ratio"] = offset
        cases[f"startup_offset_{offset}"] = c

        # The block begins beyond wall support. At 1 m/s it encounters the right
        # wall within this run; the following 0.4 s reveals the post-impact response.
        c = copy.deepcopy(c)
        c["scene"] = {"tank": {"min": [0, 0], "max": [1, 2]},
                      "fluid_block": {"min": [0.3, 0.3], "max": [0.6, 0.6]},
                      "initial_velocity": [1, 0]}
        c["time"]["duration"] = 0.8
        c["output"]["frame_interval"] = 0.02
        cases[f"impact_offset_{offset}"] = c

    # Repeat candidate startup at the original example's fluid/kernel resolution.
    c = copy.deepcopy(cases["startup_offset_1.3"])
    c["sampling"]["particle_spacing"] = 0.01
    c["kernel"]["support_radius"] = 0.04
    c["boundaries"]["sample_spacing"] = 0.01
    cases["startup_fine_offset_1.3"] = c

    c = copy.deepcopy(cases["impact_offset_1.3"])
    c["time"]["initial_dt"] *= 0.5
    c["solver"]["divergence_tolerance"] *= 0.5
    cases["impact_half_dt_offset_1.3"] = c

    # Only widen the tank: translation then remains outside opposite-wall support.
    c = copy.deepcopy(cases["impact_offset_1.3"])
    c["scene"]["tank"]["max"][0] = 3
    cases["free_translation_offset_1.3"] = c

    # In the finite tank the spreading sheet can later reach the floor. Keep
    # those records, and add a taller tank to isolate the primary side-wall impact.
    for name in ("impact_offset_0.5", "impact_offset_1.3", "impact_half_dt_offset_1.3"):
        c = copy.deepcopy(cases[name])
        c["scene"]["tank"]["min"][1] = -3
        c["scene"]["tank"]["max"][1] = 3
        cases["isolated_" + name] = c
    return cases


def analyze(run):
    """Separate recorded operations; projection energy ALREADY includes contact."""
    d = np.atleast_1d(np.genfromtxt(run / "diagnostics.csv", delimiter=",", names=True))
    summary = json.loads((run / "summary.json").read_text())
    density = np.cumsum(d["density_projection_delta_ke"] - d["density_contact_delta_ke"])
    divergence = np.cumsum(d["divergence_projection_delta_ke"] - d["divergence_contact_delta_ke"])
    contact = np.cumsum(d["contact_delta_ke"])
    # Gravity and all other forces are zero in this suite. Kinetic-energy change
    # must therefore equal these three applied-operation budgets, including failures.
    change = d["kinetic_energy"] - d["kinetic_energy"][0]
    closure = change - density - divergence - contact
    contacts = np.flatnonzero(d["wall_contact_projections"] > 0)
    final_change = float(change[-1])
    metrics = {
        "status": summary["status"], "steps": summary["steps"],
        "initial_energy_J": float(d["kinetic_energy"][0]),
        "final_energy_J": float(d["kinetic_energy"][-1]),
        "energy_change_J": final_change,
        "energy_change_percent": summary["final_energy_change_percent"],
        "density_pressure_work_J": float(density[-1]),
        "divergence_pressure_work_J": float(divergence[-1]),
        "contact_work_J": float(contact[-1]),
        "contact_share_of_net_loss": float(-contact[-1]/-final_change) if final_change < -1e-10 else None,
        "contact_projection_applications": int(np.sum(d["wall_contact_projections"])),
        "first_contact_time_s": float(d["time"][contacts[0]]) if len(contacts) else None,
        "initial_peak_compression": float(d["compression_max"][0]),
        "peak_compression": float(d["compression_max"].max()),
        "peak_speed_m_s": float(d["speed_max"].max()),
        "max_courant_number": summary["max_courant_number"],
        "density_nonconverged_steps": summary["density_nonconverged_steps"],
        "divergence_nonconverged_steps": summary["divergence_nonconverged_steps"],
        "wall_crossing_steps": summary["wall_penetration_steps"],
        "budget_max_error_J": float(np.max(np.abs(closure))),
    }
    curves = {"time": d["time"], "energy": d["kinetic_energy"], "change": change,
              "density_pressure": density, "divergence_pressure": divergence,
              "contact": contact, "compression": d["compression_max"]}
    return metrics, curves


def plot(results, curves, out):
    """Keep zero-energy startup in joules; normalize impacts by their initial 45 J."""
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    for name in ("startup_offset_0.5", "startup_offset_1.3", "startup_fine_offset_1.3"):
        v = curves[name]
        status = results[name]["status"]
        axes[0, 0].plot(v["time"], v["energy"], "--" if status != "completed" else "-",
                        label=f"{name} ({status})")
    axes[0, 0].set(title="Gravity-free startup", ylabel="Kinetic energy [J]")
    axes[0, 0].set_yscale("symlog", linthresh=1e-8)
    impact_names = ("impact_offset_0.5", "impact_offset_1.3", "impact_half_dt_offset_1.3", "free_translation_offset_1.3")
    for name in impact_names:
        v = curves[name]
        style = "--" if results[name]["status"] != "completed" else "-"
        axes[0, 1].plot(v["time"], 100*v["change"]/results[name]["initial_energy_J"], style, label=name)
        axes[1, 1].plot(v["time"], 100*v["compression"], style, label=name)
    axes[0, 1].set(title="Normal impact and free translation", ylabel="Energy change / initial energy [%]")
    axes[1, 1].set(title="Actual compression (dashed = failed run)", ylabel="Maximum positive density error [%]")
    candidate = curves["impact_offset_1.3"]
    for field in ("change", "density_pressure", "divergence_pressure", "contact"):
        axes[1, 0].plot(candidate["time"], candidate[field], label=field)
    axes[1, 0].set(title="Candidate impact: operation budget", ylabel="Energy change [J]")
    for ax in axes.flat:
        ax.set_xlabel("Physical time [s]")
        ax.grid(alpha=0.2)
        ax.legend(fontsize=7)
    fig.savefig(out / "comparison.png", dpi=170)
    plt.close(fig)

    # A second plot separates the side-wall encounter from the later floor effect.
    fig, axes = plt.subplots(1, 3, figsize=(14, 4), layout="constrained")
    for name in ("isolated_impact_offset_0.5", "isolated_impact_offset_1.3", "isolated_impact_half_dt_offset_1.3"):
        v = curves[name]
        axes[0].plot(v["time"], 100*v["change"]/results[name]["initial_energy_J"], label=name)
        axes[1].plot(v["time"], v["contact"], label=name)
        axes[2].plot(v["time"], 100*v["compression"], label=name)
    for ax, title, ylabel in zip(axes, ("Isolated side-wall impact", "Geometric-contact work", "Actual compression"),
                                 ("Energy change / initial energy [%]", "Energy change [J]", "Maximum compression [%]")):
        ax.set(title=title, ylabel=ylabel, xlabel="Physical time [s]")
        ax.grid(alpha=0.2)
        ax.legend(fontsize=7)
    fig.savefig(out / "isolated_comparison.png", dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=ROOT / "build/dam_break")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--analyze-only", action="store_true",
                        help="Regenerate analysis from existing runs without rerunning physics")
    parser.add_argument("--resume", action="store_true",
                        help="Reuse matching existing runs, including failed control runs; execute missing cases")
    args = parser.parse_args()
    out = args.out or ROOT / "outputs" / ("offset_experiment_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S"))
    if args.analyze_only or args.resume:
        if args.out is None or not out.is_dir():
            parser.error("--analyze-only/--resume requires an existing --out directory")
    else:
        out.mkdir(parents=True, exist_ok=False)
    binary = args.binary.resolve()
    results, curves = {}, {}
    for name, config in make_cases().items():
        path = out / (name + ".json")
        execution = out / (name + ".execution.json")
        reuse = (args.analyze_only or args.resume) and (out / name / "summary.json").exists()
        if reuse and json.loads(path.read_text()) != config:
            raise RuntimeError(f"Saved input differs for {name}; refusing to reuse it")
        if args.analyze_only and not reuse:
            raise RuntimeError(f"Missing recording for {name}")
        if not reuse:
            path.write_text(json.dumps(config, indent=2) + "\n")
            print("Running", name, flush=True)
            with (out / (name + ".log")).open("w") as stream:
                process = subprocess.run([str(binary), str(path), str(out / name)], stdout=stream, stderr=subprocess.STDOUT)
            execution.write_text(json.dumps({"exit_code": process.returncode,
                                              "source": "observed_process_returncode"}) + "\n")
            # Preserve original execution provenance, also for numerical failures.
            subprocess.run([sys.executable, str(ROOT / "scripts/provenance.py"),
                            str(out / name), str(binary.parent)], check=True)
        metrics, values = analyze(out / name)
        # Older runs may predate the execution record. The application's contract
        # maps completed to 0 and numerical failure to 1; label inferred codes.
        record = json.loads(execution.read_text()) if execution.exists() else {
            "exit_code": 0 if metrics["status"] == "completed" else 1,
            "source": "inferred_from_summary_status"}
        metrics["exit_code"] = record["exit_code"]
        metrics["exit_code_source"] = record["source"]
        results[name], curves[name] = metrics, values
        print(json.dumps(metrics), flush=True)

    candidates = [v for k, v in results.items() if "1.3" in k]
    checks = {
        "candidate_runs_completed": all(v["status"] == "completed" and v["exit_code"] == 0 for v in candidates),
        "candidate_no_detected_crossings": all(v["wall_crossing_steps"] == 0 for v in candidates),
        "candidate_startup_stays_at_rest": all(results[k]["peak_speed_m_s"] < 1e-8 for k in ("startup_offset_1.3", "startup_fine_offset_1.3")),
        "free_translation_preserves_energy": abs(results["free_translation_offset_1.3"]["energy_change_J"]) < 1e-8,
        "operation_budgets_close": all(v["budget_max_error_J"] < 1e-8*max(1, v["initial_energy_J"], v["final_energy_J"]) for v in results.values()),
    }
    (out / "report.json").write_text(json.dumps({"checks": checks, "runs": results,
        "interpretation": "Controlled offset comparison, not full wall validation. Contact remains enabled. No crossing alone is not evidence for pressure-only containment. Work partition describes applied operations, not counterfactual causality. Baseline startup is expected to expose the known initialization problem."}, indent=2) + "\n")
    plot(results, curves, out)
    print(json.dumps({"output": str(out), "checks": checks}, indent=2))
    return 0 if all(checks.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
