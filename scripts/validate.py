"""Run controlled static/dam-break cases and compare time/resolution changes.

Checks are regression criteria, not claims of convergence to experimental truth.
"""
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import sys
import numpy as np

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("binary", type=Path)
parser.add_argument("--out", type=Path)
parser.add_argument("--duration", type=float, default=0.5)
args = parser.parse_args()
out = args.out or root / "outputs" / ("validation_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S_%f"))
out.mkdir(parents=True, exist_ok=False)
base = json.loads((root / "experiments/clompa_experiments/dam_break.json").read_text())
results = {}
for name, spacing, dt in [("dam_coarse", 0.025, 0.001), ("dam_half_dt", 0.025, 0.0005), ("dam_fine", 0.0125, 0.001), ("hydrostatic", 0.025, 0.001), ("dam_adaptive", 0.025, 0.001)]:
    c = json.loads(json.dumps(base))
    c["sampling"] = {"particle_spacing": spacing}
    c["kernel"]["support_radius"] = 4 * spacing
    # Explicitly refine the boundary along with the fluid in this comparison.
    c["boundaries"]["sample_spacing"] = spacing
    c["time"].update(duration=args.duration, initial_dt=dt, adaptive=name == "dam_adaptive")
    c["output"]["frame_interval"] = args.duration
    if name == "hydrostatic":
        c["scene"]["tank"]["max"] = [0.5, 1]
    config_path = out / f"{name}.json"
    config_path.write_text(json.dumps(c, indent=2) + "\n")
    run = out / name
    result = subprocess.run([str(args.binary.resolve()), str(config_path), str(run)])
    subprocess.run(["python3", str(root / "scripts/provenance.py"), str(run), str(args.binary.resolve().parent)], check=True)
    summary = json.loads((run / "summary.json").read_text())
    data = np.atleast_1d(np.genfromtxt(run / "diagnostics.csv", delimiter=",", names=True))
    summary.update(exit_code=result.returncode, max_compression=float(data["compression_max"].max()),
                   peak_kinetic_energy=float(data["kinetic_energy"].max()), final_center=[float(data["center_x"][-1]),float(data["center_y"][-1])],
                   energy_relative_change=float(data["energy_change"][-1]/data["total_energy"][0]),
                   max_energy_relative_increase=float(data["energy_change"].max()/data["total_energy"][0]))
    results[name] = summary
comparisons = {}
reference = results["dam_coarse"]["final_center"]
for name in ("dam_half_dt", "dam_fine", "dam_adaptive"):
    comparisons[name + "_center_difference"] = float(np.linalg.norm(np.array(results[name]["final_center"]) - reference))
# Hydrostatic startup is not initialized with a pressure field; allow a short transient.
checks = {"all_runs_completed": all(r["status"] == "completed" and r["exit_code"] == 0 for r in results.values()),
          "compression_below_one_percent": all(r["max_compression"] < 0.01 for r in results.values()),
          "no_large_energy_gain": all(r["max_energy_relative_increase"] < 0.01 for r in results.values()),
          "hydrostatic_low_kinetic_energy": results["hydrostatic"]["peak_kinetic_energy"] < 0.01 * 1000*0.5*0.6*9.81*0.3}
report = {"checks": checks, "runs": results, "comparisons": comparisons,
          "interpretation": "Center differences are observations, not proof of spatial convergence; no experimental benchmark is claimed."}
(out / "validation.json").write_text(json.dumps(report, indent=2) + "\n")
subprocess.run([sys.executable, str(root / "scripts/plot.py"), *[str(out/n) for n in results], "--out", str(out/"plots")], check=True)
print(json.dumps({"output": str(out), "checks": checks, "comparisons": comparisons}, indent=2))
raise SystemExit(0 if all(checks.values()) else 1)
