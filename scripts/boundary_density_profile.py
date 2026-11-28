"""Measure wall density geometry; never change simulation defaults or run timesteps.

Run with the project's analysis Python, e.g.:
  .venv/bin/python scripts/boundary_density_profile.py --out outputs/new_wall_profiles
Build the measurement executable first: cmake --build build --target boundary_profile
"""
import argparse
import copy
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def plot_reference(directory):
    """Separate contributions and compare candidate offsets at identical geometry."""
    c = json.loads((directory / "config.json").read_text())
    dx = c["sampling"]["particle_spacing"]
    data = np.genfromtxt(directory / "profiles.csv", delimiter=",", names=True,
                         dtype=None, encoding="utf-8")
    summary = json.loads((directory / "summary.json").read_text())
    labels = {"current": "Current offset", "flat_matched": "Match straight wall",
              "corner_matched": "Match corner", "offset_1.5dx": "Offset 1.5 dx"}
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")

    # Moving the entire fluid half-space leaves the fluid contribution unchanged.
    current = data[(data["layout"] == "current") & (data["row"] == 0)]
    for field in ("fluid", "boundary", "total"):
        axes[0, 0].plot(current["gap"] / dx, current[field], label=field)
    axes[0, 0].set_title("Current offset: nearest fluid row")

    # Compare the first-row pressure onset and all three sampled fluid layers.
    for key, label in labels.items():
        rows = data[data["layout"] == key]
        first = rows[rows["row"] == 0]
        axes[0, 1].plot(first["gap"] / dx, first["total"], label=label)
        initial = rows[np.isclose(rows["gap"], 0.5 * dx)]
        axes[1, 0].plot(initial["row"] + 0.5, initial["total"], "-o", label=label)
    axes[0, 1].set_title("First-row density as fluid approaches wall")
    axes[1, 0].set_title("Straight wall: initial first three fluid layers")

    # Use the actual tank corner, with the production sampler and normalization.
    layouts = {row["name"]: row for row in summary["layouts"]}
    fluid = [layouts[key]["corner_fluid"] for key in labels]
    boundary = [layouts[key]["corner_boundary"] for key in labels]
    axes[1, 1].bar(list(labels.values()), fluid, label="fluid")
    axes[1, 1].bar(list(labels.values()), boundary, bottom=fluid, label="boundary")
    axes[1, 1].tick_params(axis="x", labelrotation=15)
    axes[1, 1].set_title("Actual tank: initial corner density")

    for ax in axes.flat:
        ax.axhline(1, color="black", linestyle="--", linewidth=1, label="rest density")
        ax.set_ylabel("Density / rest density")
        ax.grid(alpha=0.2)
        ax.legend(fontsize=8)
    for ax in axes[0]:
        ax.axvline(0.5, color="grey", linestyle=":", linewidth=1)
        ax.set_xlabel("First fluid-row distance from physical wall / dx")
    axes[1, 0].set_xlabel("Fluid layer-center distance from physical wall / dx")
    fig.savefig(directory.parent / "density_profiles.png", dpi=170)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT / "experiments/clompa_experiments/dam_break.json")
    parser.add_argument("--binary", type=Path, default=ROOT / "build/boundary_profile")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    out = args.out or ROOT / "outputs" / ("wall_profiles_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S"))
    out.mkdir(parents=True, exist_ok=False)
    binary = args.binary.resolve()
    base = json.loads(args.config.read_text())
    dx = base.get("sampling", {}).get("particle_spacing", 0.01)
    ds = base.get("boundaries", {}).get("sample_spacing", 0.01)
    radius = base.get("kernel", {}).get("support_radius", 4 * dx)

    # Small, explicit geometry comparisons distinguish support length, boundary
    # resolution, and uniform refinement. These are not dynamic convergence tests.
    cases = {"reference": copy.deepcopy(base)}
    for name in ("finer_boundary", "shorter_support", "refined_fluid", "refined_both"):
        c = copy.deepcopy(base)
        c.setdefault("sampling", {}).pop("expected_particle_count", None)
        if name in ("finer_boundary", "refined_both"):
            c.setdefault("boundaries", {})["sample_spacing"] = ds / 2
        if name == "shorter_support":
            c.setdefault("kernel", {})["support_radius"] = 2 * dx
        if name in ("refined_fluid", "refined_both"):
            c["sampling"]["particle_spacing"] = dx / 2
            c.setdefault("kernel", {})["support_radius"] = radius / 2
        cases[name] = c

    results = {}
    for name, config in cases.items():
        path = out / (name + ".json")
        path.write_text(json.dumps(config, indent=2) + "\n")
        process = subprocess.run([str(binary), str(path), str(out / name)],
                                 capture_output=True, text=True)
        (out / (name + ".log")).write_text(process.stdout + process.stderr)
        if process.returncode:
            raise RuntimeError(f"{name} failed; inspect {out / (name + '.log')}")
        results[name] = json.loads((out / name / "summary.json").read_text())

    plot_reference(out / "reference")
    (out / "report.json").write_text(json.dumps({
        "interpretation": "Static geometry only; fitted offsets are candidates for review, not validated defaults.",
        "diagnostic_binary": str(binary),
        "diagnostic_binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
        "cases": results}, indent=2) + "\n")
    subprocess.run([sys.executable, str(ROOT / "scripts/provenance.py"),
                    str(out), str(binary.parent)], check=True)
    print(out)
    for name, result in results.items():
        candidate = next(row for row in result["layouts"] if row["name"] == "corner_matched")
        print(name, json.dumps(candidate))


if __name__ == "__main__":
    main()
