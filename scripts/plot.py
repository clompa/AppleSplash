"""Compare recorded physics diagnostics at their actual physical timestamps."""
import argparse
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("runs", nargs="+", type=Path)
parser.add_argument("--out", type=Path)
args = parser.parse_args()
out = args.out or args.runs[0] / "plots"
out.mkdir(parents=True, exist_ok=True)
# Each run has its own six panels so colors can consistently identify quantities.
fig, all_axes = plt.subplots(3, 2 * len(args.runs), figsize=(12 * len(args.runs), 11),
                             squeeze=False, layout="constrained")
panels = [
    ("Mechanical energy", "J", [("total_energy", "Total", "red"),
                                ("kinetic_energy", "Kinetic", "green"),
                                ("potential_energy", "Potential", "blue")]),
    ("Energy drift", "J", [("energy_change", "Energy change", "red")]),
    ("Density error", "relative to rest density", [
        ("compression_mean", "Mean compression", "red"),
        ("compression_max", "Maximum compression", "green"),
        ("bulk_density_error_rms", "Bulk RMS error", "blue")]),
    ("Velocity divergence", "1/s", [("divergence_rms", "All particles RMS", "red"),
                                    ("bulk_divergence_rms", "Bulk RMS", "green")]),
    ("Projection iterations", "iterations", [("density_iterations", "Density", "red"),
                                             ("divergence_iterations", "Divergence", "green")]),
    ("Timestep", "s", [("dt", "Timestep", "red")]),
]
for run_index, run in enumerate(args.runs):
    axes = all_axes[:, 2 * run_index:2 * run_index + 2]
    d = np.atleast_1d(np.genfromtxt(run / "diagnostics.csv", delimiter=",", names=True))
    for ax, (title, ylabel, quantities) in zip(axes.flat, panels):
        for field, label, color in quantities:
            ax.plot(d["time"], d[field], color=color, linestyle="-", label=label)
        ax.set(title=f"{run.name}: {title}", xlabel="Physical time [s]", ylabel=ylabel)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=9)
fig.savefig(out / "diagnostics.png", dpi=160)
plt.close(fig)
# Initial and final particle views for a quick scene sanity check.
for run in args.runs:
    with (run / "frames.csv").open() as stream:
        index = list(csv.DictReader(stream))
    if not len(index):
        continue
    config = json.loads((run / "config.json").read_text())
    fig, axes = plt.subplots(1, 2, figsize=(12, 4), layout="constrained")
    for ax, entry in zip(axes, [index[0], index[-1]]):
        p = np.atleast_1d(np.genfromtxt(run / entry["file"], delimiter=",", names=True))
        sc = ax.scatter(p["x"], p["y"], s=3, c=p["density_error"], cmap="coolwarm", vmin=-0.1, vmax=0.1)
        tank = config["scene"]["tank"]; lo, hi = tank["min"], tank["max"]
        ax.plot([lo[0], lo[0], hi[0], hi[0]], [hi[1], lo[1], lo[1], hi[1]], "k-")
        width, height = hi[0]-lo[0], hi[1]-lo[1]
        ax.set_xlim(lo[0]-0.05*width, hi[0]+0.05*width)
        ax.set_ylim(lo[1]-0.05*height, hi[1]+0.05*height)
        outside = np.count_nonzero((p["x"]<lo[0]) | (p["x"]>hi[0]) | (p["y"]<lo[1]) | (p["y"]>hi[1]))
        ax.set(aspect="equal", title=f'{run.name}: t={float(entry["time"]):.3f} s\n{outside} particles outside tank', xlabel="x [m]", ylabel="y [m]")
    fig.colorbar(sc, ax=list(axes), label="Relative density error")
    fig.savefig(out / f"{run.name}_particles.png", dpi=160); plt.close(fig)
print(out)
