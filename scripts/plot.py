"""Compare recorded physics diagnostics at their actual physical timestamps."""
import argparse
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from scene_geometry import objects_at_frame, object_outline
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
    run_panels = list(panels)
    if "coupled_total_energy" in d.dtype.names:
        # Dynamic runs expose combined energy explicitly; retain the historical
        # fluid-only drift panel with a label that makes its scope unambiguous.
        run_panels[0] = ("Fluid + dynamic body energy", "J", [
            ("coupled_total_energy", "Total", "red"),
            ("coupled_kinetic_energy", "Kinetic", "green"),
            ("coupled_potential_energy", "Potential", "blue")])
        run_panels[1] = ("Fluid energy drift", "J", panels[1][2])
    # Keep active energy visible while accounting explicitly for exported fluid.
    # The ledger stores energy AT removal, not the particle's hypothetical later motion.
    if "energy_with_removed" in d.dtype.names:
        accounted = "coupled_energy_with_removed" if "coupled_total_energy" in d.dtype.names else "energy_with_removed"
        title, units, curves = run_panels[0]
        run_panels[0] = (title, units, [*curves, (accounted, "Total incl. removed", "purple")])
        title, units, curves = run_panels[1]
        run_panels[1] = (title, units, [*curves, ("energy_change_with_removed", "Incl. removed fluid", "purple")])
    for ax, (title, ylabel, quantities) in zip(axes.flat, run_panels):
        for field, label, color in quantities:
            ax.plot(d["time"], d[field], color=color, linestyle="-", label=label)
        ax.set(title=f"{run.name}: {title}", xlabel="Physical time [s]", ylabel=ylabel)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=9)
fig.savefig(out / "diagnostics.png", dpi=160)
plt.close(fig)
# Initial/final snapshots are qualitative particle views, not reconstructed fluid
# surfaces. Native 3D uses x/z horizontally and y vertically, matching the solver.
for run in args.runs:
    with (run / "frames.csv").open() as stream:
        index = list(csv.DictReader(stream))
    if not index:
        continue
    config = json.loads((run / "config.json").read_text())
    dimension = config.get("dimension", 2)
    fig = plt.figure(figsize=(12, 5), layout="constrained")
    axes = [fig.add_subplot(1, 2, k+1, projection="3d" if dimension == 3 else None)
            for k in range(2)]
    for ax, entry in zip(axes, [index[0], index[-1]]):
        p = np.atleast_1d(np.genfromtxt(run / entry["file"], delimiter=",", names=True))
        tank = config["scene"]["tank"]
        lo, hi = np.array(tank["min"]), np.array(tank["max"])
        coordinates = np.column_stack([p[a] for a in ("x", "y", "z")[:dimension]])
        outside = int(np.any((coordinates < lo) | (coordinates > hi), axis=1).sum())

        if dimension == 3:
            # A fixed tank view keeps the two snapshots comparable. The count
            # reports particles outside the physical tank, including z crossings.
            sc = ax.scatter(p["x"], p["z"], p["y"], s=3, c=p["density_error"],
                            cmap="coolwarm", vmin=-0.1, vmax=0.1, depthshade=False)
            vertices = np.array([[lo[0] if x == 0 else hi[0],
                                  lo[1] if y == 0 else hi[1],
                                  lo[2] if z == 0 else hi[2]]
                                 for y in range(2) for x, z in ((0,0),(1,0),(1,1),(0,1))])
            edges = [(k, (k+1)%4) for k in range(4)]
            edges += [(a+4, b+4) for a, b in edges] + [(k, k+4) for k in range(4)]
            for a, b in edges:
                ax.plot(vertices[[a,b], 0], vertices[[a,b], 2], vertices[[a,b], 1],
                        color="black", linewidth=0.7)

            # Display order x,z,y is purely a plotting convention. Recorded
            # positions and numerical axes remain x,y,z throughout the simulator.
            size = hi-lo
            for limit, axis in ((ax.set_xlim, 0), (ax.set_ylim, 2), (ax.set_zlim, 1)):
                limit(lo[axis]-0.05*size[axis], hi[axis]+0.05*size[axis])
            ax.set_box_aspect(size[[0,2,1]])
            ax.set(xlabel="x [m]", ylabel="z [m]", zlabel="y [m]")
            ax.view_init(elev=22, azim=40)
        else:
            # Preserve the physical object outlines and historical 2D plot layout.
            sc = ax.scatter(p["x"], p["y"], s=3, c=p["density_error"], cmap="coolwarm",
                            vmin=-0.1, vmax=0.1)
            ax.plot([lo[0], lo[0], hi[0], hi[0]], [hi[1], lo[1], lo[1], hi[1]], "k-")
            lower, upper = lo.astype(float), hi.astype(float)
            for obj in objects_at_frame(run, entry, config):
                outline = object_outline(obj)
                ax.add_patch(Polygon(outline, fill=False, edgecolor="darkorange"))
                lower = np.minimum(lower, outline.min(axis=0))
                upper = np.maximum(upper, outline.max(axis=0))
            size = hi-lo
            ax.set_xlim(lower[0]-0.05*size[0], upper[0]+0.05*size[0])
            ax.set_ylim(lower[1]-0.05*size[1], upper[1]+0.05*size[1])
            ax.set(aspect="equal", xlabel="x [m]", ylabel="y [m]")
        ax.set_title(f'{run.name}: t={float(entry["time"]):.3f} s\n{outside} particles outside tank')
    fig.colorbar(sc, ax=axes, label="Relative density error", shrink=0.75)
    fig.savefig(out / f"{run.name}_particles.png", dpi=160)
    plt.close(fig)
print(out)
