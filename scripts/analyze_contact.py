"""Analyze one managed dry/wet contact run; save derived data under its analysis/.

Usage: python3 scripts/analyze_contact.py outputs/pressure_only_circle
Containment is measured at step endpoints. A completed solver run is not evidence
of continuous fluid-object nonpenetration; no response model is changed here.
"""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import numpy as np
from scene_geometry import objects_at_frame, object_outline, object_distances


def cross(a, b):
    return a[0]*b[1] - a[1]*b[0]


def json_lines(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def momentum_budgets(rows, pressure, contacts, config, metadata):
    """External-impulse budget for fluid + the one dynamic object.

    Bullet split positional stabilization can change the orbital angular term
    without a physical impulse. Its residual is reported, not relabeled as an
    error in the Akinci pressure-reaction ledger.
    """
    mass = metadata["bodies"][1]["mass"]
    gravity = np.array(config["fluid"]["gravity"], dtype=float)
    linear, angular = [], []
    for index in range(1, len(rows)):
        previous, current = rows[index-1], rows[index]
        dt = current["dt"]
        fixed_impulse, fixed_angular = np.zeros(2), 0.0
        for stage in ("density", "divergence"):
            tank = pressure[index][stage]["bodies"][0]
            impulse = np.array(tank["total"]["linear_impulse"])
            fixed_impulse += impulse
            fixed_angular += tank["total"]["angular_impulse"] + cross(tank["origin"], impulse)

        # Pressure delivered TO the fixed tank is opposite to its external action
        # on this system. Both geometric contact terms are impulses TO the system.
        delta = np.array([current["coupled_momentum_"+axis] - previous["coupled_momentum_"+axis]
                          for axis in ("x", "y")])
        fluid_contact = np.array([current["contact_impulse_x"], current["contact_impulse_y"]])
        body_contact = np.array(contacts[index]["impulse_to_bodies"])
        balance = delta + fixed_impulse - fluid_contact - body_contact - dt*(current["mass"]+mass)*gravity
        linear.append(float(np.linalg.norm(balance)))

        # Gravity torque uses START positions. Body trajectories are recorded at
        # every step even when fluid frames are saved less frequently.
        body = contacts[index-1]["bodies"][1]
        weighted_center = previous["mass"]*np.array([previous["center_x"], previous["center_y"]])
        weighted_center += mass*np.array(body["position"])
        gravity_angular = dt*cross(weighted_center, gravity)
        error = (current["coupled_angular_momentum"] - previous["coupled_angular_momentum"] + fixed_angular
                 - current["contact_world_angular_impulse"] - contacts[index]["world_angular_impulse_to_bodies"]
                 - gravity_angular)
        angular.append(float(abs(error)))
    return linear, angular


def plots(run, output, config, rows, linear, angular):
    time = [row["time"] for row in rows]
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    axes[0, 0].plot(time, [r["fluid_object_inside_count"] for r in rows], color="red")
    axes[0, 0].set(title="Physical fluid centers inside object", ylabel="count")
    axes[0, 1].plot(time, [r["fluid_object_penetration_max"] for r in rows], color="red")
    axes[0, 1].set(title="Fluid-object endpoint penetration", ylabel="maximum depth [m]")
    axes[1, 0].plot(time, [r["rigid_contact_delta_ke"] for r in rows], color="red", label="object-tank")
    axes[1, 0].plot(time, [r["contact_delta_ke"] for r in rows], color="blue", label="fluid-tank")
    axes[1, 0].set(title="Separately measured contact work", ylabel="delta kinetic energy [J]")
    axes[1, 0].legend()
    axes[1, 1].semilogy(time[1:], np.maximum(linear, 1e-18), color="red", label="linear [kg m/s]")
    axes[1, 1].semilogy(time[1:], np.maximum(angular, 1e-18), color="blue", label="angular [kg m²/s]")
    axes[1, 1].set(title="External-impulse budget residuals")
    axes[1, 1].legend()
    for ax in axes.flat:
        ax.set_xlabel("Physical time [s]")
        ax.grid(alpha=0.25)
    fig.savefig(output / "contact_and_containment.png", dpi=160)
    plt.close(fig)

    # Inspect saved frames independently of the step-level C++ distance diagnostic.
    # This worst SAVED frame may differ from the run's worst timestep.
    with (run / "frames.csv").open() as stream:
        frames = list(csv.DictReader(stream))
    worst = None
    for entry in frames:
        particles = np.atleast_1d(np.genfromtxt(run / entry["file"], delimiter=",", names=True))
        points = np.column_stack((particles["x"], particles["y"]))
        obj = objects_at_frame(run, entry, config)[0]
        distance = object_distances(obj, points)
        depth = max(0.0, -float(distance.min()))
        if worst is None or depth > worst[0]:
            worst = depth, entry, points, obj, distance
    if worst is None:
        return
    depth, entry, points, obj, distance = worst
    fig, ax = plt.subplots(figsize=(9, 5), layout="constrained")
    ax.scatter(*points.T, s=6, color="#168bd2", label="fluid outside object")
    inside = distance < 0
    if inside.any():
        ax.scatter(*points[inside].T, s=18, color="red", label="inside physical object")
    ax.add_patch(Polygon(object_outline(obj), fill=False, edgecolor="darkorange", linewidth=2))
    lo, hi = config["scene"]["tank"]["min"], config["scene"]["tank"]["max"]
    ax.plot([lo[0], lo[0], hi[0], hi[0]], [hi[1], lo[1], lo[1], hi[1]], "k-")
    ax.set(aspect="equal", xlabel="x [m]", ylabel="y [m]",
           title=f"Worst saved frame | t={float(entry['time']):.3f} s | max inside depth={depth:.4g} m")
    ax.legend()
    fig.savefig(output / "worst_saved_containment.png", dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    run = args.run / "records" if (args.run / "records").is_dir() else args.run
    output = run.parent / "analysis" if run.name == "records" else run / "analysis"
    output.mkdir(parents=True, exist_ok=True)
    config = json.loads((run / "config.json").read_text())
    summary = json.loads((run / "summary.json").read_text())
    metadata = json.loads((run / "metadata.json").read_text())
    if summary["status"] == "running":
        raise ValueError("Wait for this run to finish before analysis")
    if len(config["scene"].get("objects", [])) != 1 or config["scene"]["objects"][0]["motion"] != "dynamic":
        raise ValueError("This analysis expects one dynamic circle or rectangle")

    with (run / "diagnostics.csv").open() as stream:
        rows = [{key: float(value) if value else None for key, value in row.items()}
                for row in csv.DictReader(stream)]
    pressure, contacts = json_lines(run / "pressure_reactions.jsonl"), json_lines(run / "rigid_contacts.jsonl")
    if not (len(rows) == len(pressure) == len(contacts)):
        raise ValueError("Incomplete or misaligned diagnostic records")
    for row, p, c in zip(rows, pressure, contacts):
        if row["step"] != p["step"] or row["step"] != c["step"]:
            raise ValueError("Diagnostic step indices disagree")
    linear, angular = momentum_budgets(rows, pressure, contacts, config, metadata)

    # State observations independently of the numerical solver's completion flag.
    metrics = {key: summary.get(key) for key in (
        "status", "error", "time", "steps", "density_nonconverged_steps", "divergence_nonconverged_steps",
        "rigid_contact_events", "rigid_contact_max_penetration", "rigid_contact_kinetic_change",
        "fluid_object_peak_inside_count", "fluid_object_max_penetration", "fluid_object_endpoint_entries",
        "rigid_contact_last_attempt_step_completed")}
    metrics.update(linear_budget_max_error=max(linear, default=0), angular_budget_max_error=max(angular, default=0),
                   max_solid_substeps=max(c["substeps"] for c in contacts),
                   solver_iteration_limit=config.get("rigid_contact", {}).get("max_solver_iterations"),
                   rigid_backend=metadata.get("rigid_backend"),
                   final_body=contacts[-1]["bodies"][1],
                   fluid_object_model="pressure only; no geometric fluid-object response or friction",
                   containment_scope="step endpoints; between-step enter/exit can be missed")
    # Split positional stabilization changes orbital angular momentum without a
    # physical impulse. Report that residual without a blanket conservation claim.
    metrics["linear_budget_within_tolerance"] = metrics["linear_budget_max_error"] < 1e-8
    metrics["angular_budget_interpretation"] = "includes Bullet split positional stabilization"
    (output / "contact_metrics.json").write_text(json.dumps(metrics, indent=2)+"\n")
    plots(run, output, config, rows, linear, angular)
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
