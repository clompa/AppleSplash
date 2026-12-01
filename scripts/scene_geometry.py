"""Physical outlines and saved poses shared by plots and video export."""
import json
from pathlib import Path
import numpy as np


def objects_at_frame(run, entry, config):
    """Read actual recorded motion; historical static scenes need no pose file."""
    objects = config["scene"].get("objects", [])
    fluid = Path(run) / entry["file"]
    path = fluid.with_name(fluid.stem + "_bodies.json")
    if not path.exists():
        if any(obj.get("motion", "static") != "static" for obj in objects):
            raise ValueError("Moving-body replay requires recorded body poses")
        return objects
    saved = json.loads(path.read_text())
    if abs(saved["time"] - float(entry["time"])) > 1e-12:
        raise ValueError("Body/fluid frame timestamps disagree")

    # Tank is body 0; retain physical definitions and replace only frame state.
    bodies = saved["bodies"]
    if len(bodies) != len(objects) + 1:
        raise ValueError("Recorded body count disagrees with scene")
    result = []
    for index, obj in enumerate(objects, start=1):
        pose = bodies[index]
        if pose["body_index"] != index or pose["id"] != obj["id"]:
            raise ValueError("Recorded body ID disagrees with scene")
        result.append(dict(obj, position=pose["position"], angle=pose["angle"]))
    return result


def object_outline(obj):
    """World-space PHYSICAL perimeter; no inset boundary-sampling parameters."""
    if obj["shape"] == "circle":
        angle = np.arange(128) * (2 * np.pi / 128)
        local = obj["radius"] * np.column_stack((np.cos(angle), np.sin(angle)))
    else:
        local = 0.5 * np.array(obj["size"]) * np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]])
    angle = obj.get("angle", 0.0)
    rotation = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    return local @ rotation.T + np.array(obj["position"])


def object_distances(obj, points):
    """Signed physical distance for fluid-center containment diagnostics."""
    relative = np.asarray(points) - np.array(obj["position"])
    if obj["shape"] == "circle":
        return np.linalg.norm(relative, axis=1) - obj["radius"]
    angle = obj.get("angle", 0.0)
    rotation = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    local = relative @ rotation
    q = np.abs(local) - 0.5*np.array(obj["size"])
    return np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(q.max(axis=1), 0)
