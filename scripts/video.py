"""Export recorded particle frames to an MP4 without a graphical display."""
import argparse
import bisect
import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from scene_geometry import objects_at_frame, object_outline
from matplotlib.animation import FFMpegWriter
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--fps", type=int, default=50)
    parser.add_argument("--view", choices=("all", "tank"), default="all",
                        help="all: include every saved particle; tank: fixed tank view with off-camera count")
    parser.add_argument("--speed", type=float, default=1.0,
                        help="Playback speed relative to physical time (0.25 = quarter speed)")
    args = parser.parse_args()
    if args.fps <= 0 or not math.isfinite(args.speed) or args.speed <= 0:
        parser.error("fps and speed must be positive and finite")
    if not FFMpegWriter.isAvailable():
        parser.error("FFmpeg is required on PATH")
    with (args.run / "frames.csv").open() as stream:
        frames = list(csv.DictReader(stream))
    if not frames:
        parser.error("Experiment has no recorded particle frames")
    times = [float(entry["time"]) for entry in frames]
    if any(b <= a for a, b in zip(times, times[1:])):
        parser.error("Frame timestamps must be strictly increasing")
    config = json.loads((args.run / "config.json").read_text())
    out = args.out or args.run / "particles.mp4"
    if out.exists():
        parser.error(f"Refusing to overwrite {out}")
    out.parent.mkdir(parents=True, exist_ok=True)

    # Include escaped fluid in fixed bounds so the camera never hides it or jumps.
    bounds = np.array([config["scene"]["tank"]["min"],
                       config["scene"]["tank"]["max"]], dtype=float)
    # Read every saved body pose once; include the full path in fixed camera bounds.
    frame_objects = [objects_at_frame(args.run, entry, config) for entry in frames]
    if args.view == "all":
        # The default remains an uncropped record: escaped particles and complete
        # body trajectories determine one fixed camera for the entire animation.
        for objects in frame_objects:
            for obj in objects:
                outline = object_outline(obj)
                bounds[0] = np.minimum(bounds[0], outline.min(axis=0))
                bounds[1] = np.maximum(bounds[1], outline.max(axis=0))
        for entry in frames:
            p = np.atleast_1d(np.genfromtxt(args.run / entry["file"], delimiter=",", names=True))
            xy = np.column_stack((p["x"], p["y"]))
            bounds[0] = np.minimum(bounds[0], xy.min(axis=0))
            bounds[1] = np.maximum(bounds[1], xy.max(axis=0))
    # Tank view is an explicit presentation choice, never a containment claim.
    # The frame title below reports how many particles lie outside this camera.
    margin = np.maximum(bounds[1] - bounds[0], config["sampling"]["particle_spacing"]) * 0.05
    fig, ax = plt.subplots(figsize=(12, 6), layout="constrained")
    lo, hi = config["scene"]["tank"]["min"], config["scene"]["tank"]["max"]
    ax.plot([lo[0], lo[0], hi[0], hi[0]], [hi[1], lo[1], lo[1], hi[1]], "k-", lw=2)
    body_patches = []
    for obj in frame_objects[0]:
        patch = Polygon(object_outline(obj), fill=False, edgecolor="darkorange")
        ax.add_patch(patch)
        body_patches.append(patch)
    ax.set(xlim=(bounds[0, 0]-margin[0], bounds[1, 0]+margin[0]),
           ylim=(bounds[0, 1]-margin[1], bounds[1, 1]+margin[1]),
           aspect="equal", xlabel="x [m]", ylabel="y [m]")
    points = ax.scatter([], [], s=4, color="#168bd2", linewidths=0)
    title = ax.set_title("")
    writer = FFMpegWriter(fps=args.fps, codec="libx264",
                         extra_args=["-pix_fmt", "yuv420p", "-crf", "18"])
    duration = times[-1] - times[0]
    count = math.ceil(duration / args.speed * args.fps) + 1
    cached_index = None
    run_name = args.run.parent.name if args.run.name == "records" else args.run.name
    with writer.saving(fig, str(out), dpi=120):
        for n in range(count):
            target = min(times[0] + n * args.speed / args.fps, times[-1])
            # Hold the latest saved state: preserve recorded motion without interpolation.
            index = max(0, bisect.bisect_right(times, target) - 1)
            if index != cached_index:
                p = np.atleast_1d(np.genfromtxt(args.run / frames[index]["file"], delimiter=",", names=True))
                xy = np.column_stack((p["x"], p["y"]))
                points.set_offsets(xy)
                # Saved body poses advance at the same frame timestamp as the fluid.
                for patch, obj in zip(body_patches, frame_objects[index]):
                    patch.set_xy(object_outline(obj))
                label = f"{run_name} | t = {times[index]:.3f} s | {args.speed:g}x speed"
                if args.view == "tank":
                    outside = np.any((xy < bounds[0]-margin) | (xy > bounds[1]+margin), axis=1)
                    label += f" | tank view; off-camera fluid particles: {int(outside.sum())}"
                title.set_text(label)
                cached_index = index
            writer.grab_frame()
    plt.close(fig)
    print(out)


if __name__ == "__main__":
    main()
