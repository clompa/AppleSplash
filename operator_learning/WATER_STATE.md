# Start a new experiment from prepared water

The simulator can now **save physical water and load it as a new initial condition**. It does not restore a running solver or Bullet world. The feature works in 2D and 3D and uses the existing simulation/recording/managed-run architecture.

## The two configuration switches

For a water-only preparation run, set:

```json
"output": {
  "frame_interval": 0.02,
  "write_frames": true,
  "save_water_state": true
}
```

Keep `scene.objects` empty. After successful completion with no removed particles, the recorder writes `records/water_state.json`. A failed run does not export a reusable state. The state includes version, dimension, compatibility settings, source time and ordered particle IDs/positions/velocities. It keeps small residual velocities instead of forcing them to zero. Saving does **not** certify that the water is at rest.

For a new experiment, set:

```json
"scene": {
  "water_state": "../../../outputs/prepare_water_train/records/water_state.json"
}
```

This is an excerpt: keep the tank/fluid block and other scene properties, and configure the new sphere normally. Paths are relative to the **config file**, not the terminal's working directory. Set `output.save_water_state` false or omit it in sphere runs.

## Minimal workflow

Run from this worktree's repository root. Build with `scripts/build.sh` using the dependencies described in the [repository README](../README.md).

```bash
# 1. Make a water-only config for the current main-resolution pool.
python3 operator_learning/water_initialization.py prepare \
  --resolution train --duration 2 \
  --output operator_learning/generated/my_water/prepare_water.json

# 2. Simulate it using the unchanged batch launcher.
/usr/bin/bash scripts/local_batch.sh --no-build \
  operator_learning/generated/my_water/prepare_water.json

# 3. Inspect water motion/pressure diagnostics before accepting the state.
# State path: outputs/prepare_water/records/water_state.json

# 4. Copy an existing sphere-drop config and attach that state.
python3 operator_learning/water_initialization.py attach \
  --config operator_learning/experiments/sphere_drop_minimal_v2/gaot_min4s_v2_calibration_000_train.json \
  --water-state outputs/prepare_water/records/water_state.json \
  --output operator_learning/generated/my_water/drop_from_water.json

# 5. Release the sphere from the prepared water.
/usr/bin/bash scripts/local_batch.sh --no-build \
  operator_learning/generated/my_water/drop_from_water.json
```

Choose fresh config/run names when repeating; generators and runs refuse overwrites. The helper only edits JSON: it does not implement or duplicate fluid physics. `prepare` uses the current learning pool geometry; for another tank, edit an ordinary water-only experiment config and use the same output switch.

## What happens on load

1. Validate state version/dimension, vector sizes, finite values, complete ordered IDs and particle count.
2. Require matching tank, nominal fluid block, spacing, rest density, 2D slice depth, support radius, tank boundary spacing/offset, gravity and XSPH epsilon.
3. Load positions and velocities instead of sampling the regular lattice. `scene.initial_velocity` is superseded by the loaded velocities.
4. Reject water outside the tank or overlapping the new object's physical surface/half-cell clearance. Never silently move or remove water to make an object fit.
5. Rebuild neighbors, density and projection factors. Clear pressure guesses and tank contact history. The new run starts with time/step/outflow counters at zero, and bodies come from the new config.

Duration and output cadence may change. Projection controls and integration timestep can also change because this is physical initial data, not an exact numerical checkpoint; changing timestep with fixed per-step XSPH epsilon changes damping and needs a separate numerical study. For the ML campaign, keep those settings fixed.

Version 1 requires the full original water count, without deletion or missing IDs. Generate a separate prepared state for each coarse/main/fine discretization. The loader catches incompatible spacing/count rather than interpolating particles.

The managed launcher freezes the input water file before detaching and records its SHA-256 in `provenance.json`. The recorder also places `initial_water_state.json` beside its relative-path `config.json`, so moving the complete recording or removing the original preparation file does not break reruns.

## Reading the implementation

- `src/water_state.h`: the two public functions and the state contract.
- `src/water_state.cpp`: small JSON/vector helpers, explicit compatibility settings, read/validate and write functions.
- `src/config.h` / `src/config.cpp`: the optional input path and output switch.
- `src/simulation.cpp`: one initialization branch; ordinary sampling is unchanged when no state is supplied.
- `src/output.cpp`: freeze the input and export the final state only on success.
- `scripts/experiment.py` / `scripts/provenance.py`: preserve the input for managed experiments.
- `tests/water_state.cpp`: round trips, clock/history reset behavior, incompatibility, new sphere and recording portability.
- `tests/water_state_workflow.py`: real CLI/managed-run freezing, hashing and rerun after the original state is moved.

## Settling is a measured property, not a file format

A finite preparation time is a first trial. Check kinetic energy and velocity over a sustained final window, along with compression/divergence and particle containment. Low average energy can coexist with a few moving surface particles. Do not normalize by initial kinetic energy (it is zero), and do not accept a single low-energy frame at an oscillation turning point.

Use one accepted preparation per resolution across all randomized releases. For
GAOT, reference coordinates are the loaded initial positions and target time starts
at sphere release. Freeze the selected water state before generating a campaign;
keep the preparation transient separate from the recorded drops.
