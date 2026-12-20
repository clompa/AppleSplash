# GAOT water–sphere surrogate

This module learns joint water and rigid-sphere states from the repository's 3D
DFSPH simulator with Akinci coupling and Bullet rigid-body dynamics. It uses the
[official GAOT implementation](https://github.com/camlab-ethz/GAOT), pinned to
`549c5a5f7113e23ba5e91469f2f8bbb1567fae46`, with an adapter for moving SPH particles.
The upstream encoder, transformer and decoder are unmodified.

The model predicts water displacement/velocity and sphere position, velocity,
orientation and angular velocity. During autonomous rollout it feeds its own
predictions back; Bullet is used by the teacher simulator, not learned inference.
This is an experimental surrogate; the implementation does not enforce
incompressibility, contact or momentum conservation.

## Code overview

| Files | Purpose |
|---|---|
| `generate_dataset.py`, `prepare_minimal_suite.py`, `water_initialization.py` | Generate scenes and prepare reusable water inputs |
| `training_batch.py`, `local_batch.sh`, `audit_run.py` | Launch and audit teacher simulations |
| `export_dataset.py`, `data.py` | Export recordings, load trajectories and sample temporal pairs |
| `official.py`, `geometry.py`, `model.py` | Import GAOT, construct neighborhoods and predict joint states |
| `train.py`, `full_training.sh`, `long_fit.sh` | Full-data training and calibration fitting |
| `evaluate.py`, `compare_schedules.py`, `physics.py` | Prediction errors, autonomous rollouts and physical diagnostics |
| `predict.py` | Predict a new release from prepared water and initial sphere position |
| `plot_training.py`, `plot_prediction.py`, `render_rollout.py` | Learning curves, snapshots and animations |

## Setup

Run commands from the repository root. Build the simulator using the
[main build instructions](../README.md). The headless build needs Eigen, OpenSSL
and double-precision Bullet; `-DBULLET_SOURCE_ROOT` can select a Bullet 3.24 checkout.
An optional ignored `build/deps/local-dependencies.cmake` supplies local CMake paths.

For ML, install Python 3.12 and `uv`, then bootstrap the isolated environment:

```bash
./operator_learning/bootstrap_gaot.sh
PY=operator_learning/.venv/bin/python
```

The bootstrap checks the upstream revision and installs `requirements.lock.txt`,
including PyTorch and its matching `torch_scatter` wheel. Plotting uses the existing
project analysis environment through `uv run --frozen python`.

## Dataset

The default campaign is `experiments/sphere_drop_minimal_v2/`:

- 12 training, 3 validation, 3 test and 2 separate calibration releases.
- 10,976 water particles, a fixed tank and sphere; random release x/z and height.
- Four-second trajectories, fixed solver step 0.000625 s, saved every 0.02 s.
- One shared prepared-water state, preserving its positions and residual velocities.
- The deletion box remains a safety cutoff; accepted learning trajectories require
  zero removals and complete persistent particle IDs.

Whole releases belong to one split. The older `sphere_drop_v1/` campaign and pilot
utilities are retained as historical configurations; the default launcher uses
only the four-second campaign unless another suite is explicitly selected.

**Data is external to Git.** To reproduce the frozen campaign, supply its exact
`experiments/sphere_drop_minimal_v2/water_states/train.json` and `train.sha256`.
The water checksum must match `manifest.json`. Raw managed recordings live in
`outputs/`; exported arrays live in `operator_learning/datasets/minimal_v2/`.
A source checkout alone does not include these files or trained checkpoints.

For a new campaign, create and inspect water using [WATER_STATE.md](WATER_STATE.md),
then generate a new suite without overwriting the frozen one:

```bash
python3 operator_learning/prepare_minimal_suite.py \
  --train-water outputs/prepare_water/records/water_state.json \
  --destination operator_learning/generated/my_suite
```

A newly prepared state defines a new initial condition; it need not have the same
bytes as the existing campaign. Manifests freeze source/config/water provenance.
Their status fields describe campaign creation, rather than live job status.

```bash
# Check the default campaign inputs without running a simulation.
./operator_learning/local_batch.sh --dry-run
# Run calibration, then the training/validation/test dataset queue.
./operator_learning/local_batch.sh --stage calibration
./operator_learning/local_batch.sh --stage dataset
# For a newly generated suite, add --suite operator_learning/generated/my_suite.
```

Completed matching simulations are audited and skipped. Existing partial or failed
runs are preserved for inspection. Use fresh names for new experiments.

## Export and train

```bash
"$PY" operator_learning/export_dataset.py --split all --completed-only
./operator_learning/full_training.sh my_full_run
```

Exports store initial coordinates `[N,3]`, water displacement/velocity `[T,N,6]`,
sphere state `[T,13]`, actual timestamps and provenance. Sphere quaternions use
wxyz order. Initial coordinates and velocities come from the loaded water state.

Full training uses all twelve complete training trajectories and fits normalization
on training only. Three held-out validation releases select checkpoints. Forward
source/target pairs are sampled with different lead times and balanced source phases;
all-to-all pairing is sampled on demand, without expanding pairs on disk.

`full_training.sh` uses `configs/gaot_full_long_v2.json`, fresh weights, a ten-hour
wall limit and an explicit update budget. `long_fit.sh NAME` instead fits the first
0.5 s of one calibration release with fixed 0.02 s leads. Calibration weights and
normalization are kept separate from full-data training. Other configurations
include reference/current coordinates, optional node embedding, secant stepping
and an optional additional pointwise water head; these are explicit variants.

Logs and artifacts are written under `checkpoints/NAME/`:

- `history.jsonl` and `progress.json`: errors, learning rate and elapsed time.
- `baseline.json`: persistence control (the current state remains unchanged).
- `best.pt`: lowest joint validation loss; `best_water.pt`: best worst relative
  water position/velocity error; `last.pt`: latest resumable state.
- `best_rollout.pt`: lowest joint position score across complete validation rollouts,
  when such a checkpoint exists. Physical validity still needs inspection.
- Frozen configuration, normalization, source, pair lists and periodic snapshots.

The full configuration measures matched training/validation pair patterns every
1,000 updates and autonomous validation every 10,000. In JSON, `validation` means
held-out errors for full training, but training-fit errors for calibration modes.
`--resume` preserves the original optimizer, RNG and total-step schedule;
`--initialize-from` starts a new compatible optimization phase. Use a new run name.

## Evaluate and predict

```bash
"$PY" operator_learning/evaluate.py \
  operator_learning/checkpoints/my_full_run/best_water.pt \
  --split validation --mode rollout --lead-steps 2 --physics --save-predictions \
  --report operator_learning/reports/my_validation.json

"$PY" operator_learning/predict.py \
  operator_learning/checkpoints/my_full_run/best_water.pt \
  --x .16 --z .16 --gap .06 --duration 4 --lead .04 \
  --output operator_learning/reports/my_new_drop.npz
```

`rollout` feeds predictions back, `direct` predicts from the initial state, and
`teacher-forced` uses true source states as a diagnostic. `compare_schedules.py`
compares schedules on common timestamps. Choose settings on validation before
using the test set. Debug checkpoints are restricted to calibration evaluation.

Physical diagnostics include energy, tank outflow, convex-mesh intrusion and coarse
mass/momentum grids. Numerical completion alone does not certify physical accuracy.
Invalid states preserve the valid prefix and failure reason without teacher resets.
The new-release CLI uses the pinned initial water and release position, without
loading future teacher frames.

```bash
uv run --frozen python operator_learning/plot_training.py \
  operator_learning/checkpoints/my_full_run \
  --output operator_learning/reports/my_training.png
```

`plot_prediction.py` accepts an evaluation NPZ and its matching exported teacher
case. `render_rollout.py` is a presentation helper requiring `prediction.npz`, a
single-case `evaluation.json` and `checkpoint_metadata.json` in one directory;
its current caption/playback defaults target validation drop 000 at 0.04 s cadence.

Generated recordings, arrays, weights, upstream checkout, environments and reports
are ignored by Git. The code checks include simulator CTests and the two Python suites:

```bash
python3 -m unittest discover -s operator_learning -p 'test_*.py'
PYTHONPATH=operator_learning "$PY" -m unittest discover -s operator_learning/tests
```
