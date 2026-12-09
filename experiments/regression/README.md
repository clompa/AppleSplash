# Regression cases

These cases are **not physics experiments**. They are small, short runs of the 2D solver,
used only to check that a code change leaves the results unchanged. The question is
"same or not?", never "is this physically right?".

Use: a refactor that should not change any arithmetic, e.g. making the solver generic in
the dimension (`Simulation<2>` / `Simulation<3>`), must reproduce every recorded number
of every case **bitwise**.

```bash
./scripts/run_regression.sh reference    # once, with the trusted code: outputs/regression/reference/
./scripts/run_regression.sh step1a       # after a change: run all cases, compare with the reference
python3 scripts/compare_runs.py RUN_A RUN_B          # compare any two runs of the same config
python3 scripts/compare_runs.py --rtol 1e-9 A B      # tolerance instead of bitwise
```

- All 11 cases take about 16 s in total (4 in parallel).
- Use the **same build folder** for the reference and the checks (default `build/`,
  serial). Compiler flags and OpenMP can change roundoff.
- A deliberate change of results (e.g. a new neighbour order) is checked with a
  tolerance. After that, record a new reference and note it in the project guide's
  change log.

## What is compared
Every `.csv`, `.json` and `.jsonl` file the simulator writes:
- `summary.json`
- `diagnostics.csv` (one row per step)
- all particle frames
- `pressure_reactions.jsonl`, `rigid_contacts.jsonl`
- body poses

Skipped: wall-clock timings and the git commit. `config.json` and `metadata.json` are
reported as notes but don't fail the check: they describe the run, and a new config key
such as `dimension` would change them on purpose.

## Cases and the code paths they cover

Spacing is 0.02 m (except 01: 0.025 m) and duration ≤ 0.5 s. Sources are in
`reference_cases/`; only spacing (with support radius and sample spacing scaled to
match), tank size and duration were changed. 08–11 are copied unchanged from
`reference_cases/contact_validation/`.

| case | source | covers |
|---|---|---|
| 01_hydrostatic | `hydrostatic.json` | fluid only, fixed dt, resting water |
| 02_dam_break | `dam_break.json`, tank 1.2 × 1.0 | splashing, tank velocity clamp (~8000 activations) |
| 03_dam_break_xsph | 02 + `xsph_epsilon` 0.05 | XSPH |
| 04_dam_break_no_divergence | 02 + `divergence_correction` false | density-only branch of `step()` |
| 05_fixed_circle | `dam_break_fixed_circle.json` | static object sampling, adaptive dt shrinking |
| 06_kinematic_circle | `kinematic_circle.json` | prescribed translation |
| 07_kinematic_rectangle | `kinematic_rectangle.json` | prescribed rotation, rectangle sampling |
| 08_dynamic_circle | `pressure_only_circle.json` | two-way coupling, dynamic circle, Bullet |
| 09_dynamic_rectangle | `pressure_only_rectangle.json` | two-way coupling, dynamic rectangle |
| 10_rigid_drop_circle | `rigid_drop_circle.json` | Bullet circle–floor contact (~250 events) |
| 11_rigid_drop_rectangle | `rigid_drop_rectangle.json` | Bullet rectangle–floor contact (~400 events) |
