# Working configs (XSPH development)

Copies of existing scenes. The only possible change from each source is the
DFSPH tolerances:

| File | Copied from | Scene | Tolerances (density / divergence) |
|---|---|---|---|
| `01_hydrostatic.json` | `reference_cases/hydrostatic.json` | water at rest, 5 s | **1e-4 / 1e-3** (loosened) |
| `02_dam_break.json` | `reference_cases/dam_break.json` | dam break, no object, 3 s | **1e-4 / 1e-3** (loosened) |
| `03_dam_break_fixed_circle.json` | `reference_cases/dam_break_fixed_circle.json` | dam break hitting a static circle, 3 s | **1e-4 / 1e-3** (loosened) |
| `04_circle_float.json` | `29nov_milestone/04_hydrostatic_circle_float.json` | circle (900 kg/m³) dropped into still water, 6 s | 1e-5 / 1e-5 (original) |
| `05_circle_sink.json` | `29nov_milestone/05_hydrostatic_circle_sink.json` | circle (1200 kg/m³) dropped into still water, 6 s | 1e-5 / 1e-5 (original) |
| `06_dam_break_circle.json` | `reference_cases/bullet_presentation/dam_break_bullet_circle.json` | dam break pushing a dynamic circle, 3 s | 1e-5 / 1e-5 (original) |

## Why the dynamic-body scenes keep the strict tolerances

Loosening the divergence tolerance from 1e-5 to 1e-3 cuts the divergence solve from
~226 to 1 iteration per step (about 3x faster overall). Fluid-only and static-object
scenes behaved well. With a dynamic body it failed:

- `06` with 1e-4 / 1e-3 **blew up at t = 0.696 s**. The dam-break wave pushes the
  circle into the right wall at ~2.9 m/s. The loosely solved water between circle and
  wall barely resists, Bullet drives the circle into the wall, and the trapped fluid is
  crushed: 14 particles inside the circle, 102% compression, then timestep collapse.
- With the original 1e-5 / 1e-5 the water cushion slows the circle gradually
  (body kinetic energy 53 J → 15 J) and the run passes cleanly (0.49% peak
  compression, no particles inside the circle).
- A compromise of 1e-4 / 1e-4 survived to 0.8 s but was marginal: 2.4% peak
  compression, 3 particles inside the circle, timestep dipping to 3.6e-5 s. It was
  1.7x faster than the original.

The failed loose-tolerance recordings are kept in `outputs/xsph_failed_loose_tol/`
(local only, ignored by Git).

## Usage

```bash
# Live (not recorded): starts paused; set "Steps per refresh" low
./scripts/view_live.sh --no-build experiments/xsph/02_dam_break.json
# Record, then replay
./scripts/run_experiment.sh --no-build experiments/xsph/02_dam_break.json outputs/xsph_02_run1
./scripts/view_experiment.sh --no-build outputs/xsph_02_run1
```

Compare XSPH runs against recordings of these same files, not against results
recorded with different tolerances.

## XSPH epsilon sweep: results

The `*_eps<ε>.json` files are copies of the base configs above. The only change is
`fluid.xsph_epsilon`. "ε = 0" is the base config, i.e. XSPH off.

Setup:
- Recorded with the serial build (`build/`, OpenMP off) at `cbb469e`.
- Re-checked at `3aadc05`: 01 and 02 at ε = 0.05 reproduce bitwise
  (every `summary.json` key and every `diagnostics.csv` cell, except wall-clock time).
- With ε = 0, the XSPH code reproduces the pre-XSPH recordings of 01, 02, 03 and 06 bitwise.

| scene | ε | energy change | peak compression | mean density iterations | final divergence rms [1/s] |
|---|---|---|---|---|---|
| 01 hydrostatic, 5 s | 0 | −2.37 % | 0.14 % | 7.20 | 0.011 |
| | 0.05 | −2.43 % | 0.14 % | 7.38 | 0.001 |
| 02 dam break, 3 s | 0 | −65.96 % | 2.43 % | 8.51 | 1.098 |
| | 0.01 | −67.53 % | 2.45 % | 9.53 | 0.568 |
| | 0.05 | −67.91 % | 2.77 % | 10.40 | 0.402 |
| | 0.1 | −68.84 % | 2.69 % | 11.20 | 0.273 |
| 03 dam break + fixed circle, 3 s | 0 | −71.11 % | 2.72 % | 7.75 | 0.542 |
| | 0.05 | −72.69 % | 2.82 % | 9.41 | 0.146 |
| 06 dam break + dynamic circle, 3 s | 0 | −56.10 % | 0.63 % | 12.32 | 0.562 |
| | 0.05 | blow-up at t = 0.6934 s (see below) | | | |

Findings:
- **Energy:** XSPH adds only 1.5–3 percentage points of energy loss. The ~66 % loss in the
  dam break is already there without XSPH (see the main README on energy loss).
- **Smoothness:** the final velocity divergence is 2–4× lower in the dam breaks, and 10×
  lower in the hydrostatic tank, where the leftover motion of the resting water almost disappears.
- **Leaks into the circle:** fewer fluid particles enter the fixed circle in 03
  (82 → 48 entries over the run).
- **Cost:** mean density iterations rise by 10–30 % with ε. The cause is still open.
- **Compression:** peak compression rises slightly and is not monotonic in ε.

### 06 with ε = 0.05: blow-up through a Bullet contact (open)

What happened:
- At t = 0.6934 s the wave had pushed the circle against the right wall with a
  geometric overlap of 0.33 mm.
- Bullet reported 12.5 cm of penetration for that overlap.
- Its split-impulse position correction then moved the circle 2.5 cm into the water
  in one step. About 33 fluid particles ended up behind the circle's boundary-sample
  ring, compression reached 94 %, and the run diverged.

Why XSPH is probably not the cause:
- The fluid was healthy just before (0.02 % compression).
- The ε = 0 run touched the same wall about 1900 times with at most 0.34 mm penetration.

Working hypothesis (not proven yet): a pre-existing robustness problem in the 2D Bullet
narrow phase (flat `btCylinderShapeZ` inside `btConvex2dShape` with the Minkowski
penetration-depth solver). XSPH changed the trajectory just enough to hit it.

The ε config for 06 is kept out of the repository until this is resolved. To reproduce,
add `"xsph_epsilon": 0.05` to the `fluid` section of `06_dam_break_circle.json`.

### Not run yet
- 04 (float) and 05 (sink) with ε = 0.05. Each takes about 2 h serially.
- 06 with ε = 0.01 and 0.1, after the contact problem is fixed.
