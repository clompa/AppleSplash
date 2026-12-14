# AppleSplash final shot: apple falling into water

## V2 warm-start rerun

03_drop_roomy_warm_v2_pilot.json copies the roomy pilot and explicitly sets
density_warm_start_scale=1.0 and divergence_warm_start_scale=0.5, as in
final_presentation_v2/fp2_08_apple_splash_div_on.json. Geometry, fluid resolution,
1.2-second duration, frame cadence and 4 ms cap stay unchanged. The v2 suite README
discusses 8 ms generally, but this rerun deliberately keeps the original pilot cap
to avoid combining a weight change with a timestep change.

The first run ID applesplash_roomy_warm_v2_pilot failed at configuration parsing:
the old build did not recognize these new keys. Its artifacts are retained.
Current source was built separately in build-applesplash-warm; all 21 CTest checks
passed. The corrected active run is applesplash_roomy_warm_v2_pilot_r02:

```bash
.venv/bin/python scripts/experiment.py status applesplash_roomy_warm_v2_pilot_r02
```

The executable is newer than the original pilot, so old-versus-new wall times
are not a controlled warm-start performance benchmark. No solver source was
modified for this rerun. Band/cavity diagnostics from the original pilot are in
outputs/apple_band_diagnosis/ (cross-sections, measured distances, matched optical
renders and interpretation).

Two short pilot definitions explore a roomier container than the existing
24 x 24 cm apple drop. Both release the same physical apple from rest, upright,
fully above the open rim. Solver, density, XSPH, contact and boundary settings
are inherited unchanged from final_presentation/08_fp_apple_drop.json.

| Setting | Roomy pilot | Wide pilot |
| --- | --- | --- |
| Interior width x depth | 40 x 32 cm | 48 x 36 cm |
| Rim height | 32 cm | 32 cm |
| Water depth | 16 cm | 16 cm |
| Apple bottom at release | 36 cm above floor | 36 cm above floor |
| Gap above water | 20 cm | 20 cm |
| Apple COM at release | (20, 39.961, 16) cm | (24, 39.961, 18) cm |
| Fluid spacing | 10 mm | 10 mm |
| Initial fluid count | 20480 | 27648 |
| Pilot duration / frame interval | 1.2 s / 0.01 s | 1.2 s / 0.01 s |

The apple's lower COM-local bound is -0.039610495062058194 m, so its release COM
height is computed as 0.36 minus that bound. Its entire physical mesh begins above
the 0.32 m rim. Ideal free-fall first contact with a flat 0.16 m water surface is
about 0.202 s after release, at about 1.98 m/s; actual fluid contact is diffuse.
The apple remains at density 900 kg/m³, with 679 prepared samples, 5 mm boundary
sample spacing and 2 mm inset. Tank boundary spacing is 10 mm, tank inset 6 mm,
and resolved physical wall thickness 10 mm. Those representations stay distinct.

Run one pilot at a time using the reproducible managed workflow:

```bash
.venv/bin/python scripts/experiment.py start applesplash_roomy_pilot --config experiments/applesplash/01_drop_roomy_pilot.json --no-build --build-dir build
.venv/bin/python scripts/experiment.py status applesplash_roomy_pilot
```

The roomy pilot has been launched under outputs/applesplash_roomy_pilot/. It is
detached and retains its executable/source/config snapshot. Do not reuse an
existing run ID. To compare the larger tank:

```bash
.venv/bin/python scripts/experiment.py start applesplash_wide_pilot --config experiments/applesplash/02_drop_wide_pilot.json --no-build --build-dir build
```

Review initial dryness/clearance, water entry, visible splash shape, floor contact,
spillage, motion after impact and numerical diagnostics. A wider tank allows a
clearer radial wave around the apple; its higher particle count costs more.
This first comparison changes container footprint only; release gap, water depth,
density and numerical settings remain identical between pilots.

Choose the footprint from pilot snapshots before committing to a final run.
Then extend the selected scene to roughly 5–6 physical seconds to capture the
fall, impact and subsequent motion. Record at 100 Hz for editing slow motion.
Test finer fluid resolution separately if the splash needs more detail; 5 mm
spacing would require eight times as many fluid particles in the same volume.
Final camera framing and playback speed are rendering choices. No final movie is
started by these pilot commands.
