# Frozen AppleSplash experiment: two eight-second runs

Two eight-second apple-drop configurations share the same physical scene and
rendering settings at different particle resolutions.

| Config | Fluid spacing | Fluid particles | Kernel support |
| --- | ---: | ---: | ---: |
| `as_final_01_standard.json` | 10 mm | 25,600 | 20 mm |
| `as_final_02_fine.json` | 6.6667 mm | 86,400 | 13.3333 mm |

The fine run is approximately the requested 80k particles. Exact 60 x 30 x 48
cells avoid changing the physical fill volume between resolutions. The standard
run has 40 x 20 x 32 cells. Both contain **25.6 litres** initially.

## Shared experiment

- **8 seconds**, with saved states every 0.01 s; final video 30 FPS (~240 images).
- Tank inside dimensions **40 x 32 x 36 cm** (width x depth x height).
- Water depth **20 cm**, up from the approved pilot's 16 cm. Width/depth stay fixed.
- Apple COM starts at `[0.2, 0.4396104950620582, 0.16]` m. Its bottom starts
  20 cm above the water and 4 cm above the tank rim, as in the approved drop.
- Deeper water gives roughly 4 cm more room beneath the previous trajectory.
  It is not a guarantee of minimum clearance; inspect the standard run's body
  poses before committing to final rendering.
- Apple density 900 kg/m3; water 1000 kg/m3. Same physical apple, inertia,
  orientation, zero starting velocities and prepared boundary samples.
- Apple sampling stays at 5 mm, inset 2 mm; **no resampling** between runs.
- Tank boundary spacing follows fluid spacing, offset ratio 0.6.
- Physical tank wall thickness is explicitly **10 mm in both runs**; leaving
  the old automatic value would change wall/glass thickness with resolution.
- DFSPH, divergence correction, density warm-start scale 1, divergence scale 0.5,
  XSPH 0.05, adaptive timestep, **4 ms cap**, original tolerances/iteration limits.

One local startup step passed for each resolution (particle counts and pressure
convergence checked). These are not eight-second stability or clearance tests.
Diagnostics: `outputs/applesplash_final_preflight/`.

## Frozen appearance

`rendering/presets/applesplash_final.json` records the selected settings and exact
input hashes. `rendering/final_look.py` refuses drift before Euler preparation
and rendering. The receipt fixes:

- Dark studio, full glass tank, charcoal base and existing light/camera logic.
- Water IOR **1.333**, threshold **0.60**, 10 mesh-smoothing iterations.
- Reconstruction lengths adapt automatically to each recording's particle scale.
- Optional local contact fit: **0.1 mm visual overlap**, full fit within 3 mm,
  fade to zero at 5 mm. Preserve natural highlights and larger wakes.
- Slightly redder apple multiplier **[1.0, 0.76, 0.76]**, previously [1.0, 0.8, 0.8].
  UVs, original textures, normal map and roughness are unchanged.
- **960 x 540, 64 Cycles samples, 30 FPS**. CPU rendering on Euler.

Camera framing adapts to the new tank dimensions; the light/camera implementation
and materials are frozen, rather than hard-coding the old tank's camera position.
The contact profile remains apple-scale across both resolutions. This visual fit
does not change the simulation or represent physical air.

Stage the prepared source snapshot, runtime apple assets and original apple
appearance files on Euler. Use the existing isolated rendering environment with
the `rendering` and `mesh-sampling` extras, Blender 4.5.17 and FFmpeg/package fallback.
No installation or download runs inside the prepared jobs.

## 1. Prepare and smoke-test on Euler

Set these paths to the actual prepared checkout, tested build and environment:

```bash
repo=/cluster/home/clompa/apple_splash
final_batch="$repo/batches/applesplash_final_8s"
final_outputs=/cluster/scratch/clompa/apple_splash/applesplash_final_8s
render_python="$repo/.venv-rendering/bin/python"
blender_exe="$repo/.cache/blender/blender-4.5.17-linux-x64/blender"
tested_build="$repo/batches/fp2_4ms_20261214/build"
tested_provenance=/cluster/scratch/clompa/apple_splash/fp2_4ms_20261214/fp2_4ms_01_hydro_div_on/provenance.json

mkdir -p "$final_batch/slurm"
sbatch --output="$final_batch/slurm/prepare-%j.log" \
  scripts/hpc/euler_applesplash_prepare.sbatch \
  "$repo" "$tested_build" "$final_batch" "$tested_provenance" "$render_python"
```

This reuses and verifies a previously tested OpenMP executable and its compiled
source hashes. It verifies the frozen appearance, runs both one-step startups,
then **0.6 s at both resolutions**, including entry/submersion. Only test copies
are shortened and have frame recording disabled. The success receipt is withheld
until all checks pass; original production configs keep eight seconds.

## 2. Run both full simulations

After the preparation job succeeds:

```bash
python3 scripts/hpc/submit_euler_physics.py "$final_batch" "$final_outputs" \
  --archive-root "${final_outputs}_archives"
```

This reuses the existing two-job launcher, frozen configs/executable, checksums
and result archives. It submits **physics only**. Each job requests eight CPUs
and up to two hours under the existing Euler settings. Paths in this document
are examples to resolve on Euler, not evidence of an actual remote submission.

## 3. Prepare meshes after the simulations finish

Run the following stages once per ID, using a new render root each time:

```bash
case_id=as_final_01_standard  # then as_final_02_fine
case_render="${final_outputs}_render/$case_id"
mesh_job=$(sbatch --parsable --output="$final_batch/slurm/$case_id-meshes-%j.log" \
  scripts/hpc/euler_applesplash_meshes.sbatch \
  "$repo" "$final_outputs/$case_id/records" "$case_render" "$render_python")
mesh_job="${mesh_job%%;*}"
```

Each mesh job reconstructs actual saved states, derives lengths from that run,
then creates the separate contact-fitted sequence. `raw_meshes/` and `meshes/`
preserve originals, adjusted meshes, recorded poses, textures and manifests.
Large recordings and mesh caches stay on scratch; existing archive/retrieval
practices still apply. Both render stages verify the frozen look again.

## 4. Render four independent frame ranges, then merge

```bash
render_job=$(sbatch --parsable --dependency="afterok:$mesh_job" \
  --output="$final_batch/slurm/$case_id-render-%A_%a.log" \
  scripts/hpc/euler_applesplash_render.sbatch \
  "$repo" "$case_render/meshes" "$case_render" "$render_python" "$blender_exe")
render_job="${render_job%%;*}"
sbatch --dependency="afterok:$render_job" \
  --output="$final_batch/slurm/$case_id-merge-%j.log" \
  scripts/hpc/euler_applesplash_merge.sbatch "$repo" "$case_render" "$render_python"
```

The array divides the actual movie schedule into four contiguous ranges, roughly
60 frames per task for eight seconds. Every task has identical scene/appearance
inputs. The existing merger checks hashes, settings, complete nonoverlapping
coverage and encoded duration. Final video: `$case_render/merged/video.mp4`.
Repeat steps 3-4 for the fine case. This does not submit either stage until the
commands are explicitly run on Euler.
