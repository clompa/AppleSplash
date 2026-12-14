# Offline water reconstruction and rendering

The current checkpoint is a native 3D Blender still, following water reconstruction
and Polyscope inspection.
The completed fixed-sphere recording is outputs/fixed_sphere_long/, directly at
the run root rather than in a records/ subdirectory. It contains 301 saved fluid
frames from 0 to 3 seconds, 6664 particles, the physical sphere asset and per-frame
body poses. The original extruded-2D workflow remains supported.

## Environment

Use a separate environment while simulation work continues in parallel:

```bash
cd /home/clompa/spaces/AppleSplash/AppleSplash_3d
UV_PROJECT_ENVIRONMENT=.venv-rendering uv sync --locked --extra rendering --extra mesh-sampling
```

The reconstruction executable is the pinned pysplashsurf 0.14.1.0 package,
reporting Splashsurf 0.14.1. The shared .venv is not modified by this setup.
Blender is not needed for the current inspection checkpoint.

## Inspect the prepared examples

```bash
.venv-rendering/bin/python rendering/mesh_viewer.py outputs/water_surface_inspection/smoothed
```

Four reconstructed states use actual saved times: 0, approximately 1.000718 and
2.000718, and 3 seconds. This is a sparse inspection set, not the final animation.
Use Previous/Next or the Frame slider to examine them. The red sphere is the
recorded physical mesh; blue is reconstructed water. The panel provides physical
object visibility, particle and triangle-edge overlays, and water opacity.
Enable particles and reduce opacity to inspect the water/solid boundary.

For the unsmoothed comparison, replace smoothed with unsmoothed in the command.
For a transparent overlay from startup:

```bash
.venv-rendering/bin/python rendering/mesh_viewer.py outputs/water_surface_inspection/smoothed --frame 3 --particles --water-opacity 0.45
```

The inspected outputs have zero boundary/nonmanifold edges. Smoothed volume
ratios relative to N * spacing³ range from 0.9911 to 1.0140. This volume comparison
is a reconstruction diagnostic, not a fluid-conservation test. Independent
queries at all water vertices and triangle centroids found no points inside the
physical sphere; finite queries are not an intersection certificate. Measurements
are in outputs/water_surface_inspection/verification.json. All 19 focused tests
pass and actual EGL replay displays all four frames.

## Reconstruct another sequence

Choose a new output directory; existing reconstructions are never overwritten:

```bash
.venv-rendering/bin/python rendering/rendering_pipeline.py outputs/fixed_sphere_long --sequence --stride 100 --out outputs/my_water_inspection
```

Without --preset, native 3D settings are derived from the recording's config.json:

| Reconstruction setting | Automatic value |
| --- | --- |
| Particle radius | sampling.particle_spacing / 2 |
| Smoothing length | kernel.support_radius / 2; compact support is twice this length |
| Grid cell size | sampling.particle_spacing / 4 |
| Surface threshold | 0.6, an appearance default |
| Weighted smoothing iterations | 10, an appearance default; includes mesh cleanup |

Lengths therefore adapt to each experiment's resolution. Threshold and mesh
smoothing are rendering choices rather than quantities recorded by the solver.
The resolved settings and settings_source are saved in each frame manifest and
the sequence index. Automatic lengths are starting values; inspect surface quality.
The Splashsurf CLI uses lengths relative to particle radius, while our settings
use metres; the wrapper handles that conversion.

To reconstruct one state, use --time instead of --sequence:

```bash
.venv-rendering/bin/python rendering/rendering_pipeline.py outputs/my_experiment --time 0.5 --out outputs/my_surface_frame
```

Use the directory containing config.json, summary.json and frames.csv as input.
Some workflows put these under a records/ directory. Runs must be completed.
The time argument selects the nearest saved state. --stride controls sequence
subsampling; --stride 1 retains every saved state. --start and --end restrict the
sequence interval. Put new reconstruction outputs outside the source recording.

An explicit --preset JSON overrides the automatic settings completely. The
native_3d_10mm.json and native_3d_10mm_smooth.json presets retain the original fixed
10 mm comparison settings, with zero or ten smoothing iterations. Use a copied
preset for custom resolution, threshold or smoothing choices:

```bash
.venv-rendering/bin/python rendering/rendering_pipeline.py outputs/my_experiment --sequence --preset rendering/presets/native_3d_10mm.json --out outputs/my_unsmoothed_sequence
```

For 2D recordings, pass an explicit extruded_2d preset: the rendering depth is an
artistic extrusion choice that cannot be inferred from a 3D fluid resolution.
No implicit 2D extrusion depth is chosen. Existing explicit 2D presets still work.

Splashsurf constructs a smooth field from fluid particle positions and extracts
its threshold surface with marching cubes. Optional weighted mesh smoothing
reduces particle-scale bumps. The visible rigid body is loaded separately from
its physical mesh, rather than reconstructed from solid boundary samples.

Each frame retains water.obj, particle VTK, reconstruction settings/logs, source
hashes and a manifest. Native 3D mesh objects are copied as physical COM meshes
with recorded positions and [w,x,y,z] quaternions. Asset hashes and pose timestamps
are checked before reconstruction. Copied meshes and poses make the sequence
portable without reopening the simulation. Particle samples and inset meshes are
not used as the visible sphere. Other rigid primitive types need explicit support.

## Blender still and shared materials

A portable official Blender 4.5.17 LTS build is installed under
.cache/blender/blender-4.5.17-linux-x64/. The official archive SHA256 was verified;
no system packages or Blender user preferences were changed.

The selected 3-second frame is rendered in outputs/blender_fixed_sphere/water/.
The opaque comparison is in outputs/blender_fixed_sphere/opaque/. Each contains
scene.blend, image.png, materials.json and status.json. The scene contains its
geometry and materials and can be opened independently of the reconstruction files.

Open the saved scene:

```bash
.cache/blender/blender-4.5.17-linux-x64/blender outputs/blender_fixed_sphere/water/scene.blend
```

Press F12 to render the saved scene, or open image.png directly. Two camera-facing
tank walls are hidden for a cutaway view; all five walls exist in the scene.
The same (x,y,z) -> (x,-z,y) rotation maps water, solid geometry and tank into
Blender's Z-up basis. The exact physical sphere mesh and recorded pose are used;
smooth shading only changes lighting interpolation.

Shared appearance defaults live in rendering/materials/defaults.json: transparent
water (transmission 1, IOR 1.333, roughness 0.06), a red default solid, and a neutral
tank material. The scene builder resolves these into Blender materials and copies
the effective values to materials.json. --opaque-water supplies a blue diagnostic
override, also recorded. These appearance parameters do not change simulation
density or inertia.

### Textured apple

assets/sources/food_apple_01/appearance.json links the preserved textured glTF to
the exact physical source SHA256. New reconstructions discover matching appearance
profiles under assets/sources/*/appearance.json automatically. Other physical
sources, including the sphere and convex apple approximation, retain the default
solid material. The appearance profile verifies all visual-file hashes.
The apple profile also carries base_color_multiplier [1, 0.8, 0.8] for a modest
redder appearance. Blender multiplies the existing base-color texture through a
shader node; original texture files, UVs, roughness and normal maps stay intact.
White specular highlights retain their light color. Reconstruct old frames to
include updated appearance settings, then rerender them.

A controlled same-state comparison of 10 versus 20 weighted surface-smoothing
iterations is saved under outputs/applesplash_appearance_refinement/red_10/ and
red_20/. Both use the redder apple, identical lighting and the same recorded
0.240006-second state. Twenty iterations change enclosed volume by about 0.07%
relative to ten. Automatic reconstruction still defaults to ten iterations.

The reconstruction copies the glTF, binary buffer and textures into the frame's
objects/ directory. It records the physical source-to-COM transform and per-frame
body pose. Sequence paths remain relative to their own root. Existing cached
apple reconstructions without this appearance metadata need to be reconstructed
again to include the textured model.

Blender imports the original UVs and color/roughness/normal textures. It accounts
for the importer's axis conversion, applies the physical preparation transform,
then the recorded pose. The visual mesh is cached across pose updates. This first
appearance path supports a single-mesh glTF scene. It does not regenerate UV maps.
appearances.json records the resolved visual inputs, and texture images are packed
into the saved scene.blend for independent viewing.

The static apple at 3 seconds is ready for inspection in
outputs/apple_render_inspection/water/ and outputs/apple_render_inspection/opaque/.
Both contain image.png and scene.blend. Open the textured scene:

```bash
.cache/blender/blender-4.5.17-linux-x64/blender outputs/apple_render_inspection/water/scene.blend
```

To prepare another static-apple still:

```bash
.venv-rendering/bin/python rendering/rendering_pipeline.py outputs/fixed_apple --time 3 --out outputs/my_apple_frame
.cache/blender/blender-4.5.17-linux-x64/blender --background --python-exit-code 1 --python rendering/blender_scene.py -- outputs/my_apple_frame --out outputs/my_apple_still --render --samples 64 --resolution-percentage 75
```

29 focused tests pass. The actual Blender apple check verifies all shader texture
links, UV preservation, physical/visual alignment under static and rotated poses,
and reuse without object/mesh/image accumulation. The sphere and legacy 2D Blender
checks still pass. No apple movie has been generated at this inspection checkpoint.

Build and render another still to a new directory:

```bash
.cache/blender/blender-4.5.17-linux-x64/blender --background --python-exit-code 1 --python rendering/blender_scene.py -- outputs/water_surface_inspection/smoothed/frame_000003 --out outputs/my_blender_still --render --samples 64 --resolution-percentage 75
```

Omit --render to create scene.blend without rendering. Add --opaque-water for the
geometry comparison. Resolution is based on 1280 by 720; 75% produces 960 by 540.
The portable executable may be replaced with an installed blender command.
For another experiment, first reconstruct it and pass the resulting frame directory.

## Glass tank / dark studio still

The opt-in --style dark_studio builds all four glass sides and a matte charcoal
base against a dark background. It retains the recorded tank interior and uses
metadata.rigid_contact.resolved_wall_thickness. For older recordings without a
resolved value, reconstruction uses an explicit config wall thickness, or the
documented default of one fluid particle spacing when that setting is zero.
The resolved length and its source are stored in manifest.json -> tank_boundary.
Glass studio rendering requires this field; reconstruct old cached frames first.

Four panes form one closed glass ring with shared corners, avoiding overlapping
pane surfaces. The base extends outward and downward, leaving its top at the
physical floor. Tank boundary sample offsets and Bullet collision margins are
not used as visual wall offsets. The existing cutaway style remains the default.
New cutaway reconstructions also use recorded thickness when available.

Appearance and lighting values live in rendering/presets/dark_studio.json. Glass
uses transmission 1, IOR 1.5 and roughness 0.025. The base is opaque charcoal.
The output saves studio.json, resolved materials and source hashes along with a
packed scene.blend and image.png. The studio camera frames the tank and rigid
objects; escaped fluid remains in the reconstructed mesh but may be outside view.
This framing choice is recorded in status.json and the Blender scene.

The first presentation-style still is under outputs/apple_glass_studio/studio/,
using the 09_fp_apple_dam_long_on recording at approximately 1.200715 seconds.
Earlier impact/return-wave preview trials are kept alongside it.

```bash
.venv-rendering/bin/python rendering/rendering_pipeline.py outputs/09_fp_apple_dam_long_on/records --time 1.2 --out outputs/my_glass_frame
.cache/blender/blender-4.5.17-linux-x64/blender --background --python-exit-code 1 --python rendering/blender_scene.py -- outputs/my_glass_frame --style dark_studio --out outputs/my_glass_still --render --samples 128
```

Glass studio can also be selected for movies with --style dark_studio. The
movie driver retains cutaway as its default for compatibility.

The one-second roomy-pilot impact job uses:

```bash
.venv-rendering/bin/python rendering/render_movie.py outputs/applesplash_roomy_pilot/records --out outputs/my_impact_movie --start 0 --end 1 --fps 30 --samples 64 --resolution-percentage 75 --style dark_studio
```

## Generate a movie from an experiment

One command reconstructs the saved fluid frames, renders the water and recorded
rigid objects in Blender, and encodes an MP4 with FFmpeg:

```bash
.venv-rendering/bin/python rendering/render_movie.py outputs/my_experiment --out outputs/my_movie
```

Use the directory containing config.json, frames.csv and summary.json as input
(sometimes outputs/my_experiment/records). Native 3D reconstruction settings are
automatic; an explicit --preset is still available, including for 2D extrusion.
Blender is found on PATH or in the workspace portable installation; override it
with --blender /path/to/blender. FFmpeg uses PATH first, otherwise the executable
bundled with pinned imageio-ffmpeg; --ffmpeg overrides either choice.
--threads controls Cycles and encoder CPU threads. Its default is the Slurm CPU
allocation (SLURM_CPUS_PER_TASK), or four threads locally.

Defaults are 30 FPS, 32 Cycles samples, 75% of 1280 by 720 (960 by 540), and every
saved simulation frame reconstructed. Set --fps, --samples and
--resolution-percentage to adjust rendering. --start and --end restrict the
simulation interval. --stride reduces reconstruction samples and holds the last
saved mesh/pose between them; the video retains physical playback speed.

For the fixed sphere:

```bash
.venv-rendering/bin/python rendering/render_movie.py outputs/fixed_sphere_long --out outputs/my_fixed_sphere_movie --fps 30 --samples 32 --resolution-percentage 75
```

Choose a new output directory. Its contents are:

- movie.json: overall progress, settings and the Blender command.
- meshes/: reconstructed water, recorded rigid meshes/poses and provenance.
- blender.log: Blender and encoder output.
- render/status.json: frame-by-frame rendering progress.
- render/images/: numbered PNGs, retained after encoding.
- render/video.mp4: final movie.
- render/materials.json and render/scene.blend: resolved materials and base scene.

A 3-second recording at 30 FPS generates 90 video frames. Movie images sample
the start of each display interval, holding the latest saved state. No extra
endpoint image is appended. Durations that are not multiples of 1/FPS round up
to the next full movie frame. The base .blend contains the initial state; the
Python driver loads external water meshes and object poses during rendering.

To change rendering without repeating reconstruction, use a completed mesh cache:

```bash
.cache/blender/blender-4.5.17-linux-x64/blender --background --python-exit-code 1 --python rendering/blender_animation.py -- outputs/my_movie/meshes --out outputs/my_new_render --fps 30 --samples 64 --resolution-percentage 75
```

## Checks

```bash
.venv-rendering/bin/python -m unittest discover -s tests -p 'test_rendering*.py' -v
.venv-rendering/bin/python rendering/mesh_viewer.py outputs/water_surface_inspection/smoothed --check
.venv-rendering/bin/python rendering/mesh_viewer.py outputs/water_surface_inspection/smoothed --smoke --backend openGL3_egl
.cache/blender/blender-4.5.17-linux-x64/blender --background --python-exit-code 1 --python tests/blender_scene_smoke.py -- outputs/water_surface_inspection/smoothed/frame_000003 outputs/my_blender_checks.json
```

There are 29 focused rendering tests. Blender's own smoke check verifies water and
solid coordinates, recorded pose, camera bounds, five walls/two hidden walls,
transparent and opaque shaders, and the legacy 2D scene. Native sequence --check
also loads the representative water/solid states without accumulating meshes.

The earlier four-state inspection set is sparse. The movie command defaults to
reconstructing every saved frame. All of this is offline processing of a finished
simulation.

## Render a movie in parallel batches

Blender's animation driver accepts `--frame-start N --frame-end M --images-only`.
The range is inclusive at N and exclusive at M, in global movie frame numbers.
Each job writes its own directory, retaining global PNG numbering and timestamps.
Use identical FPS, scene settings and code for every part. Both parts build their
camera from the same first mesh, so splitting does not change framing.

For a twelve-frame movie, render ranges `[0,6)` and `[6,12)` separately, then run:

```bash
.venv-rendering/bin/python rendering/merge_render_parts.py PART_0 PART_1 --out NEW_MERGED_DIRECTORY
```

The merger rejects incomplete, overlapping or incompatible parts, orders the PNGs
and encodes once. It checks the resulting movie frame count and duration. It does
not reconstruct water or simulate again. The Euler example launchers are
`scripts/hpc/euler_render_parts.sbatch` (two array tasks, eight CPUs each) and
`scripts/hpc/euler_merge_parts.sbatch` (two CPUs); submit the merger with an
`afterok:ARRAY_JOB_ID` dependency. These example ranges assume twelve frames.
