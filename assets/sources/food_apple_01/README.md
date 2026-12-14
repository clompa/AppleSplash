# Poly Haven apple: real-asset sampling test

Rendering now uses appearance.json to match this original physical source to its
preserved glTF, UV coordinates and three texture maps. New reconstructions copy
the visual files alongside the physical mesh and record the source-to-body
transform. Blender keeps the original material and packs its images into the
saved scene. Static-apple preview stills are under outputs/apple_render_inspection/.
The physical geometry and sampling are unchanged by this appearance profile.

The detailed apple now passes inset and sampling checks with explicitly accepted
topology changes. Its 2 mm inset loses the thin stem; 679 samples cover the retained
inset. The original physical mesh stays unchanged, including its dimples and stem.
A separate convex approximation is retained as an earlier comparison, not the
current apple sampling input.

Source: [Food Apple 01](https://polyhaven.com/a/food_apple_01), Oliver Harries,
[CC0](https://polyhaven.com/license). Downloaded 2026-12-11. The preserved 1K glTF
package contains geometry plus diffuse, normal and roughness textures. The files
API snapshot is download_manifest.json; asset_info.json preserves the info API.
provenance.json lists the five downloaded files, exact URLs and verified hashes.
The downloaded files match their published MD5 hashes; conversion.json also
records SHA256 hashes. Textures are retained for later use, not used for sampling.

## Geometry preparation

prepare.py applies the glTF node transform and exports a triangle OBJ.
[glTF uses metres and y up](https://registry.khronos.org/glTF/specs/2.0/glTF-2.0.html#coordinate-system-and-units);
no size adjustment or orientation guess is made. This model is
approximately 97.56 by 85.39 by 95.90 mm in x, y, z.

glTF repeats positions along texture/normal seams. Joining only exactly identical
positions reduces 4019 vertices to 3504; all 7012 triangles keep exactly the same
coordinates. The script asserts this. derived/apple.obj is closed, connected,
consistently oriented and has no detected self-intersections. Its volume is
419.940 cm³. No hole filling, shape smoothing or triangle removal is applied.

With --convex, the script also creates derived/apple_convex.obj. A convex hull
fills concavities and handle-like details, yielding 1749 vertices, 3494 triangles
and volume 432.590 cm³: 3.0124% greater. It retains the overall dimensions but
changes the shape. derived/convex_conversion.json records this explicitly.

## Results

| Input and settings | Result |
| --- | --- |
| Detailed scan, 2 mm inset, grid 96, strict policy | Rejected: Euler characteristic -2 becomes 2 |
| Detailed scan, 0.25 mm inset, grid 160 | Rejected: two components and changed Euler characteristic |
| Detailed scan, 2 mm inset, explicit topology-change acceptance | Accepted: maximum measured inset error 0.308259 mm, below 0.5 mm limit |
| Detailed scan, 5 mm minimum sample spacing | 679 accepted samples; closest pair 5.00005 mm |
| Detailed scan, coverage over 121684 inset probes | Maximum nearest-sample distance 5.44008 mm, below 6.25 mm limit |
| Convex approximation, 2 mm inset, grid 96 | Accepted: maximum measured inset error 0.186442 mm, below 0.5 mm limit |
| Convex approximation, 5 mm minimum sample spacing | 673 accepted samples; closest pair 5.00159 mm |
| Coverage over 119938 inset vertices, centroids and random probes | Maximum nearest-sample distance 5.29744 mm, below 6.25 mm limit |

Euler characteristic V-E+F describes connectivity: -2 means two handles for this
closed, connected, orientable surface. Erosion can legitimately remove handles.
The default policy conservatively rejects that change. It does not mean the source
is an invalid solid. After visual inspection, request.json now explicitly sets
offset.allow_topology_change to true: connectivity change is recorded as a warning.
It still requires one connected, valid inset with inside points and offset errors
within tolerance. request_strict.json retains the strict-policy comparison.
The exact location of the source's handles has not been established; the visible
stem loss alone does not identify the cause of the Euler-characteristic change.

All 679 detailed-scan samples are inside the original physical body and on the
generated inset. Maximum measured sample offset error is 0.105081 mm. Coverage is
measured on the retained inset, not on omitted physical features such as the stem.
This is an explicit geometric approximation for the current sampling trial.

## Run and inspect

Run from /home/clompa/spaces/AppleSplash/AppleSplash_3d:

```bash
uv run --locked --extra mesh-sampling python assets/sources/food_apple_01/prepare.py --convex
uv run --locked --extra mesh-sampling python -m mesh_sampling inspect assets/sources/food_apple_01/request.json
uv run --locked --extra mesh-sampling python -m mesh_sampling sample assets/sources/food_apple_01/request.json
```

The last command opens the accepted particles in Polyscope. Add --no-view for a
JSON report without graphics. Repeated commands verify and reuse cached files.
To reproduce the earlier strict failures, run the inset command with request_strict.json
or request_small_inset.json; both return status 1 and preserve diagnostic results.

Generated sample assets under assets/prepared/samples/<id>/ contain samples.csv,
samples.npz, both meshes and metadata.json. The CLI reports the exact directory.
Current reports and an actual EGL Polyscope screenshot are under
outputs/apple_sampling_actual/. The earlier comparison remains under
outputs/apple_sampling/. verification.json records unchanged original hashes,
fresh-worker identical sample positions, exact CSV reload and cache reuse.
tests.log records 35 passing mesh tests. Generated outputs and caches are ignored
by Git; preserved sources, preparation script and requests are intended to be kept.

Preparation also exports volume, reference mass and full physical COM inertia at
density 1 kg/m³ under metadata.inspection.mass_properties. It uses the unchanged
physical apple, including the stem, independently of the inset or particle count.
The mass-properties verification reports are under outputs/mesh_mass_properties/.
These remain geometric trials: fluid boundary calibration, runtime density
scaling and Bullet integration remain later work. No permanent Akinci weights
are exported.
