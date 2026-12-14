# Verify native voxel visits

Run the [visit driver](../@app/test/planet/verify_voxel_visits.py) from a macOS
checkout with the production game binary and its source commit.

```sh
python3 -B @app/test/planet/verify_voxel_visits.py \
  --binary .out/app/derivean --revision HEAD
```

The driver runs the game through the [local socket](planet-control.md) and saves
to named slots in a private application support directory using the
[S09a restart isolation](planet-restart.md). The writer exits before the restart
process opens its archive. Save and load preserve the physical boundary. Reopen
local terrain explicitly from the restored matter.
Use `--seed 42 --volumes 800` for one run configuration or `--window` to collect
visible-frame timings with the same route. Results, observations and PNGs stay
under the directory printed at startup. The test removes its private profiles.

## Production comparison

Treat every seed and surface refinement as a separate planet. For each of seeds
42 and 43, start fresh runs with [10 s steps](../@app/test/planet/boundaries.py)
and stop at step 5 (50 s). Prepare two repeatable sites from globe surface
picks, one on the unlit side and one at the north pole. Keep the globe camera,
section plane and scale, viewport, local camera and exposure fixed for
comparisons of each site.
Retain the PNG and the matching MCP observations. Open the frame before reading
its state and check its run, revision, exact clock and view against the query.

- Compare the normal globe, local detail and the section at the same site.
  Measure the matter in fixed planet XYZ before and after the visit. Keep that
  S01 reading separate from the voxel picked on the local frame. Record signed
  height, depth, temperature, phase, voxel coordinates, exposed matter, texture,
  collision and support. In the unlit view compute the expected pixel from the
  selected texture's emission and the submitted exposure, then compare the PNG
  at that screen ray within one 8-bit channel value. Compare the same voxel by
  signed coordinates, query the empty space at the front of the ray and observe
  its unavailable status after exit. A liquid selection can report a support
  miss. Independent control bodies cover nontrivial support and the quantitative
  equality of the rendered and collision surfaces.
- Move the local camera to view the surface from the side. Check each pixel's
  ray against the submitted camera, its reported native face and its night image.
  For the unlit site's planar S01 facet, require a hit or miss where both finite
  ray endpoints resolve it. A native face can deviate by half a cube's projected
  width along the facet normal. For a transverse ray, the corresponding travel
  allowance divides that width by the absolute cosine to the normal. A ray
  approaching tangency keeps the signed normal-distance check, and an endpoint
  inside the allowed band can produce either native outcome.
- Pan 3.5 m at the side angle. Raise the camera at the new focus and use the
  guaranteed transverse intersection to verify the predicted native region key
  and a rendered voxel there. Require that key to differ from the last orbit
  hit. Leave local terrain and require the original globe or section to return,
  including the section axes and center.
  Reenter at the exact original site. Compare readings and voxel identity against
  the first visit and after restoring the archived sample in a new process.
- Compare a run with no local visits and both visit orders. Save the forward
  run after the unlit visit at k = 5, then finish the uninterrupted route.
  On the restarted route, the first pole visit occurs in the fresh process
  after loading the save. That process then returns to the unlit site.
  Compare the serialized physical state immediately after reopening, after
  the route and at k = 6 (60 s). Compare the local visits at k = 5. With a
  [separate terminal archive](motion-live.md#other-production-checks-and-limits),
  also compare the Day Time visits and the physical state at entry and
  after the first 1/128 s interval. The
  [archive format](planet-archive.md#binary-layout-version-2) defines the byte
  ranges included. Ignore only the process-local writer identity and validate
  the checksum before comparing the payload. Whole-field comparisons in memory,
  full per-coordinate region comparisons and delayed changes of occupancy belong
  to the independent native tests.

## CPU replay

Run the short engine controls with `mise run test-engine`. The
[native replay](../@app/test/voxel-replay/VoxelVisitTestsMain.cpp)
sets the Deep Time step count to N = 14,415,511,680,000,000 and computes
the first 10 s. Run the two 200-volume checks from the repository root.

```sh
mise -C @app exec -- xmake build -j 2 derivean-voxel-visit-tests
.out/app/derivean-voxel-visit-tests .out/voxel-texture-visits 42 0
.out/app/derivean-voxel-visit-tests .out/voxel-texture-visits 43 0
```

The last argument is the surface refinement. Omitting both numbers runs
both seeds at all supported initial resolutions and seed 42 at the standard
resolution with zero mixing amplitude.

At k = 0 and k = 1 the unvisited run uses one worker. The meridian-first
and pole-first routes use two and four workers respectively. Compare the
physical fields bit for bit with the unvisited run. The two routes must also
agree on every streamed voxel's occupancy, contributions and texture, the
center ray's matter and support results and the S01 crossing. Read the
first and last material owners independently, with the last centroid outside
the loaded regions. After the pole-first route, visit the pole with a fresh
stream, restore the v2 archive and visit the meridian and pole again.

The [Day Time control](../@engine/test/planet-restart/FinalIntervalControl.hpp)
uses the moving k = 1 inventory as an independent initial condition at k = N.
The intervening history is untested. Verify the same local readings on
entry, restore again in Day Time and compare the following 1/128 s of
evolution with the unvisited control.

At both sites the replay checks a split crop against its joined crop and
compares occupancy and component masses with an exact S01 volume query.
At k = 0 a [separate subdivision](../@app/test/voxel-replay/RefinedProjection.cpp)
splits an exposed meridian owner at fixed time. Both children must contribute
at the interior seam without exposing an internal face. Compare the actual
surface textures before and after the split and project each child's S04
state with the same exposed area as its parent. A delayed Jolt build must
stay bound to its source across motion and restoration. The separate
[S09g control](adaptive-replay.md#affine-control) reverses work order and
checks a subsequent transfer that depends on the restored detail.

### Surface displacement over 10 s

[VisitPlanet](../@app/test/voxel-replay/VisitPlanet.cpp) retains the original
globe center rays at longitude 0 and latitude 0 or π/2. For each ray with
inward unit direction **d**, take the first S01 entry at both boundaries
in fixed planet coordinates. Report (**p**₀ − **p**₁₀) · **d** in metres,
positive outward. This measures a boundary along a line. Its material
owner can change. The local 321 × 321 view recenters at each visit and
picks a face on the 0.125 m grid separately.

On `b524d013` with the 3D S07 solve, both seeds passed on macOS 27.0.1
arm64 with 200 volumes and mixing amplitude 0.01. The two visit orders
and both v2 restores reproduced the unvisited physical fields. Each
separate split produced four children with unchanged binary32 textures.
The CPU runs took 63.19 s and 31.19 s for seeds 42 and 43 respectively
on a shared host, with peak resident sizes of 33.06 and 33.41 MB. The
test binary had SHA-256
`8832d02d382f1c359b2806c282b687c9d4635608112b7fc590d8870d62b5919e`.

The initial globe crossings were at X = 6,377,632.667734 m on the meridian
and Z = 6,250,471.215182 m at the pole. Read the fixed S01 changes from
the replay log. For the other columns compare the local center ray's
`pick.position`, `surface.owner` and `surface.temperature` in the
[recorded fields](../@engine/test/planet-restart/FieldEvidence.hpp)
under `initial-visits` and `deep-visits`. Use the X coordinate of the
meridian face and Z of the polar face. At each site both local S01
crossings sampled the same material owner and its current S04 state.

| Seed | Site | Fixed S01 change (m) | Picked face change (m) | S01 owner | S04 temperature change (K) |
| ---: | --- | ---: | ---: | ---: | ---: |
| 42 | Meridian | −0.061050 | −0.125 | 196 | +0.000297 |
| 42 | North pole | −0.061349 | −0.125 | 193 | +0.000103 |
| 43 | Meridian | +0.110645 | 0 | 196 | −0.000010 |
| 43 | North pole | +0.003916 | 0 | 193 | −0.000217 |

At seed 43 the pole kept the same voxel. The meridian pick changed its
Z index from −1 to 0 while the X face stayed at 6,377,632.750 m. Every
center ray hit matter. None hit a verified support surface.
The recorded digits describe differences within this model and resolution.
Two rays give no estimate of motion across the whole surface.

Historical runs at the same seed settings, volume count and interval gave
different signed displacements. At `ff83979c` the meridian and pole pairs
were (+408.510, −136.071) m for seed 42 and (+408.655, −136.080) m for seed
43. At `45c33794` they were (+1.310, −5.435) m and (+1.401, −5.412) m
respectively. Each revision starts from its own geometry and material state.

## Production measurements

Record the build commit, binary digest, platform, seed, refinement, physical
boundary, viewport and route. Keep identical camera commands on the first pass
and return. Record the observed time from entry to the first ready screenshot,
the ready-state observation and the separately reported internal times for geometry,
collision, appearance preparation and rendering. Log region and face counts and the
total native face area. Sample frame times over the three-step camera sweep and keep
the raw values. Report peak resident bytes per normally exited game process using
the S09a OS resource path.

Client times include dispatch, the socket round trip and polling delay. The
screenshot round trip includes image production and transfer of the reply. The
production `frameMilliseconds` measures desktop draw entry through submission,
before GPU readback, PNG encoding and the socket reply. The PNG copy and decode
are separate test costs. A headless screenshot sweep measures the offscreen path.
Use the window run for visible-frame timings and record the backend and host
conditions with results.

## Historical macOS arm64 production results

The earlier 16-step driver passed all six configurations on a shared
Apple M3 Max running macOS 27.0.1.
The game used Metal offscreen at 1440 × 900. Source commit
`50438513568476a8e5b7b189a7189fbb4939165e` and binary SHA-256
`cde89a4047a640a4cf7542dcf562583f0df69cab6851b42a0677c88169bdcd63`.
The driver used 24 private processes and recorded 702 PNGs from the visiting
runs. The 54 comparisons of saved physical boundaries matched at step 5, step 6
and 1/128 s into Day Time. The six cases preserved their own grid, fixed sites
and visits through both orders and a fresh process. The polar focus was on the
planet's positive Z axis in each run. These figures precede the added raised
cross-region probe.

The forward Deep Time route begins at the unlit site at step 5, revision 6.
Face counts cover the loaded regions. Geometry is the sum of preparation times
of newly processed regions. The orbit column describes six desktop submit
samples, three each on the first pass and return. Peak resident memory is the
largest game process high-water mark per configuration in decimal MB.

| Seed | Volumes | Regions / faces | First / return image ms | First geometry / Jolt ms | Orbit median / max ms | Peak resident MB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 42 | 200 | 27 / 5,148 | 136.0 / 95.3 | 49.3 / 14.6 | 0.46 / 0.71 | 119.9 |
| 42 | 800 | 27 / 4,910 | 127.4 / 94.5 | 53.4 / 13.5 | 0.67 / 0.91 | 121.8 |
| 42 | 3200 | 27 / 5,003 | 217.4 / 96.4 | 109.6 / 27.8 | 0.43 / 0.47 | 136.4 |
| 43 | 200 | 27 / 5,148 | 160.4 / 94.4 | 58.4 / 16.0 | 0.39 / 0.60 | 120.3 |
| 43 | 800 | 27 / 4,910 | 157.9 / 97.1 | 57.1 / 15.0 | 0.38 / 0.47 | 121.3 |
| 43 | 3200 | 27 / 5,003 | 162.2 / 95.4 | 72.3 / 16.2 | 0.42 / 0.49 | 138.1 |

On return all 27 regions were reused. Jolt still took 12.9–16.3 ms and appearance
preparation took 2.8–6.1 ms. The full screenshot request took 32.0–44.6 ms on the
first entry and 33.0–39.5 ms on return. On seed 42 with 800 volumes, moving 3.5 m
visited 12 regions containing 2,831 faces (44.234375 m²). The first move reused
three of those regions and took 94.8 ms to the observed image. The return move
reused all 12 and took 90.8 ms. Archive load observations ranged from 0.75 s to
39.99 s across the grid sizes.

A preliminary capture on build `7cb4c51a` recorded 2,097.0 ms of geometry work
for the same 27 regions at seed 42 with 800 volumes. The cause of the variation
was undetermined. In the 200-volume side capture at the lowest orbit on
`50438513`, the bottom part of the view is dark. For a ray at viewport
coordinate `[0.5, 0.95]`, the near and far endpoints are 0.717 m and 0.216 m
inside the actual S01 surface plane. The finite view sees the exposed strip
between that area and the vacuum above. Visible-window and Windows timings
remain unmeasured by this run.
