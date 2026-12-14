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
42 and 43, start fresh 16-step runs and stop at step 5 (1,427,500,000 Julian
years). Prepare two repeatable sites from globe surface picks, one on the
unlit side and one at the north pole. Keep the globe camera, section plane and
scale, viewport, local camera and exposure fixed for comparisons of each site.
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
  run after the equatorial visit at k = 5, then finish the uninterrupted route.
  On the restarted route, the first pole visit occurs in the fresh process
  after loading the save. That process then returns to the equatorial site.
  Compare the serialized physical state immediately after reopening, after
  the route, at k = 6, on entering Day Time and after the first 1/128 s interval.
  Compare the local visits at k = 5 and in Day Time. The
  [archive format](planet-archive.md#binary-layout-version-2) defines the byte
  ranges included. Ignore only the process-local writer identity and validate
  the checksum before comparing the payload. Whole-field comparisons in memory,
  full per-coordinate region comparisons and delayed changes of occupancy belong
  to the independent native tests.

Run the short engine controls with `mise run test-engine`. The independent
[visit replay](../@app/test/voxel-replay/VoxelVisitTestsMain.cpp) uses one
Deep Time step. It visits k = 0 in both orders and compares the state with
the unvisited run before taking the step that can refine the partition.
It repeats both uninterrupted routes at k = 1. After completing the pole-first
route, it starts a separate route at the pole with a fresh stream, saves and
restores the v2 archive, then uses a new stream to visit the meridian and return
to the pole. It compares the whole in-memory state, a refined owner outside the
streamed site when present, every streamed voxel's occupancy, contributions
and texture, and the center ray pick. It checks the Day Time entry and the
first 1/128 s interval against the unvisited run. A separate restore starts
in Day Time. The runner also checks a
split crop against its joined crop at both surface sites and compares geometric
occupancy and component inventories against an exact S01 volume query. A second
crop straddles the shared interior face of two actual refined children. Both
children must contribute and the subdivision must create no exposed face there.
The optical control independently projects each child's S04 state at the same
exposed area as its parent. A delayed Jolt build must remain bound to its old
source across a change of partition and the replacement of the run during
restoration. The visit replay uses 1, 2 and 4 workers. The
[S09g control](adaptive-replay.md#affine-control) reverses work order and
checks a subsequent transfer that depends on the restored detail. With both
seed and refinement omitted, the runner includes both seeds at every supported
initial resolution and the standard resolution at zero mixing amplitude.
Add `42 2` to repeat one configuration.

```sh
mise -C @app exec -- xmake build -j 2 derivean-voxel-visit-tests
.out/app/derivean-voxel-visit-tests .out/voxel-texture-visits
```

## Measurements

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

## macOS arm64 results

All six configurations passed on a shared Apple M3 Max running macOS 27.0.1.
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
