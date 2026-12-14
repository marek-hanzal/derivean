# Verify native voxel visits

Run the [visit driver](../@app/test/planet/verify_voxel_visits.py) from a macOS
checkout with the production game binary and its source commit.

```sh
python3 -B @app/test/planet/verify_voxel_visits.py \
  --binary .out/app/derivean --revision HEAD
```

The driver runs the game privately through the [local socket](planet-control.md).
Use the [S09a restart isolation](planet-restart.md) for all saves. The test owns
its application support directory and never opens a player slot. The writer must
exit before the restart process opens its archive. Save and load preserve the
physical boundary. Reopen local terrain explicitly from the restored matter.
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
  its unavailable status after exit. An occupied liquid selection can have no
  support. Independent control bodies cover nontrivial support and the quantitative
  equality of the rendered and collision surfaces.
- Move the local camera to view the surface from the side. Move across a native
  region boundary and record both region keys. Leave local terrain and require
  the original globe or section to return, including the section axes and center.
  Reenter at the exact original site. Compare readings and voxel identity against
  the first visit and after restoring the archived sample in a new process.
- Compare a run with no local visits, a run visiting the equatorial site then
  the pole, and a run in the opposite order. Compare serialized physical state
  at the visit boundary and at subsequent confirmed boundaries. Exercise local
  terrain in Day Time and compare the result of an explicit next interval. The
  [archive format](planet-archive.md#binary-layout-version-1) defines the byte
  ranges included. Ignore only the process-local writer identity and validate
  the checksum before comparing the payload. Whole-field comparisons in memory,
  full per-coordinate region comparisons and delayed changes of occupancy belong
  to the independent native tests.

Run the short engine controls with `mise run test-engine`. The independent
[visit replay](../@app/test/voxel-replay/VisitPlanet.cpp) compares the retained
planet in memory and all eight texture channels and the identifier for each
rendered voxel, including after S09a restoration. With both seed and refinement
omitted it runs the full matrix. Add `42 2` to repeat one configuration.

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
