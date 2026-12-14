# Verify adaptive planets through MCP

Run the following on macOS with release binaries from the same commit.

```sh
python3 -B @app/test/planet/verify_adaptive.py \
  --binary .out/app/derivean --engine .out/engine/derivean-engine-tests --revision HEAD
```

The [driver](../@app/test/planet/verify_adaptive.py) starts private headless
games with isolated profiles. It runs seeds 42 and 43 at each of 200, 800 and
3,200 initial volumes with mixing amplitude 0.01. Seed 42 exercises amplitude
zero at all three resolutions. Each case keeps `N = 16` and observes committed
steps 0 and 5, at 0 and 1,427,500,000 Julian years. Cases are independent.
Use `--seed`, `--volumes` and `--mixing-amplitude` to repeat specific cases.

The globe and iron section both select A at (−2,496,000, 1,872,000, 2,340,000) m.
The second reading uses its antipode. Both views use a fixed unlit camera.
The driver checks the two screenshot probes against exact screen queries
and verifies the inspector uses the same point and both box integrals as the
fixed CPU queries. The half-widths are 100,000 m and 500,000 m. Carry the open
inspector through the physical step to check the presented revision, and reject
a second command against the consumed revision. Zoom the cut while keeping the
same selection. Require the point and both box integrals to remain exact, and
compare the globe ray crossings and sampled depths at steps 0 and 5. Record the
signed height of a vacuum point beyond the actual surface along A. Use the
gap midpoint when the equal-volume sphere lies outside that surface and
otherwise sample 50 km beyond the surface. The 800-volume reference keeps
its negative signed height. Verify zero mass and undefined intensive values
in a cube farther out.

The test reads the corners in the committed archives at step 0 and step 5.
For a mixed planet it locates the common face of the two partitioned parents
and samples the two interiors toward their opposite vertices, at one part in
10,000 of each tetrahedron's altitude. Their Fe mass percentages must differ
beyond roundoff. Record the local extrema of the two probes and the integrals
of cubes centered on the common face. Also visit the nearest appended child's
centroid to A and verify the point belongs to an appended volume. In the zero
amplitude control the count and archived material tables stay identical. Comparing the complete
archive payload before and after the visits verifies that camera movement,
screenshots and point and box queries leave physical state identical.

The separate [CPU query](../@engine/test/planet-view/QueryPlanet.cpp) reads
the committed point, S04 state and S05 field through their owners. Its volume
reference scans the tetrahedra with a separate clipper. Compare A at both
boundaries for every configuration, and the 800-volume seed 42 child at step 5.
Point values match bit for bit except mass percentages, which have a four-unit
binary64 rounding allowance for different arithmetic order. For the box
integrals use a relative difference bound of 5 × 10⁻¹⁰ for the independent
clipping and accumulation paths and require exact zeros. The report retains
the measured absolute differences in the units of the corresponding fields.

The driver prints its output directory under `.out/planet/`. Find the build
and binary hashes in `build.json`, the measurements and socket observations
in the case directories, and the aggregate in `results.json`. These checks
use the live graph. The [independent reference](planet-reference.md) records
the geometry, acceleration and residual force comparison, and
[adaptive replay verification](adaptive-replay.md) exercises the affine body
and continuation under controlled worker counts.
