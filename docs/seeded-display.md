# Iron and pressure at time zero

Read each row from the exposed hot surface through the three sections to the
point queries. S07 is the unmodified [dry planet](initial-planet.md). The next
two rows are initializations with seeds 42 and 43 at the same mass, composition
totals and potential temperature. The absolute pressure map shows the dominant
radial variation. The last map subtracts S07 point by point so that the local
response remains visible.

## Reproduce both resolutions

From the repository root, build the separate non-default section target and
use fresh PNG paths. The two optional runs are outside the fast CPU suites.
The desktop startup path remains unchanged.

```sh
mise run test-sections
mkdir -p .out/display8
/usr/bin/time -l .out/app/derivean-section-tests --seeded .out/display8/seeded.png
/usr/bin/time -l .out/app/derivean-section-tests --seeded-refined .out/display8/seeded-refined.png
```

The [report](../@app/test/matter/seeded-planet/Report.cpp) runs the S07 initializer
and two S08 initializers in independent empty stores. Three workers including
the caller each use a single-thread queue. The four shells, zero margin and
force limits 1/6 and 1/12 follow the [S07 comparison](initial-rendering.md).
The [settings](../@simulation/src/initial-mixing-regions/schema/Settings.hpp)
used here are version 1, amplitude 0.01 and length 3,000,000 m. Every sample
must be the published store view at step 0 and 0 s. The retained S04 states,
S05 field, section and queries refer to its S01 inventory. The renderer
receives no random generator.

## Geometry and point queries

Each 211 × 211 viewport spans 13,715 km at 65 km per pixel. The origin is at
the center pixel. The orthographic camera looks from (−3, −4, 0) toward the
origin with +Z up. Its right vector is (0.8, −0.6, 0). The cut passes through
the origin parallel to the image plane, exposing the half away from the
camera. The [checks](../@app/test/matter/seeded-planet/Readings.cpp) require
exact equality of all ordered tetrahedral corners, cut polygons, areas and
point identities across rows before using shared indices.

A is 48 pixels left and 36 up, at (−2496, 1872, 2340) km. B is opposite at
(2496, −1872, −2340) km. Both are 3900 km from the origin. Read each point
through `world::readPosition`, then bisect outward on its radial ray to the
last representable occupied distance. This uses the filled, convex starting
geometry. Each depth must match across sites and rows exactly. Angular
refinement changes the faceted surface and therefore the measured depth.
Each resolution has its own S07 control.

| Volumes | Cut patches | A / B point | Depth km | Mass per probe volume kg | Density kg/m³ |
| ---: | ---: | --- | ---: | ---: | ---: |
| 800 | 214 | 403 / 451 | 2295.575473 | 1.018323513 × 10²² | 5486.8254 |
| 3200 | 467 | 1615 / 1807 | 2399.006789 | 2.675451324 × 10²¹ | 5486.8254 |

S07 gives 30% Fe, 4170.8012 K and 84.012573 GPa at both probes.
Each pair below reads A then B. The log also gives Fe mass in kg and internal
energy in J. The displayed numbers describe each containing tetrahedron.

| Volumes | Seed | Fe mass % | Temperature K | Pressure GPa | Change from S07 MPa |
| ---: | ---: | --- | --- | --- | --- |
| 800 | 42 | 29.983510 / 30.056174 | 4170.406 / 4171.733 | 84.048588 / 83.884952 | +36.015 / −127.621 |
| 800 | 43 | 30.000526 / 29.992567 | 4170.814 / 4170.623 | 84.011424 / 84.028804 | −1.149 / +16.231 |
| 3200 | 42 | 29.983704 / 30.052661 | 4170.411 / 4171.675 | 84.048164 / 83.892929 | +35.591 / −119.644 |
| 3200 | 43 | 30.002038 / 29.989144 | 4170.835 / 4170.541 | 84.007940 / 84.036280 | −4.633 / +23.707 |

For example, at 800 volumes seed 42 changes B from 3.05497054 × 10²¹ to
3.06069092 × 10²¹ kg Fe. Its internal energy falls from 4.70254830 × 10²⁸ to
4.70087796 × 10²⁸ J. Density stays fixed. S04 recovers a warmer mixture at
lower pressure. This observation depends on both composition and the energy
carried by the exchanged components. It establishes no general pressure law.

## What the colors measure

The [point projection](../@render/src/section/fn/ProjectSection.cpp) takes
one opaque diagnostic color per exposed S01 point and triangulates its actual
section polygon. The [legends](../@app/test/matter/seeded-planet/Scale.hpp)
use the same function as the patches and fixed ranges across both images.

- Iron is 100 times local Fe mass divided by total point mass. Blue to ivory
  to red spans 29.75 to 30.25 mass % with the S07 input fraction at the center.
- Absolute S04 pressure spans 0 to 160 GPa with a linear midpoint at 80 GPa.
- Pressure change spans −600 to +600 MPa, centered at zero. Subtract the S07
  pressure in Pa before conversion and rounding.

Legend positions are linear in the indicated units. For Fe and pressure
change, interpolate from ivory toward either endpoint by
`sqrt(abs(value − center) / halfRange)`.
This makes small deviations readable. A value outside a window in the cut
fails the comparison. Unexposed points do not contribute. The greatest
absolute pressure changes in the 800-volume cuts are 228.24 and 434.97 MPa,
and in the 3200-volume cuts 312.44 and 475.70 MPa, in seed order.

The 3D view uses the [S07 optical assumptions](initial-rendering.md#camera-and-light)
and [thermal renderer](thermal-rendering.md) unchanged. The opaque grey test
uses emissivity 0.5, illumination from −X at 600,000 W/m² per channel and
a shared half-response of 100,000 W/(m² sr). This test light and emissivity
are display assumptions. The depth test resolves the visible faces. Only
their S04 temperatures supply the emission. The cut palettes never enter
the surface pass.

## Readback

The [pixel checks](../@app/test/matter/seeded-planet/Pixels.cpp) run before
saving the image. Each of the 18 cut samples must agree with the color of
the queried point within one 8-bit channel step, allowing for conversion.
Both the A/B contrast in each seed and the seed contrast at each probe must
exceed two steps in at least one channel on the Fe and pressure-change maps.
The center of each probe marker remains clear. The test compares covered
pixels against the background at every position in all four columns.

Two additional rays per row start in the section plane at pixel offsets
(−48, −11) and (+78, −11) with positive offsets right and down. Bisect
toward the camera to the last occupied point, identify its closest face
and check visibility and illumination from its outward normal. Compare
the predicted lit and emission-only colors with the final GPU pixels using
the same one-step allowance. At 800 volumes those rays hit points 607 and
730. At 3200 they hit 2428 and 2923. On Metal the lit samples read
(204, 185, 170) and (203, 183, 168) respectively. The emission-only
sample reads (168, 124, 78) for all six bodies. At 3200 volumes its
temperature changes from 3206.32166 K to 3206.32329 K and 3206.34750 K.

The 3D images were pixel-identical across all three rows at each resolution.
Each surface covered 29,997 or 29,569 pixels. Each section covered 29,665 or
29,475 pixels, respectively. The maximum absolute-pressure color difference
from S07 was one channel step. With the shared difference scale it reached
132 and 182 steps at 800 volumes and 154 and 191 steps at 3200, in seed order.
Neither a display difference nor a four-shell sample establishes the accuracy
of a surface temperature.

## Cost

Single macOS arm64 release runs on Metal with the initializer at `0faef89a`.
The three initialization times overlap. Total wall time and maximum resident
set size cover all three samples, SDL startup, queries, projection, readback
and writing one PNG. The render column starts after the three workers return
their probes, sections and projected thermal radiances. Timings depend on
concurrent machine load. The Windows path remains unverified.

| Volumes per body | S07 s | Seed 42 s | Seed 43 s | Render through PNG ms | Total s | Peak RSS MB | S01 bytes per body |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 800 | 3.580 | 6.853 | 7.042 | 58 | 7.19 | 112.53 | 134536 |
| 3200 | 22.810 | 54.248 | 54.061 | 63 | 54.41 | 134.63 | 537736 |
