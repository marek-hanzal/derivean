# Gravity at a fixed probe

Run `mise run test-sections`. Open `.out/app/section.gravity.png` and compare the white probe
and teal acceleration arrow in the two rows. The [section test](../@app/test/matter/GravityCycleReport.cpp)
uses the two committed revisions of [one Day Time cycle](../@engine/test/gravity-graph/GravityCycle.hpp)
with two workers. There is no seed. The test prescribes one turn of the sources, with no
dynamical evolution. The desktop and inspector receive none of this test inventory.

## Reading the comparison

The [geometry control](../@simulation/test/gravity-spheres/GravitySpheres.hpp) has a = 1,000 km.
Centers move from (±a, 0, 0) to (0, ±a, 0). Each body has the volume of a sphere of radius
500 km and 20 tetrahedra at this resolution. The visible facets are the actual S01 faces.
Both rows use [S04](thermal-rendering.md) temperatures reconstructed from the occupied Fe
volumes and internal energies. Emissivity, light direction and exposure are those of S04.
Both rows use the same test illumination of 2,400 W/m² per linear channel at normal incidence. This makes the
facets more legible against Fe emission at 2,100 K than the 400 W/m² light of the
thermal control. It is an imposed viewing condition with no heat transfer. With the test
light set to 400 and then 2,400 W/m² per channel, the illuminated pixel (550, 279)
changed from RGB (224, 135, 69) to (230, 167, 134) on Metal. The unlit pixel (628, 268)
stayed at (222, 125, 30). A cut at Z = 0 m exposes the side facing positive Z. Positive X
points right and positive Y points up in that cut.

The probe stays in vacuum at (a, a, 0). The full signed acceleration and its Euclidean length
are in m/s². Read the console for 17 significant digits and the image for six decimal
places. The angle uses atan2 of the length of the cross product and the dot product of the
two full accelerations. Swapping the two horizontal components leaves their norm unchanged.
The display comparison allows half a unit in the last place shown, 0.0000005 m/s².
Accuracy against a perfect sphere and the finite volume integration belong to the
[gravity solver](gravity.md).

On macOS arm64 with Metal, the bodies each contained 3.62304276755 × 10²¹ kg.
The acceleration rotated by 71.33385°. The magnitudes agreed to 1.2 × 10⁻¹⁶ m/s².

| Revision | X (m/s²) | Y (m/s²) | Z (m/s²) | Magnitude (m/s²) |
| --- | ---: | ---: | ---: | ---: |
| 1 | −0.04325634034 | −0.26319787806 | 5.73 × 10⁻¹⁸ | 0.26672876484 |
| 2 | −0.26319787806 | −0.04325634034 | 1.15 × 10⁻¹⁷ | 0.26672876484 |

## From one sample to both views

[`readGravityProbe`](../@render/src/section/fn/ProjectGravity.cpp) retains the immutable gravity
field, query position, sample and magnitude. Its constructor is private. Both projections check
that the thermal projection and gravity field point at the same material fields. The S04 cut
also checks the identity of the section. An equal revision number from a different run fails.
A missing field or failed point query returns an error. A valid zero acceleration has a probe
marker and no direction. The test checks a committed empty inventory separately from a missing
field. A vector along the line of sight can also have zero projected length. Always read the
three numerical components to distinguish those cases.

The diagnostic displacement is the full acceleration times one scale in s², chosen once as
0.4 a divided by the first magnitude. The first arrow thus spans 40 pixels in the horizontal
cut. The second keeps the same scale. Only the screen projection shortens an oblique arrow.
The marker radius is six pixels. Lengths below one pixel have no arrow.
Directions within the marker footprint can be obscured. The scale changes
no positions, forces or time in the simulation. The test repeats the point query after the
camera and section changes and compares all material columns, revision, potential and
acceleration with the original readings.

Each 420 × 336 viewport spans 4,200 × 3,360 km, or 10 km per pixel. The camera looks from
(9, −12, 20) toward the origin with Z up and 4,000 km depth. The surfaces and arrow share
the [orthographic basis](../@render/src/section/fn/OrthographicFrame.cpp) and the [SDL depth
convention](credits.md#thermal-surface-rendering). Nearer triangles win. The marker uses the
probe depth. The shaft and head interpolate depth along the projected displacement. A
diagnostic arrow can therefore disappear behind real matter.

For a section with span vectors H and V in metres, set A = |H × V| and n = (H × V) / A.
The two coordinate rows are (V × n) / A and (n × H) / A. Dotting the first with H gives 1,
with V and n gives 0. The second similarly selects V. Apply these rows to the position
relative to the plane origin and to the arrow displacement. Convert upward coordinates
to downward image rows. A skew section therefore preserves the coordinates of the cut
even when the two spans are not perpendicular. A section rejects a glyph crossing its viewport.

## Section position rounding

The plane origin O and spans are the stored geometry. [`sectionPosition`](../@world/src/matter-section/fn/ReadSection.cpp)
adds a local offset to O to obtain the absolute probe position P. That final addition can
round by much more than the precision of the local offset. For each coordinate let sᵢ be
the distance in metres from |Pᵢ| to the [next larger binary64 value](credits.md#gravity-probe-projection).
Under rounding to nearest, half this spacing bounds the final rounding on that axis,
including at powers of two where the lower gap is smaller. Project each bound onto the
unit normal n and sum absolute contributions. Accept a finite distance in metres when

```text
|n · (P − O)| ≤ ½ Σᵢ |nᵢ| sᵢ + 32 ε |P − O|
```

The local allowance of 32 binary64 epsilons covers arithmetic in the relative position,
normal and dot product for well-conditioned spans. The absolute term ignores tangential
axes. This is a numerical tolerance, with no physical section thickness. Near-collinear
spans, subpixel geometry and non-default rounding modes are outside this control.

With O = (10⁶, 10⁶, 10⁶) m, H = (10, 10, 0) m, V = (0, 10, 10) m and both section
coordinates 0.53, the stored offsets give an exact X − Y + Z residual of 2⁻³³ m.
The normal distance is 6.72 × 10⁻¹¹ m, above the local allowance of 9.22 × 10⁻¹⁴ m
and within the combined 1.01 × 10⁻¹⁰ m. The [regression](../@app/test/matter/GravityProjectionTests.cpp)
rejects shifts of ±10⁻⁵ m along the normal. It also rejects a 10⁻¹¹ m vertical shift on a
horizontal plane translated by 10⁶ m in X and Y only.

## GPU evidence

The shaft, head and marker have positive signed area in viewport pixels with rows
increasing downward. The test checks all 27 triangles in a section and after mapping
the 3D clip positions to the viewport. This checks winding independently of face culling.

The [readback](../@app/test/matter/GravityPixels.cpp) recovers the probe and arrow from
the rendered colors. The expected oblique projection uses the explicit right (4, 3, 0) / 5
and up (−12, 16, 15) / 25 rows independently of the renderer. The expected XY displacement
is proportional to (gₓ, −gᵧ). The test checks the signed half-line, shaft width, wider head
on the forward end, mean transverse offset within half a pixel and tip within two pixels.
At a thin triangle tip the last covered pixel center may fall short. The marker centroid
allows 1.25 pixels for coverage and the shaft overlapping it in depth. Colors tolerate
one 8-bit channel step after GPU conversion. In the two XY cuts the expected pixel offsets
were (−6.487, +39.471) and (−39.471, +6.487). On Metal both tips reached 39.045 of
40 pixels along the predicted direction. Across all seven visible arrows the maximum
absolute mean transverse offset was 0.038 pixels rounded up.

[Additional views](../@app/test/matter/GravityProjectionTests.cpp) check positive X and Z
in a vertical cut and front view, and a horizontal cut sheared by half of Y. From (0, −4, 1)
the positive X body covers the entire glyph. All 141,120 pixels must match the view with
the glyph omitted. The calibration views are checked in memory. Only the two committed
configurations appear in the report.

## Cost of the comparison

Time the already built `.out/app/derivean-section-tests .out/app/section.png .out/app/front.png`
with `/usr/bin/time -l`. A single run before S05 took 0.36 s with 103,645,184 bytes maximum
resident set size on macOS arm64. Five runs including S05 took 0.56–0.61 s, median 0.57 s,
with at most 104,284,160 bytes resident. The S05 PNG was identical across all five runs.
The five earlier images matched the pre-S05 control. These are local whole-process timings including the shared graph, S04 inversions, GPU readback, pixel checks
and PNG writes. They do not measure a game frame or a single gravity query. The two
configurations each have 40 material volumes. A visible arrow and
its probe add 81 vertices, independent of the number of sources.
