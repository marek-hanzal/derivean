# Two temperatures at the same iron mass

Run `mise run test-sections` and open `.out/app/section.hydrostatic.png`. Read across each row
from the exposed surface to the XY cut and the five probes. Compare A through D between
rows, then check E at the same position in vacuum. For the same comparison with four
times as many surface triangles, run the already built test target separately.

```sh
.out/app/derivean-section-tests --hydrostatic-refined .out/app/section.hydrostatic-refined.png
```

## Source of the observations

The [report](../@app/test/matter/hydrostatic/Report.cpp) runs the two pure Fe
[controls](../@simulation/test/hydrostatic-thermal/ThermalInput.hpp) through
[`initializePlanet`](../@engine/src/hydrostatic/fn/InitializePlanet.hpp) in independent empty stores.
Each starts with 10²² kg, one isotherm, four shells spaced uniformly in the cube root of
enclosed mass fraction, a 4 GPa starting pressure, a 128-sweep cap and relative tolerance
10⁻¹². The index has zero extra margin. Both stores publish at zero elapsed seconds.
The controls have no seed and define no desktop inventory. The temperature difference
compares two initial conditions, with no elapsed heating time.

[Readings](../@app/test/matter/hydrostatic/Readings.cpp) move the accepted S04 inverse
results into a thermal view over the published fields. S05 retains the same field
identity. A through D use S01 point queries at 0, 3/8, 5/8 and 7/8 of the local distance
to the surface along +X. The check requires one probe per shell in order. Density comes
from local mass and occupied volume. Pressure, temperature and liquid mass fraction
come from the corresponding recovered material state. A samples the central tetrahedron.
Its finite-volume pressure differs from the central boundary value of the
[radial calculation](hydrostatic.md#material-refinement). D still has positive pressure.
The free face has zero applied pressure. E has no material state.

| Fe temperature | Sweeps | A pressure (MPa) | D pressure (MPa) | A density (kg/m³) | D density (kg/m³) | Liquid mass fraction A–D |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,500 K | 8 | 3,608.697 | 757.037 | 7,711.785 | 7,530.572 | 0 |
| 2,400 K | 9 | 3,093.361 | 645.426 | 6,904.672 | 6,653.352 | 1 |

Each gravity magnitude uses all three components from S05. The table arrows use the
sign of the X component at four decimal places. They require the transverse norm to
fit within half of the last digit, 0.00005 m/s². At A, require the full magnitude
to be at most 10⁻¹² m/s², as in the [spatial check](../@simulation/test/hydrostatic-spatial/FieldChecks.hpp).
The regression samples the same field at X = ±1 m. Both readings would display as zero
but must fail the center test. The console retains the components.
E is 184 pixels to the right of the origin, at (1,104, 0, 0) km in both images.
The [S05 arrow](gravity-rendering.md) projects its measured acceleration, with a
common scale per pair that gives 40 pixels at the cooler exterior probe. The rendering
scale does not advance time. At 800 tetrahedra E reads 0.54760339 and 0.54763773 m/s².
At 3,200 it reads 0.54758905 and 0.54758612 m/s². Both differences fall below one
displayed digit. The small change even reverses sign with angular refinement.

## Three different distances

The radial solver reports its free boundary. Independently sum the actual S01
tetrahedron volumes with compensated addition and compute the equal-volume radius
`cbrt(3 V / (4 π))`. The per-shell relative volume budget of 2⁻⁴⁰ also bounds the
relative radius difference, since the cube root contracts small relative errors
around unity. Neither diagnostic supplies a vertex, a camera limit or a probe position.

For the local distances, bisect the S01 occupancy query from the center to known
vacuum along each normalized direction until the bracket reaches adjacent binary64
distances. This assumes a filled, convex control. It cannot locate multiple crossings
in disconnected matter. X and Y are the positive Cartesian basis vectors in the cut.

| T (K) | Surface triangles | Radial (km) | Equal volume (km) | X (km) | 2X + Y (km) | X + Y (km) | Y (km) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,500 | 80 | 680.475 | 680.475 | 711.867 | 668.265 | 675.444 | 711.867 |
| 2,400 | 80 | 708.314 | 708.314 | 740.990 | 695.604 | 703.077 | 740.990 |
| 1,500 | 320 | 680.475 | 680.475 | 688.329 | 679.421 | 679.145 | 688.329 |
| 2,400 | 320 | 708.314 | 708.314 | 716.489 | 707.217 | 706.929 | 716.489 |

At 80 triangles the cold body's X and 2X + Y distances differ by 43.60 km, more than
the 27.84 km thermal change in equal-volume radius. Comparing the **same directions**
gives local increases of 27.34–29.12 km. At 320 triangles the range narrows to
27.78–28.16 km. The actual faces have a common shape within each pair. Consequently
the ratio of the two local distances must equal the ratio of equal-volume radii.
The regression allows 32 binary64 epsilons for the normalized rays, face intersection,
two volume sums, cube roots and ratios near one. Phase and equal-mass comparisons
allow eight epsilons of the mass for component rounding and compensated summation.
These are numerical checks for this mesh. [Material data and limitations](hydrostatic-evidence.md)
and [radial refinement](hydrostatic.md#material-refinement) address different errors.

## Rendering and readback

The orthographic camera looks toward the origin from the [S05 direction](gravity-rendering.md)
(9, −12, 20) with Z up. The cut is at Z = 0 m with +X right, +Y up, the negative Z
material exposed and the normal pointing toward +Z. One scale covers all four views.
Divide the greatest distance to any occupied corner of either body by 123.5 pixels and
round up to a whole kilometre per pixel. Both resolutions yield 6 km per pixel.
The 265 × 265 surface view spans 1,590 km with twice that depth. The 393 × 265 section
includes the exterior probe. Odd dimensions put the origin on a pixel center.
[Compile-time checks](../@app/test/matter/hydrostatic/Layout.hpp) keep the 3D viewport
(columns 52–316) and the cut (317–709) disjoint in each row.

Production [opaque projection](../@render/src/section/fn/ProjectThermalSurface.cpp)
and [gravity section](../@render/src/section/fn/ProjectGravity.cpp) consume the same
temperature projection. Depth selects the nearest visible S01 facets. The isothermal
cut is uniform because all exposed volumes have the same temperature and cut normal.
The letters mark point locations. No color encodes pressure or phase.

The [S04 optical model](thermal-rendering.md#emissivity-illumination-and-exposure)
uses [CIE S 017:2020](credits.md#thermal-surface-rendering) 17-24-005, 008, 012,
063 note 1 and 064 for Planck radiance, directional emissivity, the grey body,
diffuse reflection and reflectance. CIE 018:2019 Table 6 supplies the observer and
ICC A.7–8 the display transform. The [S05 light](../@app/test/matter/GravityReport.hpp)
points toward (0, −1, 1) at 2,400 W/m² per linear channel at normal incidence. The
half-response stays at 400 W/(m² sr). Illumination changes no stored energy.

[Watanabe et al. (2003)](credits.md#thermal-surface-rendering), §§2, 3.1 and 4.1,
Fig. 2, Eq. 1 with wavelength in nm and Tables I–II, measured normal emission near
melting at 1,808 K. The visible fits at 650 nm give 0.37379 for liquid Fe and 0.34823
for solid Fe. Combined relative standard uncertainties are 6.26% and 6.60%.
Both views keep the S04 grey emissivity of 0.37. This is a fixed optical assumption.
The measurements do not calibrate broadband emission at either test temperature or at
the pressures of the cut. For a sensitivity check vary only the emissivity in the
[S04 optical checks](../@app/test/matter/ThermalProjectionTests.cpp). The S06 unlit
8-bit red, green and blue values on Metal were (51, 14, 0) and (245, 153, 62).

[Pixel checks](../@app/test/matter/hydrostatic/Pixels.cpp) inspect the downloaded image.

- The cut must match the positive Z thermal color at four occupied pixel centers
  16 rows below the labels, and show background in vacuum. S01 is queried again at
  the pixel centers. The unlit 3D emission must occur in the corresponding viewport.
  Allow one 8-bit channel step for conversion. The [arrow check](gravity-rendering.md#gpu-evidence)
  verifies the exterior marker, direction, length and shape.
- In the cut, follow pixel centers by integer steps (1, 0), (2, 1), (1, 1) and (0, 1).
  In 3D, test both signs of both screen axes. Independently project the S01 tetrahedron
  edges onto right (4, 3, 0)/5 and up (−12, 16, 15)/25. Interpolate each crossing of
  the perpendicular coordinate through zero and retain the farthest crossing on the ray.
- The S01 distance must lie between the last covered pixel center and its empty
  successor. The midpoint tolerance is half the step length, including √5/2 pixels
  on the 2X + Y ray. All 16 brackets per report passed. Across both resolutions
  the largest absolute midpoint differences were 0.777 pixels in section and
  0.480 pixels in 3D, rounded upward. This tests the displayed extent on selected
  rays. It cannot certify every subpixel edge or a different geometry.

## Local cost

On macOS arm64 with Metal, use `/usr/bin/time -l` on
`.out/app/derivean-section-tests .out/app/section.png .out/app/front.png`
or on the separate refined command above. Times include process startup and PNG
output. The standard command also renders the six previous images. Three-run
medians and maximum resident sizes use decimal MB. The refined times are single runs.

| Workload | Seconds | Maximum resident MB |
| --- | ---: | ---: |
| Six previous images | 0.56 | 107.25 |
| Seven images with sequential S06 initializations | 7.50 | 107.10 |
| Same seven images with two workers | 4.03 | 111.94 |
| Refined pair, sequential | 44.47 | 113.43 |
| Same refined pair with two workers | 22.54 | 122.99 |

The two-worker comparison uses one thread per store including the caller. The PNGs
agreed byte for byte before and after the scheduling change. With the final common
kilometre scale and extra pixel checks, seven images took 4.14 s and 112.03 MB.
The refined report took 25.76 s and 122.63 MB during a concurrent engine build and
test. S06 observations, projection, readback and PNG writing alone took 46–47 ms
for the standard pair and 63 ms for the refined pair. Most time goes to building
and verifying the two initial states. These timings do not predict frame time.

| Tetrahedra per body | Relative force limit | Largest residual at 1,500 K | Largest residual at 2,400 K |
| ---: | ---: | ---: | ---: |
| 800 | 1/6 | 0.16026349 | 0.16033681 |
| 3,200 | 1/12 | 0.08116285 | 0.08120383 |

The [balance](../@simulation/src/hydrostatic-balance/fn/Balance.cpp) checks the
norm of the net force relative to each tetrahedron's own gravitational load before
publication. The image comparison cannot substitute for that check.
