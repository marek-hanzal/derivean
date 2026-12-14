# Native voxel materials

[The native grid](voxel-grid.md) supplies the areas of true exposed matter associated with
an occupied voxel. The projection uses the complete list for the voxel, regardless of which
faces the camera can see. Each source point refers to the same immutable S01 fields as the
S04 states. The live path reads the validated material column from the committed snapshot.
The graph path accepts a committed thermodynamic reading over the same fields. A matching
revision number from a different field object is insufficient.

## One texture and one representative source

Each S01 point is uniform. S04 resolves the volumes of its components and their phases
while leaving their positions within the point unresolved. For an exposed point with area
*A*, attribute *A × (Vsolid + Vliquid) / Σ(Vsolid + Vliquid)* to each component, in m².
Normalizing by the resolved phase sum gives a pure component the full area even if the
S04 solve leaves a numerical residual against the geometric volume. This is a display
approximation for the surface area of an unresolved mixture. Sum those shares over all
exposed points. The largest estimated area wins. Areas within 32 binary64 epsilons of
the largest, relative to that area, tie by the smaller stable S04 component key. This
roundoff allowance is below the resolution of the projected area.

For the winning component, score each distinct S04 temperature and liquid
volume fraction as a candidate. For each exposed patch, take the larger of
its relative temperature difference and its absolute liquid volume fraction
difference from the candidate. Divide the temperature difference by the lower
of the two temperatures. Measure both differences in units of one [binary32
input epsilon](../@render/src/voxel-material/constant/AppearancePrecision.hpp),
about 2.92 × 10⁻⁴ K at 2450 K and 1.19 × 10⁻⁷ in fraction.

A patch contributes its full projected component area up to one input step.
Over the next step that contribution decreases linearly to zero. A change
in normalized distance can change support by at most that change times
the patch area. Each candidate compares directly with the exposed patches.
This bounds the reach of the score and keeps a chain of intermediate
readings from extending it. The score uses each point's original temperature
and liquid volume fraction.

Choose the largest support. Supports within one binary32 epsilon of that
maximum, relative to the maximum, are comparable at display precision.
Among them choose the lowest temperature, then the smallest liquid volume
fraction. This fixes the winning optical state across ties between distinct
states. Choose its actual source from the comparable candidates that give it
full weight within the same unit-scale precision. Prefer the largest
individual projected component area among those equivalent readings. Apply
the existing area roundoff allowance to individual areas and use temperature,
liquid volume fraction and point index in ascending order for remaining ties.
Dividing either side of an exact tie between distinct states preserves the
same optical winner.

Project and hash the representative's full S04 values. Rounding in the
nonlinear temperature conversion can move individual channels across a
texel boundary. On macOS arm64, independently recovered half masses at
2450.0000225440563 K and 1 GPa gave red channel values of 5223.45703125 and
5223.45654296875 W/(m² sr). Their joint area still outweighs the 2200 K patch.
The [phase-change regression](../@app/test/voxel-replay/MaterialSubdivision.cpp)
also recovers 30% iron and 70% forsterite by mass near half melt at 10 GPa.
The edge control gives the hot material 0.75 voxel faces of projected area,
the cool material 0.875 and a nearby melt fraction 0.3125. A binary64 step
in one child's liquid fraction preserves the hot group's advantage.
The S04 values remain available at their original precision. A point with no
true exposed contribution supplies neither color nor emission. A thin minority
layer can disappear in the voxel image while remaining in the S01 query and cut.

The result contains the source point, component key, temperature and liquid volume
fraction for display diagnostics. The texture has two linear four-channel binary32
texels. The first contains diffuse reflectance and roughness. The second contains
signed S04 emission in W/(m² sr) and dimensionless gloss. All planes of the voxel
reference the same texture without interpolation across texels. The content identifier
hashes the eight canonical channel values in texel order, independent of atlas position,
camera, light, origin and revision number. Use complete texture equality for texture
sharing. The identifier is a compact diagnostic and can collide.

## Material appearance

The diffuse, roughness and gloss endpoints are art choices. Solid iron uses a cool
neutral tone, and solid forsterite an olive tone. The liquid endpoints are darker,
smoother and glossier. A component without an authored profile uses neutral endpoints.
Interpolate the endpoints by the selected component's actual liquid volume fraction.
At fixed temperature and composition, changing that fraction from zero to one gives
the stated endpoints with the halfway values at a fraction of 0.5. Constant texels
describe the uniform projected material. Geometry and lighting supply all variation
within a face.

| Component | State | Linear diffuse channels | Roughness | Gloss | Grey emissivity |
|---|---|---|---:|---:|---:|
| Iron | Solid | 0.25, 0.27, 0.30 | 0.62 | 0.25 | 0.35 |
| Iron | Liquid | 0.19, 0.21, 0.24 | 0.18 | 0.55 | 0.37 |
| Forsterite | Solid | 0.25, 0.30, 0.15 | 0.83 | 0.08 | 0.50 |
| Forsterite | Liquid | 0.14, 0.18, 0.08 | 0.26 | 0.32 | 0.50 |
| Neutral | Solid | 0.22, 0.22, 0.22 | 0.75 | 0.12 | 0.50 |
| Neutral | Liquid | 0.17, 0.17, 0.17 | 0.24 | 0.38 | 0.50 |

Use the [S04 Planck and CIE observer projection](thermal-rendering.md#visible-radiance)
for the selected point's temperature and multiply by the interpolated grey emissivity.
The two iron endpoints round the near-melting 650 nm anchors described in
[S04 thermal rendering](thermal-rendering.md#emissivity-illumination-and-exposure).
Forsterite and unspecified components use the existing planet display assumption of
[0.5](initial-evidence.md#optical-comparison). Applying these grey numbers to all
viewing directions, visible wavelengths, pressures and temperatures is a display
approximation. The palette and gloss coefficients describe reflected display light
independently of grey emissivity. They are uncalibrated for polished iron and
transparent or textured silicates. At 2,400 K the S04 red channel is about
11,614.71 W/(m² sr) for a blackbody. A 0.50 grey surface supplies about 5,807.35
before exposure. At the same temperature a 0.35 or 0.37 grey surface instead
supplies 4,065.15 or 4,297.44 in the same units. This is a sensitivity to the
optical assumptions at fixed matter. Emission requires no incident light and
never transfers energy from the simulated state.

[Credits](credits.md#native-voxel-materials) list the texture identifier and optical references.
