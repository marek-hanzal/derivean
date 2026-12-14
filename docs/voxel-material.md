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

For the winning component, visit the distinct pairs of S04 temperature and
component liquid volume fraction *Vliquid / (Vsolid + Vliquid)* in ascending
temperature, then fraction. Compare each pair with the existing group
representatives in that order. Assign the area to the first representative
within 256 binary64 epsilons times its temperature and 64 binary64 epsilons
of absolute liquid volume fraction. An unmatched pair starts a new group
and remains its fixed representative. Comparing directly with that source
keeps an intermediate pair from joining groups across a wider interval.
At an identical pair, use the point with the largest contribution to that
pair, preferring the lower point index for this diagnostic. Use the existing
area roundoff allowance and the same temperature and fraction order for ties
between groups. Project and hash the winning representative's actual S04 values.

The temperature allowance is 1.39 × 10⁻¹⁰ K at 2450 K. Even at 1000 K it
covers twice the largest temperature discrepancy in the [S04 recovery
sweep](mixture.md#numerical-scope). The fraction allowance is 1.42 × 10⁻¹⁴
of the full fraction, over ten times the largest difference measured among
the independently recovered children of the initial planets in the voxel
replay (9.99 × 10⁻¹⁶). The allowance also covers the sum and division
of the phase volumes. These are display allowances for numerical equivalence
in the checked states. S04 retains and reports its own values. Near a rounding
boundary a representative's texture can change by a final binary32 rounding
bit. In the 2450.0000225440563 K iron control at 1 GPa, independently recovered
half masses straddle a red channel boundary. Their joint area still outweighs
the 2200 K patch. If a hotter point has no true exposed contribution, it
supplies neither a color nor emission. A thin minority layer can disappear
in the voxel image while remaining in the S01 query and cut.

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
