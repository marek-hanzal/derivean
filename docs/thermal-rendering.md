# Thermal surface rendering

## From a committed point to a pixel

Run `mise run test-sections`. The [section target](../@app/test/matter/ThermalCycleReport.cpp) calls
[`runThermalCycle()`](thermodynamic-graph.md#reproducing-the-control) once. In
`.out/app/section.thermal.png`, read left to right across the initial, heated and cooled
revisions. Each column has a 3D view, a cut at Y = 0.5 m and a top view. The probe at
(0.37, 0.50, 0.61) m is in the heated layer. The log gives the point, pressure, temperature,
density, energy, volume and the masses and volumes of both phases per component.
The two liquid fractions divide total liquid mass and volume by their respective totals.
The cut, probe and projection must refer to the same immutable field object. An equal
revision number from another run is insufficient.

[`projectTemperatures`](../@render/src/section/fn/ThermalColor.cpp) reads the graph results
once per finite material point and rejects missing data or a condensed reference. The
projection retains only the original fields and derived display radiances. Empty space
contributes no vertices. This path has no writer for matter, energy or time. The desktop
still has no planet. The first planetary renderer can reuse the same radiance and color
functions for each exposed state.

[Orthographic projection](../@render/src/section/fn/ProjectThermalSurface.cpp) subtracts
the camera center in metres before conversion to binary32. The camera looks from
(1, −2, 0.7) relative to the center, with Z up. The top view looks from positive Z with Y
up. Both span 2 m in depth. Each front-facing triangle of the S01 tetrahedra carries one
color. The [opaque pass](../@render/src/opaque/fn/DrawOpaqueSurfaces.cpp) draws into
disjoint viewports with a shared D32 attachment, nearest depth winning, blending off.
This resolves covered faces in the camera direction. A section intentionally exposes
the interior on the requested side of the plane. Subpixel detail, equal rounded depths,
a camera inside matter and planetary geometry are outside this metre-scale check.
A 1440 × 900 depth target needs 5,184,000 bytes before driver padding. The CPU projection
stores three doubles per point and each submitted triangle has three 28-byte vertices.

## Visible radiance

[Planck’s law, SI constants and the CIE observer](credits.md#thermal-surface-rendering)
give the radiance along a ray in vacuum. For wavelength λ in m and temperature T in K,

```text
Bλ = (2 h c² / λ⁵) / (exp(h c / (λ k T)) − 1)     W/(m³ sr)
(X, Y, Z) = Σ Bλ (x̄, ȳ, z̄) Δλ                     W/(m² sr)
```

Use the 95 tabulated samples from 360 to 830 nm inclusive, Δλ = 5 × 10⁻⁹ m. The
matching functions are dimensionless. The D65 matrix in [ICC A.7](credits.md#thermal-surface-rendering)
changes basis while preserving the radiance scale. These signed channel coordinates
are observer weighted. Their sum has no interpretation as heat flux. There is no
luminous efficacy factor, hemispheric factor or normalization to each sample's peak.

The [independent calculation](../@simulation/test/material/BlackbodyReference.py) uses
the frequency form, the Jacobian c/λ² and all 471 rows of the original observer. To
repeat, download the [CIE CSV](https://files.cie.co.at/Publications-datasets/CIE_xyz_1931_2deg.csv)
under `.out/` and run `python3 @simulation/test/material/BlackbodyReference.py .out/CIE_xyz_1931_2deg.csv`.
It verifies the SHA-256 from the CIE metadata and compares 2, 5 and 10 nm sums to 1 nm.
The observer is nominal. This checks integration and units independently of the Fe optics.

| T (K) | 1 nm signed linear channels (W/(m² sr)) | 5 nm result in the same units |
| ---: | --- | --- |
| 1,300 | 3.511278, 0.290202, −0.078235 | 3.511280, 0.290203, −0.078235 |
| 1,811 | 515.061718, 108.544666, −3.167359 | 515.061589, 108.544946, −3.167396 |
| 2,400 | 11614.7124, 4063.9417, 618.6510 | 11614.7056, 4063.9512, 618.6510 |

At 1,811 K the analytic fit previously gave 505.8365 red and 112.1718 green. The
[CPU checks](../@simulation/test/MaterialPropertiesTests.cpp) allow 20 parts per million
of the strongest channel at the 800–6,500 K probes. The largest observed 5 nm error there
is 12.3 parts per million. Peak scaling remains meaningful at blue's zero crossing.
At 300 K the red error reaches 1.45% at only 1.1 × 10⁻²³ W/(m² sr). This rounds to zero
emission on the test display. Extreme temperatures can exceed numerical range.
The checked path rejects missing, nonpositive, nonfinite or unrepresentable results.
`computeBlackbodyLinearRgb` retains standalone nonnegative output and its black fallback.

## Emissivity, illumination and exposure

[Watanabe et al.](credits.md#thermal-surface-rendering) used 99.99 mass % Fe at 1,808 K,
atmospheric pressure, in argon with 10% hydrogen. Evaluating their visible-band cubic
at 650 nm gives 0.37379 for liquid Fe and 0.34823 for solid Fe. Their combined relative
standard uncertainties for the visible measurements are 6.26% and 6.60%, respectively.
Use ε = 0.37, rounded from the liquid fit, as a single grey, diffuse, opaque surface
assumption to isolate heating. This ignores spectral, directional, phase and pressure
dependence. It cannot establish optical properties at 10 GPa, in mixtures, in transparent
silicate or on an oxidized surface. The imposed transfer and fixed volumes are a
[control](thermodynamic-graph.md#reproducing-the-control). Calibration beyond this
range remains open for [#468](https://github.com/marek-hanzal/derivean/issues/468).

For an independent check [Cezairliyan and McClure](credits.md#thermal-surface-rendering)
measured 13 strips of 99.95% Fe in atmospheric argon, 653 nm effective wavelength
and 10 nm bandwidth. Their melting plateau averaged 1,670.3 K in radiance temperature
on IPTS-68, with 0.8 K standard deviation and estimated total error within ±6 K.
Solving Bλ(Tᵣ) = 0.37 Bλ(1808 K) at 653 nm gives 1,671.62 K. The difference of
1.32 K is within that error for this one red-band comparison. This treats the band as
monochromatic and ignores temperature-scale differences.

The fixed white test light points toward (0, −1, 1) from the sample. Its normal-incidence
irradiance E is 400 W/m² per linear channel. For unit outward normal n and light direction l,
combine signed blackbody coordinates B and neutral Lambertian reflection in linear space.

```text
L = ε B + (1 − ε) E max(0, n · l) / π
display = max(0, L) / (400 W/(m² sr) + max(0, Lred, Lgreen, Lblue))
```

The diffuse energy split assumes absorptance ε and zero transmission. The +X face has
zero incident term. The top and front receive 56.72 W/(m² sr) of reflected light per
channel. This directional lighting omits cast shadows, interreflection and specular
reflection. The common response places a 400 W/(m² sr) peak at half scale and keeps
a bright surface's channel ratios after gamut clipping. Apply ICC A.8 once before the
UNORM target. There is no thermal tint based on a phase name.

[Optical checks](../@app/test/matter/ThermalProjectionTests.cpp) vary ε alone at 1,811 K.
The unlit 8-bit triples are (125, 59, 0), (154, 74, 0) and (189, 92, 0) for 0.20, 0.37 and
0.80. With the fixed light the 0.37 front gives (166, 108, 83). The optical fixture uses
separate 1,300 K and 2,400 K color probes on S01 geometry. Its GPU readback allows one
quantization step and checks both triangle orders under the cover. The cycle uses only
its own computed temperatures. The heated unlit red channel must differ by more than
the two one-step readback allowances from both other states.
