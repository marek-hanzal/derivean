# The dry planet at time zero

The [default scenario](initial-planet.md) has 0.85 times the reference Earth mass,
5.0763445 × 10²⁴ kg. Each row shows one initialization in three views. Read D
on the rim alongside the unlit view, then compare the four temperatures and phase
fractions with the cut. The second row changes only the potential temperature,
from 2,400 to 2,500 K at 0 Pa.
No heat transfer, seed, differentiation or desktop planet is involved.

## Reproduction

Build the separate section target with `mise run test-sections`. Run the following
from the repository root for the scenario defaults. A failure reports both rejected
inputs where applicable and writes no comparison. Use fresh output paths.

```sh
mkdir -p .out/display7
.out/app/derivean-section-tests --initial .out/display7/initial.png
.out/app/derivean-section-tests --initial-refined .out/display7/initial-refined.png
```

The optional `--mass-factor` multiplies the [original S07 mass](../@simulation/test/initial-planet/ControlInputs.hpp)
M = 5.97217 × 10²⁴ kg in both rows and marks the result as a diagnostic.
A factor of 0.85 reproduces the default mass. A factor of 0.88 selects a
comparison and 1 repeats the rejected original input. The factor always applies
to M. These controls leave the scenario and material laws untouched.

```sh
for view in initial initial-refined; do
  .out/app/derivean-section-tests "--$view" ".out/display7/diagnostic-0.85M-$view.png" --mass-factor 0.85
  .out/app/derivean-section-tests "--$view" ".out/display7/diagnostic-0.88M-$view.png" --mass-factor 0.88
done
# This negative control must exit with status 1 and leave no image at the fresh destination.
.out/app/derivean-section-tests --initial .out/display7/rejected.png --mass-factor 1
```

At each resolution all 31 lines of readings and every pixel outside the heading
matched the explicit 0.85 M run. The heading reads “Rok nula” for the default and
“Diagnostika” with a mass factor for an override. The mass label shows up to
eight significant digits from the sum of the two committed component masses.
These digits identify the input scale and carry no claim of measurement precision.

The [report](../@app/test/matter/initial-planet/Report.cpp) calls
[`initializePlanet`](../@engine/src/initial-planet/fn/InitializePlanet.hpp) in two
independent empty stores, one worker each including the caller. The requested inputs,
published sample identity, step zero and zero elapsed seconds must agree. Neither
row can stand in for the other. The four shells use uniform spacing in the cube root
of enclosed mass fraction, zero extra spatial margin and either 80 or 320 surface
triangles. The pre-publication [force limits](hydrostatic-balance.md) are 1/6 and
1/12 respectively. The two measured masses of each constituent must agree within
twice the relative 2⁻⁴⁰ projection allowance, one allowance per store.

## Observations

The [projection](../@app/test/matter/hydrostatic/Projection.cpp) retains the committed
S01 fields checked by S05 and moves the recovered S04 states into a single thermal
view. The [probes](../@app/test/matter/initial-planet/Readings.cpp), the depth-tested
[opaque surfaces](../@render/src/section/fn/ProjectThermalSurface.cpp) and the
[section polygons](../@render/src/section/fn/ProjectSection.cpp) all use this same
inventory. The drawn boundaries come from tetrahedra. The equal-volume radius uses
the compensated sum of their volumes, checked against S06 within the relative
shell-volume allowance. No layer receives a color from its index or phase name.

- A, B and C lie on +X at 0, 44 and 74 pixels from the origin. These are 0, 2,420
  and 4,070 km in both resolutions at 0.85 M and 0.88 M. D follows the last
  occupied distance along +X using the [S06 bisection](hydrostatic-rendering.md#three-different-distances).
  The positions must select shells 0 through 3 in order.
- Each value belongs to the containing finite volume. A reads the innermost
  tetrahedron at the origin. Its pressure differs from the central boundary estimate.
  D reads the outermost tetrahedron, still compressed. The free boundary has 0 Pa.
  The two row headings give the specified potential temperatures at that reference
  pressure. At four shells D cannot resolve a thin low-pressure surface layer.
- Divide the liquid mass of each component by that component's local mass. Check
  solid plus liquid mass against S01 to eight binary64 epsilons relative, as in the
  [thermal cycle](thermal-rendering.md). Check density and internal energy against
  the exact point inputs. The panel total is the internal energy of the 3D sample.
  The log reports the S05 gravitational term separately.

## Camera and light

All six views use one scale. Divide the largest distance to an occupied corner in
either row by 123.5 and round up to a multiple of 5,000 m/pixel. This gives
55 km/pixel for both masses and resolutions. Each 265 × 265 view spans 14,575 km.
The orthographic cameras look toward the origin from (−3, −4, 0) and (+1, 0, 0)
with Z up and twice the image span in depth. The XY cut exposes material below
Z = 0 m, with +X right, +Y up and normal +Z.

Use the [S04 thermal model](thermal-rendering.md) and its
[optical sources](credits.md#thermal-surface-rendering). CIE S 017:2020
17-24-005, 008, 012, 063 note 1 and 064 define vacuum Planck radiance, directional
emissivity, grey emission, Lambertian reflection and the energy split. CIE 018:2019
Table 6 supplies the observer. ICC A.7–8 supplies the color transform and encoding.

The [viewing conditions](../@app/test/matter/initial-planet/Layout.hpp) assume an
opaque diffuse grey surface with ε = 0.5. Equal weights on emission and reflection
are a test choice. The Fe and silicate laws supply no calibrated mixture emissivity,
scattering, transmission or pressure dependence. The first camera sees reflected
white test light toward −X, 600,000 W/m² per linear channel at normal incidence.
The second camera sees no direct reflection because every visible normal has
positive X. The cut normal is perpendicular to the light. The unlit disk is
uniform because the outer shell has one material temperature.

Set the display half-response to 100,000 W/(m² sr), near the strongest channel of
full diffuse reflection under this test light. This preserves headroom for the
hot interior. The first diagnostic exposure at 32,000 W/(m² sr) reached 251/255
in the central probes. With the final light and exposure, the largest sampled
channel is 243. No display quantity feeds back into the thermal calculation.

## Default planet and mass comparison

At 1 M the 2,400 and 2,500 K runs both reject shell q ∈ [0, 1/64] at its mass
midpoint q = 1/128. S04 lacks a silicate state above 170 GPa. The failing trials
reached 171.636 and 170.310 GPa at iterations five and six. These are intermediate
pressures. Neither run supplies a local temperature there or a committed image.

The first pair uses the default 0.85 M and the second is the 0.88 M comparison.
All rows use Fe and Mg₂SiO₄ mass fractions 0.30 and 0.70. Angular refinement
preserves the radial discretization. The two resolutions gave the same
displayed temperatures and phase fractions. Each entry under Fe or silicate refers to
the liquid fraction of that component by mass.

| Mass | Potential K | A K | A GPa | A Fe % | A silicate % | D K | D GPa | D silicate % | Equivalent radius km | Unlit 8-bit RGB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 0.85 M | 2,400 | 4,967.3 | 148.54 | 100 | 68.25 | 3,206.3 | 27.25 | 91.11 | 6,295.58 | 168, 124, 78 |
| 0.85 M | 2,500 | 5,001.0 | 147.21 | 100 | 84.00 | 3,306.5 | 26.96 | 94.30 | 6,312.46 | 177, 134, 87 |
| 0.88 M | 2,400 | 5,077.9 | 153.25 | 100 | 61.39 | 3,227.4 | 28.11 | 90.74 | 6,355.86 | 170, 126, 80 |
| 0.88 M | 2,500 | 5,044.3 | 151.82 | 100 | 83.86 | 3,328.4 | 27.82 | 93.91 | 6,372.81 | 179, 136, 89 |

At the default mass the warmer input raises the temperature in A by 33.67 K
and in D by 100.14 K. Internal energy increases by 8.13661 × 10²⁹ J. The
equivalent radius grows by 16.88 km, only 0.31 pixel. The cut shows the resolved
shells, while the numerical readouts carry the smaller differences. Angular
refinement moves D at 2,400 K from 6,586.01 to 6,368.24 km, far more than the
thermal change. Neither the facet shape nor four radial samples establish
physical accuracy.

At 0.88 M the warmer input gives **lower** local temperature at A alongside
lower pressure and more liquid silicate. The equivalent radius grows by 16.96 km.

### Pixel checks

The [readback](../@app/test/matter/initial-planet/Pixels.cpp) inspects the final image.

- On the positive horizontal ray in each view, the last covered pixel and its
  empty successor must bracket the [independent S06 limit](hydrostatic-rendering.md#rendering-and-readback).
  The camera right vectors are (4, −3, 0)/5 and (0, 1, 0). All 24 midpoint errors
  were below 0.434 pixel against a half-pixel bound.
- Check all unlit foreground pixels and four cut positions per row against S04
  emission within one 8-bit step. For D use one pixel inward from the rounded rim.
  Across the four PNGs 335,608 unlit pixels passed. The oblique view must show
  reflected light and the two unlit centers must differ by more than two steps
  in at least one channel. With only ε changed to 0.2 and 0.8 the 0.85 M,
  2,400 K unlit prediction changes to (125, 91, 56) and (188, 140, 89).
- For an independent check use the [1 nm reference](thermal-rendering.md#visible-radiance)
  with the logged probe temperatures. Apply ε = 0.5, the common half-response and
  ICC A.8, then round to 8 bits. The largest error in the 5 nm integral was
  4.69 parts per million of the strongest channel rounded upward. All 32 cut
  samples and eight unlit centers matched the 1 nm prediction exactly on Metal.

## Cost

Single macOS arm64 release runs on Metal with the 170 GPa silicate limit.
The 0.85 M rows use the default commands without a mass factor. Use
`/usr/bin/time -l` on each command after the build. Total time and peak resident
memory cover both stores, SDL startup and image output. S01 material columns
alone occupy 134,536 or 537,736 bytes per body as reported by
`materialStorageBytes`. These costs exclude gameplay.

| Mass | Volumes per body | Worst relative force residual | Pair initialization s | Probes through PNG ms | Total s | Peak RSS MB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.85 M | 800 | 0.161568 | 3.446 | 53 | 3.60 | 106.64 |
| 0.88 M | 800 | 0.161641 | 3.412 | 54 | 3.56 | 107.17 |
| 0.85 M | 3,200 | 0.082061 | 22.726 | 61 | 22.88 | 125.47 |
| 0.88 M | 3,200 | 0.082118 | 22.636 | 60 | 22.80 | 124.65 |
