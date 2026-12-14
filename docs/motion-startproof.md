# The unmixed planet at the start of motion

Use the [approved inventory](initial-controls.md#sensitivity-of-the-default-planet), four shells with
mass fractions qᵢ = (i/4)³, no empty margin, two workers and k = 0 of 14,415,511,680,000,000.
The [S07 equilibrium](../@simulation/src/initial-equilibrium/fn/Solve.cpp) sets the occupied matter. S08 with seed 42, amplitude
zero and support radius 3,000,000 m must reproduce those fields and the entire S04 state at each
point. Recover the S10 stage at the same instant, before a kick, drift or transport. All comparisons
below use each run's own tetrahedra, masses and energies.

## How to repeat the checks

After `mise run test-engine`, use the existing CPU study commands from the repository root.

```sh
.out/engine/derivean-engine-tests --initial-planet 4 0
.out/engine/derivean-engine-tests --initial-reference 8 0
for refinement in 0 1 2
do
    /usr/bin/time -l .out/engine/derivean-engine-tests --seeded-reference 4 "$refinement" 2 42 0
done
.out/engine/derivean-engine-tests --seeded-planet 4 0 2
.out/engine/derivean-engine-tests --seeded-planet 4 1 2
```

The regular engine check uses 80 points and runs the zero and default amplitudes. The two full
studies also check seed 0, seed 43, half amplitude, changes of support radius, worker count and
reverse completion order. See [the measured Fe response](seeded-evidence.md#choosing-the-perturbation).
The S07 study repeats the publication and changes composition, potential temperature and mass
one at a time. At four shells the default took 42 S06 pressure sweeps and 21 S07 iterations.
The S06 count records execution of the coverage calculation. S07 supplies the initial matter.

## Closed integrals for the selected shells

[Seager et al. §2, equations 1–3](credits.md#hydrostatic-equilibrium) give dm/dr = 4πr²ρ,
dp/dr = −Gmρ/r², m(0) = 0 and p(R) = 0. Only these spherical structure equations and boundary
conditions enter this check. [Benjelloun §4, equations 22–27](credits.md#equilibrium-of-condensed-mixtures)
give additive volumes, energies and entropy at common pressure and temperature for immiscible
constituents. The hot material uses the [S04 component laws](initial-reference.md#thermodynamic-reference).

[CheckColumn](../@engine/test/initial-planet/CheckColumn.cpp) reconstructs the spherical reference mesh
from the reported shell volumes and angular refinement. Group **the published masses** by the
number k of outer corners in that original geometry after checking the original vertex radii
against a common angular scale. The topology check below identifies each final tetrahedron.
Write b for the spherical outer radius in m, u = r/b, a = rᵢₙ/b, t = (u−a)/(1−a).
The radial coordinate assigned to the element is the affine interpolation of the vertex radii.
The volume fraction below t for k = 1 or 3 follows from similarity of tetrahedra. For k = 2,
the pair of outer barycentric coordinates sums to t. Integrating over the two free lengths t and
1−t gives normalized density 6t(1−t). Thus the cumulative fractions are

```text
F₁ = 1 − (1−t)³       F₂ = 3t² − 2t³       F₃ = t³
m(u) = enclosed kg at a + Σₖ Mₖ Fₖ(u)
I(f,z) = ∫[z,1] m(u) m′(u) f(u) / u⁴ du                    kg²
p(z) = p(1) + G I(1,z) / (4π b⁴)                            Pa
mean pressure in group k = p(1) + G I(Fₖ,a) / (4π b⁴)      Pa
binding energy of the spherical column = −Σ shells G I(u³,a) / b    J
```

Here Mₖ is the measured group mass. Exchanging the order of the pressure and volume integrals
gives the mean. For binding, adding dm at r costs −Gm dm/r. Expand the products into powers of u
and integrate term by term using `(1−z^(n+1))/(n+1)` or `−log z` for n = −1. Only k = 3 occurs at
the center, so m varies as u³ and the integrand is regular there. Use [100 decimal digits](credits.md#initial-mixing)
to limit cancellation in thin shells and 80 bisections for the half-mass radius (width ≤ 2⁻⁸⁰).
This independent primitive checks the pressure at each face and at half the shell mass and
the spherical binding. Evaluate S04 at the integrated mean pressure of each group and the
prescribed entropy. Check every point mass against this density times its original volume
and sum the corresponding specific energies with the actual mass weights. The [thermodynamic
reference](initial-reference.md#thermodynamic-reference) allows 10⁻⁶ K at half mass, 10⁻⁶ kg/m³
for density and 0.001 J/kg for shell energy per unit mass. Every inner interface must admit
an S04 state, including the center.

Check each shell's component masses against its input shares using the
[projection tolerance](../@simulation/src/hydrostatic-geometry/constant/LayerVolumeTolerance.hpp)
δ = 2⁻⁴⁰. The relative integral allowance 10⁻¹² + 4δ combines the solver tolerance with projection
allowances for m, dm, radial scale and accumulation. Use the same factor times the absolute
spherical binding for the radial virial calculated with the **integrated** means and original volumes.

At 200 points on `73be47d6`, the maximum density discrepancy was 7.19 × 10⁻¹⁰ kg/m³. The
binding was −1.68695883714 × 10³² J. The radial virial was −6.606 × 10¹⁵ J or −3.916 × 10⁻¹⁷
of the absolute binding. On `45c33794` the assigned means differed from the primitive by at
most 0.06577 Pa. Using recovered pressures instead gave −6.798 × 10¹⁹ J or −4.030 × 10⁻¹³.
These figures describe the radial calculation before spatial relaxation.

## Projection onto the occupied mesh

[CheckProjection](../@engine/test/initial-planet/CheckProjection.cpp) compares two vertex maps
numbered by first occurrence of each coordinate triple. Every corner in original storage order
must retain its vertex number. Each point must retain its layer. Compare the published fields,
relaxation count and layer totals in `occupied` with a fresh S07 solve. At zero margin the
spatial index must match the coordinate extrema and largest element span of the final vertices.
Sum the point volumes and energies at 100 digits. Allow δ times layer volume and δ times the sum of
absolute energy contributions. The radius is (3 ΣV / 4π)^(1/3) from the **occupied** volumes.
Integrate the center of mass by assigning a quarter of each tetrahedron's mass to each vertex.
Allow a shift per axis of δ times this radius, the projection budget expressed in metres.

Check recovered pressure against `pressurePascalsByPoint` to 0.05 Pa and entropy against the
input to 10⁻⁹ J/(kg K). At 200 points on `73be47d6` the discrepancies were at most 0.00315 Pa
and 4.78 × 10⁻¹¹ J/(kg K) before spatial relaxation. Reverse-order exact sums gave
1.52290335 × 10²⁴ kg Fe and 3.55344115 × 10²⁴ kg Mg₂SiO₄ to the digits shown.
Recompute the maximum volume force residual using the published pressure and gravity loads
in the same mass projection. The bare gravity integrals belong to the separate field check.

## Comparison to a continuous sphere

Use the [independent pressure integration](initial-reference.md#pressure-as-independent-variable).
In the [reference implementation](../@simulation/test/initial-reference/Profile.cpp) set
`path = pressurePath({})` and call `matchMass(path, 5.0763445e24, 170.e9, resolution)`.
The initial pressure and final radius, internal energy U and spherical binding W are the
quantities below. Changing the resolution from 256 to 512 to 1024 gave radius increments
0.05324 and 0.00661 m and central pressure increments 2132 and 268 Pa. Use the same input with
`initialEquilibrium::solve({}, shells, 0, 0)` to read each selected column's radial values.

| Calculation | R (km) | Center (GPa) | U (10³¹ J) | W (10³² J) |
| --- | ---: | ---: | ---: | ---: |
| S06, 4 shells | 6295.579 | 155.52310 | 1.808637 | −1.679599 |
| S07, 2 shells | 6257.052 | 153.40431 | 1.841568 | −1.678520 |
| S07, 4 shells | 6307.098 | 157.86175 | 1.842492 | −1.686959 |
| S07, 8 shells | 6323.547 | 159.44506 | 1.856413 | −1.691622 |
| S07, 16 shells | 6326.317 | 159.92916 | 1.864172 | −1.693325 |
| Pressure integration, 1024 | 6330.314 | 160.08073 | 1.866243 | −1.693853 |

The old four-shell start used the S06 row. The radius shortfall fell from 34.736 to 23.217 km
and the central pressure shortfall from 4.558 to 2.219 GPa. On 200 points, changing Fe from
30% to 31% gave 6289.244 km and 159.68158 GPa. Raising potential temperature by 100 K alone
increased U by 8.29484 × 10²⁹ J. Removing 10% of each component alone gave 143.66941 GPa.

For each projected tetrahedron compare `occupiedPoint(path.isentrope, pressurePascalsByPoint[i])`
to `recoverMaterialStates` on its assembled fields. At four shells the largest absolute differences
were 1.56 × 10⁻¹⁰ K, 2.64 × 10⁻¹¹ kg/m³, 2.28 × 10⁻⁷ J/kg and 1.54 × 10⁻¹³ in either
component's liquid mass fraction. These measurements check recovery at common pressures.
The integration shares the component laws, including the uncertain silicate continuation
above 136 GPa. It supplies no experimental validation of this extrapolation.

## Motion on the physical mesh

For the isolated body at zero velocity, take the position moment of the
[Euler–Poisson momentum equation](credits.md#isolated-gravitational-field)
(Mullen et al. §2.1, equations 3, 6 and 11). Integrating the pressure term by parts gives
3∫p dV with a free surface. Summing opposite Newtonian pair forces dotted into their positions
counts each pair potential once, including pairs in the same tetrahedron. Thus

```text
∫ x · a dm = 3 Σ pᵢ Vᵢ + W = D     J
```

[Rest](../@engine/test/seeded-planet/Rest.cpp) forms the left side from actual S10 corner
accelerations. Both x and a are affine inside a tetrahedron. The mean barycentric products are
1/10 on the diagonal and 1/20 elsewhere by direct simplex integration. For f = x · a this gives
`(4 f(centroid) + mean f(vertices))/5`. Multiply by the point mass and sum. W uses the moving
source integral on these supports. The general and [accelerated S04 roots](motion-state.md)
each allow 0.05 Pa and 10⁻⁶ K. Require the moment identity within 10⁻¹⁰ times
`3 Σ pᵢ Vᵢ + |W|`, leaving room for the [mass solve](motion-balance.md) and geometric sums.
This compares two evaluations of D. D itself can be nonzero. A separate local regression rejects
a peak as large as free fall at the equivalent spherical surface, GM/R². This coarse scale cannot
establish hydrostatic equilibrium.

For the broken revision `d9fb4ded`, add the same stage measurement in the zero-amplitude branch of
`measure` after `inspect`, using the clock above. Omit the identity check between the old stored
static S05 mechanics and the new S10 stage. Use S10 W in both measurements. On `45c33794` the
stored and recomputed S10 mechanics agree bit for bit. The two pressure terms were
1.64760696319 × 10³² J and 1.68695883714 × 10³² J respectively. The old surface scale was
8.54841 m/s² and the new one 8.51722 m/s². Indices below are zero-based point/corner.

| Revision | Points | D (J) | D / abs(W) | Peak (m/s²) | At | Peak tangential (m/s²) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| d9fb4ded | 200 | −2.52362 × 10³⁰ | −0.0150858 | 15.98891 | 142/3 | 4.89291 |
| 45c33794 | 200 | +7.12569 × 10²⁹ | +0.00424190 | 0.64920 | 82/3 | 0.35814 |
| d9fb4ded | 800 | −3.14374 × 10³⁰ | −0.0187234 | 15.15847 | 658/3 | 2.62816 |
| 45c33794 | 800 | +6.46091 × 10²⁸ | +0.000383138 | 0.59439 | 658/3 | 0.20778 |
| d9fb4ded | 3200 | −3.19546 × 10³⁰ | −0.0190255 | 14.80789 | 2629/3 | 1.46637 |
| 45c33794 | 3200 | +6.19744 × 10²⁷ | +0.0000367387 | 0.76867 | 2629/3 | 0.23206 |

All three old meshes fail the local check. The improved global virial coexists with a local
tangential error. The finest mesh here has a larger peak than the middle one. The radial integral
cannot certify the 3D forces, and an instantaneous measurement cannot establish stability over time.

On the shared macOS arm64 host, release builds with the focused test entry point gave these single
runs. The first time is the S08 initialization alone. The process time and peak resident memory
include recovery, the second gravity evaluation and reporting. The broken run exits after the
peak check. Host load varied between runs.

| Points | Initialization old / new (s) | Wall old / new (s) | Peak old / new (bytes) |
| ---: | ---: | ---: | ---: |
| 200 | 1.128 / 1.657 | 2.00 / 3.36 | 5832704 / 4538368 |
| 800 | 8.912 / 5.303 | 17.49 / 10.28 | 8929280 / 6619136 |
| 3200 | 63.644 / 38.009 | 118.56 / 68.93 | 19431424 / 11730944 |

## Gravity and rejection at publication

[Gravity.cpp](../@engine/test/seeded-planet/Gravity.cpp) rebuilds the moving-source integral from
the committed S08 fields. All masses, binding energy and volume mechanics must match bit for bit.
Also compare to static S05 on the same sources using the [compact-element checks](motion-gravity.md#local-checks).
Allow 5 × 10⁻⁶ of the absolute static binding, 2 × 10⁻⁴ of each static force norm and
10⁻⁴ of that norm times the largest centroid-to-corner distance for torque, plus 2 × 10⁻¹⁴
relative for each self energy. The two mutual quadratures differ. On 80 points the old equality
test compared −1.6708847995222357 × 10³² J to −1.6708846727733212 × 10³² J.
The absolute relative differences for seed 42 at amplitude 0.01 were

| Points | Binding | Peak force | Peak scaled torque |
| ---: | ---: | ---: | ---: |
| 80 | 7.586 × 10⁻⁸ | 1.804 × 10⁻⁵ | 3.601 × 10⁻⁶ |
| 200 | 1.177 × 10⁻⁹ | 2.220 × 10⁻⁵ | 1.243 × 10⁻⁵ |
| 800 | 3.115 × 10⁻⁸ | 7.084 × 10⁻⁵ | 2.315 × 10⁻⁵ |

The 80-point S08 check on `0e187f25` compares the largest relative volume residual
(0.067051399972673537) with the largest corner residual (0.19031115451300842). Each corner
uses the norm of its own projected gravity acceleration as denominator, except for the central
node which uses GM/R². The larger residual sets the test threshold. Revision 2 was published
at equality. The adjacent lower binary64 value 0.1903111545130084 rejected point 5 corner 1
before exchange and preserved revision 2. In a separate
three-shell case with seed 8, amplitude 1 and L = 3000 km, point 2 in shell 0 had
1.549503713209307 × 10¹⁸ m³ and 6.383323738176030 × 10²⁸ J after exchange. S04 found
no occupied solution in [10.4 Pa, 170 GPa]. The Day Time sample at revision 3 survived.
