# Incomplete mixing at year zero

[S08](https://github.com/marek-hanzal/derivean/issues/472) allows points
at the same depth in a hot planet to start with different compositions.
The [S07 scenario](initial-planet.md) supplies the whole inventory.
The seed selects the regions and amounts for paired exchanges. The component
energies travel with those masses.

## What survives a giant impact

[Deng et al. (2019)](credits.md#initial-mixing) model two **differentiated**
bodies, each with a 30% iron core and 70% dunite mantle by mass. Their
meshless finite mass calculations use ANEOS/M-ANEOS. The initial surface is
near 2000 K. Table 1 evaluates the outcomes at least 40 hours after impact.

| Run | Collision | Impact speed / escape speed | Fraction of upper mantle silicate from the target |
| ---: | --- | ---: | ---: |
| 5 | Canonical | 1.00 | 0.81 |
| 13 | Hit and run | 1.20 | 0.79 |

[Figure 1b](https://arxiv.org/pdf/1904.02407v1#page=18) cuts through run 13.
Panels c and d average over spherical shells in both runs. The target fraction
falls towards the surface as more impactor silicate remains in the outer mantle.
The entropy rise near an enclosed mass of 0.7 M⊕ corresponds by mass to
roughly 1000 km depth in today's mantle (p. 4). That depth locates a radial
transition. The fractions above identify the parent body of the silicate.
Neither quantity gives a lateral length or a metallic Fe mass fraction.

Extended Data Fig. 2 compares run 13 at about 500,000 and two million
particles. The authors report similar composition profiles and greater
pressure fluctuations and core melting at lower resolution. This checks one
calculation. There are no experimental error bars for the lateral contrast
of dispersed Fe in our [dry, unsegregated body](initial-evidence.md).
We take only the possibility of incomplete mixing from this study.

## Reproducible choices

[Salmon et al. (2011)](credits.md#initial-mixing), equations 2–3, replace a
sequence of state updates with a direct evaluation, first `xₙ = b(n)` and
then `xₙ = bₖ(n)`. Section 5.1 permits counters built from stable application
identities. The [region, purpose, attempt and version](seeded-region.md)
identify a draw independently of the worker evaluating it. The seed supplies
the 64-bit key. Philox4×32-10 permutes the 128-bit counter in ten rounds
for that key. The one-to-one property applies to entire blocks at fixed key.
Individual words can repeat.

The [region tests](../@simulation/test/initial-mixing-regions/RegionsTests.cpp)
check all four output words against [Random123](credits.md#initial-mixing)
for all bits clear, all bits set and a counter and key from the hexadecimal
digits of π. The independent calculation below reproduced all three vectors
exactly. These checks cover integer arithmetic. Spatial isotropy, repeatability
of floating-point sums and physical accuracy need separate checks.

## Choosing the perturbation

The [regional settings](seeded-region.md) are game choices. We want several
distinguishable areas at the selected resolution with a small disturbance
to the [original pressure profile](initial-planet.md). No observations set
the number of regions, their size, the reduction towards the free surface
or the exchange strength.

The [four-shell control](motion-startproof.md#spatial-relaxation-at-fixed-composition-and-entropy)
at refinement zero has 200 tetrahedra and occupied volume V = 1.05230 × 10²¹ m³.
Its equal-volume radius is 6310 km and the side of a cube of mean point
volume is `(V/200)^(1/3)` = 1739 km. The default support radius L = 3000 km
lies between these scales, about 1.72 such cube sides or 0.48 radii.

For one isolated center at distance d ≤ L, write `h = (1 − (d/L)²)²`.
Before averaging and depth weighting, the magnitude `h/(1 + h)` peaks at
1/2. It falls to 1/4 at `d = L √(1 − 1/√3)`, about 1950 km at the default.
Doubling L doubles that distance. In the actual body 64 contributions can
reinforce or cancel. The [four-point rule](credits.md#initial-mixing) of
Hammer, Marlowe and Stroud samples their combined weight within each
tetrahedron. It can miss narrow regions. The spatial scale of the final
composition must be measured independently.

At amplitude 0.01 a point can offer less than 1% of its available donor
component. Applying the [32/33 bound](seeded-region.md#spatial-and-mass-scales)
to S07's 30/70 mixture bounds the Fe change between −0.291 and +0.679
percentage points before rounding. This keeps both components present.
The [S07 composition control](initial-graph.md#default-graph-and-sensitivity)
changes the whole inventory and recomputes the geometry. Its pressure
margin cannot certify a local exchange at fixed volume. The [material
checks](seeded-region.md#material-checks) test the effect of the depth
weighting separately and illustrate the limits near a phase boundary.

Keep the seed, grid and L fixed and halve a nonzero amplitude. In exact
arithmetic every offer halves. The ratio of the two totals stays fixed,
so each point's Fe change halves and the mass-weighted variance of the Fe
fraction in an initially homogeneous shell falls by a factor of four.
Equilibrium pressure, temperature and phase shares can respond nonlinearly.
Run `.out/engine/derivean-engine-tests --seeded-planet 4 0 2` after
`mise run test-engine` to compare the [published samples](seeded-checks.md).
The study also halves and doubles L at the original amplitude. Compare
the composition differences at the same locations and over separation in
metres. Broader support changes overlap and the relative amounts available
on each side. It need not increase variance.

The mass-weighted Fe mean on the relaxed 200-point mesh was 0.3. The
measured variances below use the actual point masses at k = 0, L = 3000 km.
The zero-amplitude control preserves the S07 matter and S04 states exactly.

| Revision | Points | Seed 42, 0.01 | Seed 42, 0.005 | Seed 43, 0.01 |
| --- | ---: | ---: | ---: | ---: |
| `b3591be5`, relaxed | 200 | 6.69565 × 10⁻⁸ | 1.67391 × 10⁻⁸ | 1.42462 × 10⁻⁷ |
| `45c33794`, before relaxation | 200 | 6.10618 × 10⁻⁸ | 1.52655 × 10⁻⁸ | 1.36620 × 10⁻⁷ |
| `45c33794`, before relaxation | 800 | 7.92536 × 10⁻⁸ | 1.98134 × 10⁻⁸ | 1.92439 × 10⁻⁷ |

The [equal-depth study](seeded-checks.md#equal-depth-observations) samples
point 196 at (5639288.737, 1879762.912, 805612.677) m, 1 m below the face.
With seed 42, pressure rose from 14.64321977 GPa without exchange
to 14.64421862 GPa at 0.005 and 14.64521747 GPa at 0.01.
Seed 43 at 0.01 gave 14.64218531 GPa. The temperature at zero amplitude
was 2842.96564 K. Local responses use the component energies carried by
the exchange.

### Sensitivity to volume averaging

An independent calculation of the proposals at `cb936f31` isolates the
four-point approximation. That calculation assumed a single density
per shell. Its error ratios describe the earlier geometry. The [current
construction](motion-startproof.md#closed-integrals-for-the-selected-shells)
assigns up to three density groups per shell before relaxation.
The final volumes can vary even within one group. To reproduce the
earlier calculation, use seed 42, amplitude 0.01 and the four S07
densities from the [volume check](#a-volume-check-independent-of-the-seed).
Reconstruct each shell volume as `M Δq / ρ` and use the [80-face partition](hydrostatic-geometry.md#partition).
Keep these 800 points, their masses, depth factors and region centers fixed.

1. Split each tetrahedron at the midpoint of its longest edge, keeping
   the other two vertices. Apply n levels of subdivision. For ties within
   10⁻¹² relative length, take the first edge in vertex index order to
   suppress roundoff differences. Each child inherits the vertex order
   with one endpoint replaced by the midpoint.
2. Average the regional weight over all `4 × 2^n` equally weighted samples
   per original point. Form both lists of offers. Scale the larger total
   down proportionally to match the smaller. Each point offers only one
   component, so its Fe fraction change x(n) is the resulting offer divided
   by point mass, negative for Fe donors. This bypasses pair matching.
3. Use `R(y) = √(Σ mᵢ yᵢ² / Σ mᵢ)` across the original points. All entries
   below are dimensionless Fe mass fractions. At n = 0 use the original rule.
   The global mean is conserved, so R(x(0)) can be compared directly to
   the square root of the study's whole-planet variance.

| L (km) | R(x(0)) | R(x(0) − x(8)) | R(x(6) − x(8)) |
| ---: | ---: | ---: | ---: |
| 1500 | 2.440 × 10⁻⁴ | 2.002 × 10⁻⁵ | 2.536 × 10⁻⁷ |
| 3000 | 2.784 × 10⁻⁴ | 5.127 × 10⁻⁶ | 5.378 × 10⁻⁸ |
| 6000 | 1.376 × 10⁻⁴ | 2.615 × 10⁻⁷ | 3.618 × 10⁻⁹ |

At 3000 km the difference from the refined estimate is 1.84% of the
composition signal. Halving L raises that ratio to 8.20%. Doubling L
reduces it to 0.19% but roughly halves the signal. This tradeoff motivates
the default on this grid. The last column checks the reference resolution.
It gives no rigorous error bound. The [regional quadrature check](seeded-region.md#scale-of-the-resolved-signal)
measures the preference before depth weighting. Here the comparison includes
depth weighting and the two supply limits, before rounding, energy transfer
or material recovery.

For a spatial check against the [section probes](seeded-display.md#geometry-and-point-queries)
at `ae41e946`, find each probe's tetrahedron by its four barycentric
coordinates. Use n = 0 and L = 3000 km. The computed Fe change at probe B
is +5.72038 × 10¹⁸ kg for seed 42 and −7.56894 × 10¹⁷ kg for seed 43.
Both probes and both seeds reproduce the reported Fe percentages to six
decimal places. This checks the mapping to occupied matter independently
of the rendering and of the order in which offers are paired.

## Why two points can respond differently

[Benjelloun, §4, equations 22–23](credits.md#equilibrium-of-condensed-mixtures)
give additive volume and internal energy for immiscible constituents in
equilibrium at fixed composition. Use these relations separately at each
endpoint of the construction. They supply no transport law between endpoints.

Consider two points initially at the same pressure, temperature and phase
shares in one [S07 shell](hydrostatic-geometry.md). Let A trade δm kg of
Fe for the same mass of silicate from B. Write u in J/kg and v in m³/kg
for the source component properties, including all occupied phases. If A kept the
old pressure, temperature and phase shares, its new mixture would require

```text
ΔU = δm (u_silicate − u_Fe)    J
ΔV = δm (v_silicate − v_Fe)    m³
```

The exchange delivers exactly this energy change in real arithmetic. The
occupied volume stays fixed. When the two specific volumes differ, the old
state cannot satisfy both constraints. For sources at different depths even
the incoming specific energy can differ from its local counterpart.
[S04 recovery](mixture.md#recovering-pressure-and-temperature) determines
pressure, temperature and phase shares from the resulting kilograms, joules
and volume. The original entropy constraint ends with the S07 construction.

Adding a constant c to every specific energy of one component changes each
point's stored energy by c times its kilograms of that component. Transferring
the same offset with the component preserves this identity after exchange.
This is why a local change in signed joules alone cannot diagnose heating.

### A volume check independent of the seed

At `21698ff3`, run `mise run test` followed by
`.out/simulation/simulation-tests --only initialPlanet --verbose`. Take
the [default four-shell samples](../@simulation/test/initial-planet/Profile.cpp)
at enclosed mass fraction q. Sum each component's two reported volume
fractions to get φ. For component mass fraction w and point density ρ,
`v = φ/(ρ w)`. The table shows the innermost and outermost samples.

| q | ρ (kg/m³) | φ for Fe | v for Fe (cm³/kg) | v for silicate (cm³/kg) |
| ---: | ---: | ---: | ---: | ---: |
| 0.0078125 | 6106.63 | 0.167707 | 91.54 | 194.70 |
| 0.7109375 | 4423.80 | 0.164800 | 124.18 | 269.71 |

Replacing 1 g of Fe per kg of mixture with silicate from the same shell
would require an extra 0.103 and 0.146 cm³ per kg respectively at the
old state. Reversing the exchange reverses the sign. This unit perturbation
illustrates the volume constraint using S04 properties. It specifies no
exchange amplitude or measured material uncertainty.

## Consequences for terrain

The exchange leaves the mass distribution, density, gravity and surface
geometry unchanged to numerical precision. A pressure difference can disturb
the initial mechanical balance even when both points remain at rest. The
temperature and phase response belongs to the actual material. A section
can expose an interior difference that the opaque surface hides.

The [material limits](initial-evidence.md#where-the-material-laws-apply)
still apply to every occupied point, including the outermost ones. No
vacuum face supplies a sample. Passing recovery on a coarse grid gives no
guarantee for the unresolved surface layer. The initial distribution also
gives no prediction of melt persistence, later displacement or relief.
After initialization only the published matter can carry these differences
into the physical evolution.
