# Self-gravity during material motion

## Field and work

[Motion gravity](../@simulation/src/motion-gravity/fn/EvaluateMotionGravity.cpp) assembles the [S05 field](gravity.md) from every tetrahedron of the candidate, including material beyond any working region. It keeps that immutable handle with both the volume mechanics and the four corner forces. Movement, a change in partition or a change in mass requires a fresh integration. A revision number alone cannot establish identity. S01 owns the validity and disjointness of the supports.

Use the [isolated Newtonian potential](credits.md#isolated-gravitational-field), zero at infinity, with the nominal [CODATA value](credits.md#physical-constants-and-blackbody-color) of G = 6.67430 × 10⁻¹¹ m³ kg⁻¹ s⁻². Its standard uncertainty 0.00015 × 10⁻¹¹ scales the physical force and energy together. It supplies no numerical tolerance. This assumes weak fields, nonrelativistic motion and no external gravity. Density on each moving support is the S01 component sum divided by the current volume. Affine momentum and internal energy gradients are admissible. As in [S05](spatial-gravity.md), a component mass gradient rejects assembly. A material element with initially constant density undergoing one affine deformation retains constant density in that element since the Jacobian is constant. Distinct elements can have different densities.

Let Xᵢ be a tetrahedron's four corner positions in m, Nᵢ the barycentric coordinates, x = Σ Nᵢ Xᵢ, and dm its conserved material mass element in kg. During a drift the same Nᵢ identify the material. From [Moon et al., equations 1–2 and Mullen et al., equations 1–6, 11](credits.md#isolated-gravitational-field),

- U = −G/2 ∫∫ dm dm′ / |x′−x| = ½ ∫ Φ dm, in J.
- Fᵢ = −∂U/∂Xᵢ = ∫ Nᵢ g dm, in N. The two differentiated arguments of the symmetric integral give equal contributions.
- Σ Fᵢ gives the force on this volume. Σ (Xᵢ−c) × Fᵢ gives the couple about its S01 centroid c, in N m. The self term vanishes in both by exchange of x and x′. It remains in each individual corner force because a shape change can do work. Keep the resultant of the mutual terms separate when reporting volume mechanics. Otherwise a 10⁻²⁴ N distant attraction can round away beside opposing 10⁻⁴ N self loads.
- The power is ∫ v·g dm = Σ Vᵢ·Fᵢ in W for the affine velocity v = Σ Nᵢ Vᵢ. A centroid force and a torque alone lose the work of symmetric strain.

[Mullen et al., equations 57–59](https://arxiv.org/pdf/2012.01340#page=8) require the same mass motion in continuity and gravitational work and an average field over the step. Their discrete identity uses Eulerian face fluxes. For linear Lagrangian corner trajectories the corresponding integral is Σ ΔXᵢ · ∫₀¹ Fᵢ(s) ds. It equals U(start) − U(end) for the full isolated system. A trapezoid uses the two actual endpoint loads and the same corner displacements as the drift. This has a time quadrature error, measurable against the independently evaluated change of potential. Repeat the work on each shorter drift after a split. The gravitational energy already includes each unordered pair and each self term once. Keep it separate from heat. No residual energy or force is redistributed.

## Moving source integral

[The source kernel](../@simulation/src/motion-gravity-kernel/fn/SourceMoment.cpp) differentiates the [homogeneous polyhedron integral](credits.md#gravity-of-one-uniform-tetrahedron) at fixed mass. For a fixed receiving point q let y = x−q, r = |y|, I = ∫ᵥ 1/r dV and J = I/V. In material coordinates the derivative is the mean of −Nᵢ y/r³. Integration by parts gives

    ∂J/∂Xᵢ = (Σ_faces n ∫face Nᵢ/r dA − I ∇Nᵢ) / V.

J is in m⁻¹ and its derivative in m⁻². The last term accounts for the change of density. A sphere of radius ε excised at the probe contributes at most O(ε) to the boundary integral. For an outward normal n, h = n·y and H = ∫face 1/r dA, the divergence of y/r gives I = Σ hH/2. This uses the outward sign in the [S05 derivation](gravity-kernel.md), including the correction to the sign between Periyandy and Bevis equations 10–11.

Write t for an oriented unit edge tangent and b = t × n for the outward in-plane normal. The same edge logarithm and signed solid angle Ω as S05 give H = Σ (b·y) ∫edge ds/r − hΩ. The first face moment M = ∫face y/r dA follows by integrating the in-plane gradient of r,

    M = h n H + Σ_edges b ∫edge r ds.
    ∫edge r ds = ([s r]lower,upper + d² ∫edge ds/r) / 2.

Here s = t·y and d is the distance from the probe to the edge line. With d > 0 the inverse-distance integral is the difference of asinh(s/d) at the endpoints. Away from the segment use the equivalent logarithm of the ratio of the sum of endpoint distances plus and minus edge length. The code uses log1p when the excess exceeds 1% of the length to avoid a nearly singular subtraction. At d = 0 the two products involving the singular logarithm have zero limits. Evaluate the signed solid angle with the unnormalised determinant and two-argument arctangent in [Jacobson et al., equation 6](credits.md#gravity-of-one-uniform-tetrahedron). An exactly coplanar probe has hΩ = 0.

For a face vertex a, ∫face Nᵢ/r dA = Nᵢ(a) H + ∇Nᵢ·(M − (a−q)H). The opposite coordinate vanishes on the face. Two projections and the sum H determine the other three. This integrates the continuous source even when the receiving and emitting volumes touch. For a receiving quadrature point, multiply J by −G times the two mass factors for the energy. Multiply the derivatives by the positive product for the source loads. Apply their opposite sum at the receiving point through its four basis weights.

[Self interaction](../@simulation/src/motion-gravity-interaction/fn/SelfInteraction.cpp) differentiates the same ten apex potentials as [S05](gravity-interaction.md#self-energy-of-a-uniform-tetrahedron), derived from [Beck, equation 1.186](credits.md#independent-volume-integration). Each term is −Gm²J/10. Each difference corner Xᵢ−Xⱼ contributes the derivative to i and the opposite to j. In a vertex term, moving the probe supplies the reaction at the apex. No pair of coincident point masses is sampled.

## Order selection

[Mutual integration](../@simulation/src/motion-gravity-interaction/fn/MutualInteraction.cpp) uses one differentiable approximation to the energy of each unordered pair. A discontinuous change of quadrature can create an artificial work impulse. Put A and B equal to each body's mean squared distance of its four corners from its centroid. Let D be the squared centroid separation. The following ratios are dimensionless.

| Coordinate | Lower limit | Upper limit | Below | Above |
| --- | ---: | ---: | --- | --- |
| A/(A+B) | 0.42 | 0.58 | Sample A, integrate B analytically | Sample B, integrate A analytically |
| D/(A+B) | 0.65 | 1.05 | Order 14, 236 volume nodes | Order 8, 46 volume nodes |
| D/(A+B) | 4 | 6 | Analytic source with the preceding choices | Order 5 product, 14 × 14 sites |

Use [Zhang, Cui and Liu, §4.2, pp. 94–95](https://lsec.cc.ac.cn/~tcui/myinfo/paper/quad.pdf#page=6) for the two positive, normalized volume rules and the [S05 Witherden–Vincent rule](credits.md#gravity-of-pairs-of-finite-volumes) for the distant product. Within each transition use s equal to the coordinate's fractional position in the band, w = s²(3−2s) and U = U₀ + w(U₁−U₀). Differentiating gives (1−w)F₀ + wF₁ − (U₁−U₀)∇w with ∇w = 6s(1−s)∇s. The derivative of A with respect to a corner is half the corner's arm, and that of D is half the directed centroid displacement away from the other body. These scalar weights preserve invariance under translation and rotation and homogeneity of degree −1 in length. The product rule resolves the two finite supports with central attractions between quadrature sites.

The bands are numerical choices. Sample the smaller target because the field on it usually varies less. A band around equal size avoids an orientation jump. Near neighbours require higher order even when their centres are well apart. A corner's squared radius is at most three times its body's mean squared radius because the four arms sum to zero. At D ≥ 6(A+B) the interiors of the two enclosing balls are disjoint. The product has full weight only at that scale. The transition starts earlier for cost. On a control mesh built directly from the four uniform S06 shells, moving the product band inward to 2.4–3.6 raised the maximum 800-volume relative force discrepancy against S05 from 7.11 × 10⁻⁵ to 1.65 × 10⁻⁴. Using only the order-five receiver rule with an analytic source in both directions took 81 ms on 200 volumes but gave 0.00603 m/s² maximum acceleration discrepancy. Order eight alone took 265 ms and gave 0.00116 m/s². The tighter near rule resolves more of the wall and edge variation.

These are observed discrepancies for compact elements. There is no uniform relative guarantee near cancellation, at arbitrarily thin contacts or for arbitrary shapes. Reject invalid columns, unsupported gradients, nonnormal volume, V ≤ 10⁻⁶ times the cube of the longest edge, unresolved energy or nonfinite loads. The shape guard keeps the inverse normalized volume below 10⁶, limiting amplification of ordinary roundoff in a volume division to roughly 2.3 × 10⁻¹⁰ of the unscaled terms. Spatial accuracy requires a separate check. The 200 and 800 S06 control grids had minimum ratios 0.0218 and 0.0183. Highly flattened elements outside the measured range need further spatial verification. The separate static S05 slender and contact rules compute resultants alone. Their output cannot supply all four loads.

For example, reflect a right tetrahedron of legs 1 m, 1 m and h across its base at z = 0. Put 1,000 kg below and 3,000 kg above. At h = 1, 0.10, 0.05, 0.02 and 0.01 m, the vertical force relative to static S05 changed by −2.44 × 10⁻⁵, −8.57 × 10⁻⁵, +3.70 × 10⁻⁴, +0.00417 and +0.00736. Thin contacting sheets can therefore have appreciable force error even with good conservation. A different limit occurs when a distant interaction falls below a local corner's rounding unit. The reported resultant still resolves the attraction. An individual summed corner force can lose that increment.

## Local checks

[MotionGravityTests](../@simulation/test/motion-gravity/MotionGravityTests.cpp) covers the four-corner integral, static S05 comparison and source identity. The normalized barycentric moments of powers a, b, c, d are 6a!b!c!d!/(a+b+c+d+3)! by successive integrations. The largest relative discrepancy over all 680 monomials of degree 14 was 2.11 × 10⁻¹⁵. The 10⁻¹³ allowance covers the 236 additions and rounded products. A single tetrahedron under shear checks the corner load against the static self energy derivative.

For two reflected unit tetrahedra use gaps 0, 0.5, 1, 1.875 and 4 m. These cover contact, both distance transitions and the product rule. At equal size the receiver coordinate is 0.5. Reflection makes the two quadrature energies equal up to rounding, so the derivative of the receiver weight contributes no measurable force.

To isolate receiver selection keep the bases in contact at z = 0 and scale all lower legs by s = 0.75, 0.875, 1.125 and 1.25. The masses remain 1,000 and 3,000 kg. Then A/(A+B) = s²/(1+s²) takes values 0.3600, 0.4336, 0.5586 and 0.6098. The outer two cases select opposite receivers. The inner two exercise the weight derivative on either side of equal size. D/(A+B) stays below 0.23, so the order-14 rule has full weight throughout.

For each of the nine pairs displace one apex at a time in z. Compare the negative central energy difference divided by the displacement span at spacings 2⁻¹⁴ and 2⁻¹⁵ m and against that apex's corner force. In units of G m₁ m₂/(1 m)² the second-order truncation scale for unit legs is 3.73 × 10⁻⁹ at the coarser displacement and rounding in the energy difference is of order 10⁻¹⁰. The two derivative estimates differed by at most 1.18 × 10⁻⁹ and the force differed from the finer estimate by at most 3.81 × 10⁻¹⁰. Allow 5 × 10⁻⁹. Omitting the receiver weight derivative increased the four affected force discrepancies to 1.34–2.77 × 10⁻⁶. Reversing the receiver choice failed the static S05 force comparison at both outer sizes.

Translation, rotation and uniform dilation have exact integral identities (ΣF = 0, Σ X × F = 0 and Σ X·F = U). The allowance of 10⁻¹³ in the corresponding units covers summation and vertex projections. The self term uses 2 × 10⁻¹⁴ for its ten apex terms.

Static S05 uses a different mutual quadrature. Allow 2 × 10⁻⁴ of its force magnitude, 10⁻⁴ of that magnitude times 1 m for the couple and 5 × 10⁻⁶ G m₁ m₂/(1 m) for energy. These budgets cover the measured compact-element discrepancies below and the pair comparison (2.45 × 10⁻⁵ force, 7.82 × 10⁻⁶ couple and 7.25 × 10⁻⁷ scaled energy or less). At a 10¹⁰ m gap the centroid law's leading finite-size correction is of order 10⁻²⁰ relative. Allow 10⁻¹³ for the site sum. The observed 2.0022899998 × 10⁻²⁴ N became zero when summing self loads into the reported resultant before the mutual force.

For the 1 kg [clock control](../@simulation/test/motion-reference-layers/ClockRounding.cpp) with corners at the origin and positive unit axes, U = −1.03359006844 × 10⁻¹⁰ J. The sum of the four force norms is 1.46088 × 10⁻¹⁰ N. Adding those vectors leaves 3.43 × 10⁻²⁷ N, while the separately accumulated mutual resultant is exactly zero. The fast test checks all three identities on the individual self loads. On the first third of 2⁻¹⁰ s, using the mutual resultant in the [unshared element equation](../@simulation/src/planet-motion-force/fn/MotionForces.cpp) gave zero gravitational impulse at common x velocities of 0, 1, 10⁴ and 10⁶ m/s. A separate check used central differences of the static self energy along all twelve coordinates. The maximum relative discrepancy of a component was 1.07 × 10⁻⁹ at 2⁻¹⁴ m and 2.12 × 10⁻¹⁰ at 2⁻¹⁵ m. The [face fan reference](#independent-corner-integrals) for target 0 with eight edge panels gave maximum relative vector discrepancies of 3.39 × 10⁻⁷, 2.84 × 10⁻⁸ and 2.57 × 10⁻⁹ for orders 21, 32 and 48.

## Fixed-shape comparison

The [study](../@simulation/test/motion-gravity/GravityStudy.hpp) uses identical immutable fields for motion and static S05. For a planet the separate driver calls the [production S08 initializer](../@engine/src/seeded-planet/fn/InitializePlanet.hpp) on four shells. This includes S07 verification. Only the published sample at step zero supplies fields. A failed initialization stops the comparison. The driver accepts the seed and mixing amplitude independently. The unperturbed control uses seed 42 and amplitude zero. The seeded cases use amplitude 0.01.

A separate historical control, labelled **uniform S06**, used the study driver at `4e2de407`. It projected each radial shell at a single density with `solveRadial` and `buildHydrostaticGeometry` before applying S08 transfers. The S07 column solve and stationary adjustment change the input geometry and masses. The earlier uniform-shell values remain useful for comparing numerical variants on fixed supports. A 200-volume check at `831bc14c` with seed 42 gave U(motion)/U(static) − 1 = +7.39258721 × 10⁻⁹ on uniform S06 and −1.17733834 × 10⁻⁹ on the S07 publication before stationary adjustment.

The table gives the signed ratio U(motion)/U(static) − 1 and the largest per-volume differences. The S07 + S08 rows use published fields after stationary adjustment at `29f61e19` for 200 volumes and `b524d013` for 800. Scale each force by its own static norm, each couple by that norm times the greatest centroid-to-corner distance. The acceleration column is absolute. Self energies agreed within 8.89 × 10⁻¹⁶ relative.

| Initial fields | Volumes | Energy | Force | Couple | Mean acceleration (m/s²) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Equal-volume sphere | 20 | −1.76 × 10⁻⁷ | 7.81 × 10⁻⁶ | 2.15 × 10⁻⁶ | 5.18 × 10⁻⁶ |
| Equal-volume sphere | 80 | −2.57 × 10⁻⁸ | 3.84 × 10⁻⁶ | 2.95 × 10⁻⁷ | 2.67 × 10⁻⁶ |
| S07 + S08, seed 42 | 200 | −1.49 × 10⁻⁸ | 2.62 × 10⁻⁵ | 1.09 × 10⁻⁵ | 9.13 × 10⁻⁵ |
| S07 + S08, seed 42 | 800 | +3.64 × 10⁻⁸ | 7.63 × 10⁻⁵ | 2.02 × 10⁻⁵ | 1.59 × 10⁻⁴ |
| Uniform S06, seed 42 | 200 | 7.39 × 10⁻⁹ | 2.22 × 10⁻⁵ | 1.22 × 10⁻⁵ | 9.21 × 10⁻⁵ |
| Uniform S06, seed 42 | 800 | 3.51 × 10⁻⁸ | 7.11 × 10⁻⁵ | 2.32 × 10⁻⁵ | 1.63 × 10⁻⁴ |
| Uniform S06, seed 42 | 3,200 | −6.17 × 10⁻⁹ | 6.28 × 10⁻⁵ | 1.14 × 10⁻⁵ | 1.22 × 10⁻⁴ |
| Uniform S06, two splits | 206 | 7.41 × 10⁻⁹ | 3.22 × 10⁻⁵ | 1.22 × 10⁻⁵ | 1.07 × 10⁻⁴ |
| Uniform S06, two splits | 806 | 3.51 × 10⁻⁸ | 7.32 × 10⁻⁵ | 2.32 × 10⁻⁵ | 1.63 × 10⁻⁴ |

The smooth sphere has 10²² kg, ρ = 4,000 kg/m³ and R = (3M/(4πρ))^(1/3). Integrating −Gm/r against the added mass gives [−3GM²/(5R)](credits.md#spherical-gravity-controls) = −4.75634309161 × 10²⁷ J. The faceted shape gives −4.73652529475 × 10²⁷ J with 20 tetrahedra and −4.75469673624 × 10²⁷ J with 80. The relative shape discrepancies of 0.00417 and 0.000346 dominate the mutual integration discrepancies.

For the uniform S06 control, use angular refinements 0, 1 and 2. No exchange and seed 43 gave the same initial gravity comparisons on 200 volumes because the exchange retains each total mass. For a partition sensitivity check at refinements 0 and 1, split source 3 and the one with smallest V/L³ (indices 29 and 83 respectively) in the unmixed inventory. Replace each corner in turn by the centroid to form four children, each with a quarter of its parent's total mass. The resulting minimum V/L³ values were 0.00546 and 0.00458.

For an isolated work check apply the prescribed path X(s) = X + s (X + (Y, 0, 0)), where Y is the original y coordinate and s runs from 0 to 0.001. Keep each mass fixed. This combines shear and dilation. On the 200-volume S07 + S08 fields the exchange U(start) − U(end) was −1.67785466 × 10²⁹ J. Relative to this exchange static S05 differed by +9.03 × 10⁻⁸. The corresponding 800-volume exchange was −1.68488745 × 10²⁹ J with a relative difference of +2.42 × 10⁻⁹. On both grids the motion work error fell from 4.00 × 10⁻⁷ on one panel to 9.99 × 10⁻⁸ on two. On 200 and 800 uniform S06 volumes U(start) − U(end) was −1.67128316 × 10²⁹ and −1.67747864 × 10²⁹ J. Relative to this exchange, the static S05 estimate differed by −3.51 × 10⁻⁷ and +9.82 × 10⁻⁷ respectively. Trapezoidal work on both spheres and both uniform S06 grids differed by 4.00 × 10⁻⁷ on one panel and 9.99 × 10⁻⁸ on two. The factor of four isolates the time quadrature error from the spatial approximation. The imposed path tests work without evolving pressure or changing the game clock.

## Resolution of short exchanges

At `b524d013` use the published 200-volume seed 42 input below, fixed partition and one accepted 10 s step. Take the next trial at 1/128 s. Follow [the drift](../@simulation/src/planet-motion-step/fn/TrialMotion.cpp) through `predictMiddle`, `pressureKick`, `displaceMatter`, `movedInventory` and `evaluateStage` before testing the balance. W is the signed sum of the reported gravitational work. Wₓ uses the same midpoint forces dotted into the differences of stored corner positions. R = U(start) − U(end) uses the reported endpoint energies. For Rₚ, add the signed 200 self and 19,900 pair energies at both endpoints into a single [integer accumulator](../@world/src/matter/fn/EndpointSum.hpp) before rounding. This retains the exact sum of the computed binary64 contributions. Keeping both words of the final [TwoSum](credits.md#geometry-and-numerical-methods) at each endpoint gave the same Rₚ here.

| Mixing amplitude | W (J) | W − R (J) | W − Wₓ (J) | Wₓ − Rₚ (J) | 0.001 Σ abs(Wᵢ) (J) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 2.44584015 × 10¹⁶ | 2.44584015 × 10¹⁶ | 3.74464 × 10¹⁵ | 2.30062 × 10¹⁶ | 2.93381 × 10¹⁴ |
| 0.01 | 1.10643159 × 10²¹ | 2.32619 × 10¹⁶ | −2.49524 × 10¹⁴ | 1.32492 × 10¹⁵ | 1.10914 × 10¹⁹ |

With zero amplitude both endpoint energies rounded to −1.6794207455682126 × 10³² J. Since 2¹⁰⁷ ≤ |U| < 2¹⁰⁸ J, the binary64 spacing is 2⁵⁵ J. Every possible R here is a multiple of that spacing. The minimum mismatch to W is 1.15704 × 10¹⁶ J, already 39 times the allowance. The maximum corner move was 2.54 × 10⁻⁷ m. Position rounding alone accounts for over twelve allowances. Even Rₚ was −2.29245 × 10¹⁵ J.

To separate the remaining sources, apply the trapezoid to the stored displacements for each interaction before assembly. On the zero-amplitude control, trapezoid work minus the summed release was +2.31274 × 10¹⁶ J for mutual interactions and −1.21221 × 10¹⁴ J for self terms. The total trapezoid work differed from Wₓ by only 2,248 J. This diagnoses loss within the individual energy evaluations. Agreement between time rules supplies no rigorous error bound. At this revision the unperturbed trial failed the work check and the perturbed one passed. The spacing of an endpoint energy is a resolution limit, never an allowance to accept unresolved work.

## Independent corner integrals

The [corner reference](../@simulation/test/motion-gravity/CornerReference.hpp) integrates Nᵢ g over one target using the [independent signed face fans](gravity-spheres.md#stored-shape-reference) for every source, including the target. For u,v,w on the unit cube take N = (u, (1−u)v, (1−u)(1−v)w, (1−u)(1−v)(1−w)) and normalized Jacobian 6(1−u)²(1−v). Compare [Boost.Math Gauss–Legendre](credits.md#crossing-slender-volumes) orders 14 and 21 on each axis with four and eight source edge panels respectively. On the uniform S06 control at step zero increasing orders 7 → 14 changed the resultant by 1.21 × 10¹⁵ N. The next refinement changed it by 2.21 × 10¹³ N. This is a convergence check, with no rigorous error bound.

All rows use S01 index 3. The published S07 + S08 control uses seed 42, amplitude 0.01 and step zero at `b524d013`. Its change from order 7 to 14 was 5.34 × 10¹⁴ N. The three uniform S06 rows follow a diagnostic trajectory of the 200-volume seed 42 control at commit `588e5bbf` with 1,441,551,168,000,000 root intervals (100 s each) and fixed partition. They use the actual masses and corners of every source at each private endpoint. The mass of volume 3 stayed 3.965894140625 × 10²¹ kg. The last row is the last valid candidate before S04 reached its pressure limit. This comparison checks the gravity input there. It cannot establish the validity of the material model or of a rejected later endpoint.

| Target | Reference force (N) | Refinement change (N) | Motion vs reference | Largest relative corner difference | Acceleration difference (m/s²) |
| --- | --- | ---: | ---: | ---: | ---: |
| Sphere, 20 | (−1.18342 × 10²⁰, 1.07 × 10¹², 3.09822 × 10²⁰) | 3.09 × 10¹³ | 4.84 × 10⁻⁶ | 1.83 × 10⁻⁵ | 3.21 × 10⁻⁶ |
| S07 + S08, 0 s | (6.87800 × 10²¹, 2.42137 × 10²¹, 1.27888 × 10²⁰) | 8.69 × 10¹² | 1.17 × 10⁻⁵ | 1.60 × 10⁻⁵ | 2.14 × 10⁻⁵ |
| Uniform S06, 0 s | (6.49783 × 10²¹, 2.48195 × 10²¹, −6.55 × 10⁴) | 2.21 × 10¹³ | 1.59 × 10⁻⁵ | 2.60 × 10⁻⁵ | 2.79 × 10⁻⁵ |
| Uniform S06, 100 s | (6.37909 × 10²¹, 2.47375 × 10²¹, −2.54234 × 10¹⁹) | 2.31 × 10¹³ | 1.79 × 10⁻⁵ | 2.67 × 10⁻⁵ | 3.09 × 10⁻⁵ |
| Uniform S06, 110.842439051583 s | (6.35863 × 10²¹, 2.47272 × 10²¹, −3.05283 × 10¹⁹) | 2.39 × 10¹³ | 1.83 × 10⁻⁵ | 2.70 × 10⁻⁵ | 3.15 × 10⁻⁵ |

At the last endpoint static S05 and motion differed by 1.11704 × 10¹⁷ N. The independent mean acceleration there was (1.60332943, 0.62349688, −0.00769772) m/s². Individual nearly zero transverse components in the symmetric controls are below the resolution of the reference. Use the vector norms.

## Deterministic pair batches

The [optional batch](../@simulation/src/planet-motion/fn/EvaluateMotionGravity.hpp) is a synchronous callback supplied by the caller. The calling thread schedules consecutive unordered pairs in groups of at most 4,096. A worker evaluates the existing integral from read-only source positions and masses and writes one slot. All callbacks finish before the caller reads the slots. Energy terms and both sets of four corner loads enter the compensated sums in the original S01 order, including self energies between rows. A batch can cross a row boundary. The 216-byte slots use at most 884,736 bytes on macOS arm64. The direct path allocates no slots.

The [engine queue](../@engine/src/work-queue/service/WorkQueue.hpp) permits one active batch. Initialization can dispatch during collection after the graph batch returns. A node already executing on that queue must use the direct call. A cancelled batch or worker failure produces no mechanics. The fast test reverses the order within each batch across 4,186 pairs of 92 volumes. It checks individual binary64 values including signed zeros and separately interrupts or fails the first batch.

To compare with serial traversal at `831bc14c`, keep its initial S07 column projection before stationary adjustment. Use four shells, refinements 0 through 2, no exchange, and the same immutable field for all four calls. The original source, the direct call at `b524d013`, and the one- and four-worker batches agreed on every output bit checked by [sameMotionGravity](../@simulation/test/motion-gravity/SameGravity.hpp). Each timing is one release trial on a shared Apple M3 Max. Times are elapsed/process CPU seconds, including field assembly. Peak resident size covers the process comparing the four results.

| Volumes | U (J) | Original | Direct | One worker | Four workers | Peak bytes |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | −1.6798331473979784 × 10³² | 0.350/0.347 | 0.342/0.338 | 0.365/0.349 | 0.116/0.373 | 5,079,040 |
| 800 | −1.6863127458299706 × 10³² | 2.165/2.094 | 2.408/2.056 | 2.612/2.133 | 0.876/2.524 | 6,569,984 |
| 3,200 | −1.6868968627251821 × 10³² | 26.81/16.31 | 36.37/16.61 | 25.11/16.63 | 11.63/20.56 | 15,187,968 |

A separate serial profile timed the 236-node, 46-node and 14 × 14 kernels around each call. Their elapsed contributions in seconds were (0.228, 0.130, 0), (1.079, 1.606, 0.153) and (8.768, 14.219, 3.567), in increasing grid size. Precomputing the 14 sites would cost another 336 bytes per volume. Alternating blocks of 4,096 product evaluations with the same arithmetic and checking every result gave 0.0986 versus 0.1006 CPU seconds on 800 volumes and 2.261 versus 2.044 on 3,200, excluding precomputation. This variant showed no consistent gain across grids and was omitted.

## Cost and reproducibility

The motion traversal evaluates N(N−1)/2 unordered pairs in S01 order, plus N self terms. It keeps O(N) space and no prior-field lookup. The coordinate and size bands above selected 2,465,444, 14,263,804 and 100,402,836 analytic probes for the mutual terms on the 200, 800 and 3,200 uniform S06 control grids. The same grids used 0, 221,178 and 4,573,964 product evaluations. Transition cases contribute to both counts. Self interaction adds 10 N probes.

Release macOS arm64, Apple M3 Max, one thread. In a separate alternating timing run against `940ea1ee`, preparing source orientation and inverse volume once per tetrahedron and sharing six ray dot products across explicitly unrolled face and edge loops in Clang reduced CPU time. The table gives process user time in seconds including uniform S06 setup. The first row is the median of three alternating trials. The other rows are single trials. These runs used unmixed initial fields. The recorded volume mechanics and all four loads compared byte for byte before and after the change on each grid and on the two spheres. The 17-digit energies matched. The independent corner checks also agreed to all printed digits after this change.

| Volumes | Evaluations per trial | Before (s) | After (s) |
| ---: | ---: | ---: | ---: |
| 200 | 2 | 0.84 | 0.72 |
| 800 | 1 | 2.58 | 2.15 |
| 3,200 | 1 | 19.41 | 16.42 |

Other workers on the machine affect wall time. For example, 3,200 volumes took 30.91 and 31.76 s elapsed with peak process resident sizes 6,455,296 and 6,488,064 bytes respectively. In this historical uniform S06 and sphere comparison the initial evaluation includes field assembly and excludes initialization. Peak resident size covers the entire process, including both methods and displaced states.

| Volumes | Motion (s) | Static S05 (s) | Peak resident (bytes) |
| ---: | ---: | ---: | ---: |
| 20 | 0.0110 | 0.0222 | 2,375,680 |
| 80 | 0.0935 | 0.0913 | 3,719,168 |
| 200 | 0.542 | 1.594 | 4,784,128 |
| 800 | 3.574 | 5.033 | 9,093,120 |

On the stationary 200-volume S07 + S08 sample the initial motion evaluation took 0.526 s and static S05 took 1.385 s. Including initialization and the work checks, the process took 13.73 s with peak resident size 6,045,696 bytes. On the stationary 800-volume sample motion took 2.565 s and static S05 took 4.167 s. Including initialization, work checks and a second pass comparing the direct and scheduled results, the process took 72.48 s with peak resident size 26,214,400 bytes. The one- and four-worker results matched direct integration bit for bit at both resolutions. The 3,200-volume uniform S06 comparison used only the initial field. Both evaluations with setup took 83.72 s elapsed and 42.37 s user time together, with peak resident size 20,578,304 bytes. Full trajectories incur multiple state evaluations. Per-evaluation timings cover the gravity calculation alone. They give no throughput guarantee for a complete interval or Windows x64.

Run `mise run test-core` for the short checks. To repeat the studies on macOS arm64 after that build, generate the simulation compilation database and compile a separate test driver under `.out`. The two independent reference sources are from the S05 tests. The S08 publication supplies initial fields only. The workers check compares direct evaluation, one worker and four workers on the exact same handle.

```sh
(cd @simulation && XMAKE_CONFIGDIR=../.out/simulation/xmake xmake project --kind=compile_commands --lsp=clangd ../.out/clangd/simulation)
boostInclude=$(python3 -c 'import json; arguments=json.load(open(".out/clangd/simulation/compile_commands.json"))[0]["arguments"]; print(arguments[arguments.index("-isystem")+1])')
cat > .out/motion-gravity.cpp <<'CPP'
#include "motion-gravity/CornerReference.hpp"
#include "motion-gravity/GravityStudy.hpp"
#include "motion-gravity/SameGravity.hpp"
#include "seeded-planet/fn/InitializePlanet.hpp"
#include <string>

namespace study = derivean::simulation::test::motionGravityStudy;

study::Fields planet(unsigned refinement, std::uint64_t seed, double amplitude) {
    namespace engine = derivean::engine;
    engine::WorkQueue workers{4};
    engine::seededPlanet::Store store;
    const auto limit = std::ldexp(1.0 / 3, -static_cast<int>(refinement));
    const auto start = engine::seededPlanet::initializePlanet(
        store, {}, workers, 1441551168000000, {}, 4, refinement, 0, limit, {seed, amplitude});
    if (!start) {
        throw std::runtime_error(start.error().reason);
    }
    if (!start->sample || start->sample != store.read() || start->sample->time.step != 0 ||
        !start->sample->matter || !start->sample->matter->fields || !start->mechanics.field ||
        start->sample->matter->fields != start->mechanics.field->fields) {
        throw std::runtime_error("Missing or unrelated initial sample");
    }
    return start->sample->matter->fields;
}

int main(int count, char** arguments) try {
    if (count != 3 && count != 5) {
        return 2;
    }
    const auto refinement = std::stoul(arguments[1]);
    const std::string mode = arguments[2];
    const auto fields = count == 3 ? study::sphere(refinement) :
        planet(refinement, std::stoull(arguments[3]), std::stod(arguments[4]));
    if (mode == "corners") {
        const auto initial = study::evaluate(fields);
        study::compareCorners<7, 14>(initial, 3);
        study::compareCorners<14, 21>(initial, 3);
    } else if (mode == "workers") {
        const auto direct = study::evaluate(fields);
        for (auto workerCount : {1U, 4U}) {
            derivean::engine::WorkQueue workers{workerCount};
            const auto scheduled = study::evaluate(fields, [&](std::size_t size, const auto& evaluate) {
                workers.runBatch(size, evaluate);
            });
            if (!derivean::simulation::test::sameMotionGravity(direct, scheduled)) {
                throw std::runtime_error("Worker results changed the gravity integrals");
            }
        }
    } else if (mode == "study" || mode == "initial") {
        study::measure(fields, mode == "study");
    } else {
        return 2;
    }
    return 0;
} catch (const std::exception& error) {
    std::fprintf(stderr, "%s\n", error.what());
    return 1;
}
CPP
clang++ -std=c++23 -O3 -I@world/src -I@simulation/src -I@simulation/test -I@engine/src \
    -isystem "$boostInclude" .out/motion-gravity.cpp \
    @simulation/test/gravity-spatial/GravityPartitionReference.cpp \
    @simulation/test/gravity-spheres/ShapeReference.cpp \
    -L.out/simulation/build/macosx/arm64/release -lderivean-simulation -lderivean-world \
    -o .out/motion-gravity
/usr/bin/time -lp .out/motion-gravity 0 study
/usr/bin/time -lp .out/motion-gravity 1 study
/usr/bin/time -lp .out/motion-gravity 0 study 42 0.01
/usr/bin/time -lp .out/motion-gravity 1 study 42 0.01
/usr/bin/time -lp .out/motion-gravity 2 initial 42 0.01
.out/motion-gravity 0 initial 42 0
.out/motion-gravity 0 initial 43 0.01
.out/motion-gravity 0 corners
.out/motion-gravity 0 corners 42 0.01
.out/motion-gravity 0 workers 42 0.01
```

For a moving endpoint call `compareCorners<14, 21>(candidate, 3)` with its exact `MotionGravity` in the test driver. The independent integral needs only each source's mass and four corners in S01 order. Reconstructing the initial field of the historical uniform S06 run this way matched its 200 masses and 800 positions exactly.
