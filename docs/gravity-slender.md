# Gravity of crossing slender volumes

[SlenderInteraction](../@simulation/src/gravity-slender/fn/SlenderInteraction.cpp) integrates the [mutual Newtonian interaction](gravity-interaction.md#resultants-for-mechanics) between two distinct uniform S01 tetrahedra. Each long edge defines a family of parallel line segments filling its own tetrahedron. Integrate along both segments exactly, then integrate over the two remaining coordinates of each volume. A slender source keeps its entire finite cross section. The same integral gives both forces, both centroid couples and the mutual energy.

## Geometry and applicability

Choose the longest edge in each body with the [same tie rule as bisection](gravity-interaction.md#quadrature-and-rejection). Let **e**, **f** be their unit directions, Lₐ,Lᵦ their half-lengths in metres, c = **e**·**f**, s = |**e** × **f**|, **n** = (**e** × **f**)/s, **m** = **f** × **n** and **j** = **n** × **e**. The dual directions **m**/s and **j**/s recover the two oblique coordinates in the plane.

The [selector](../@simulation/src/gravity-slender/fn/Crossing.hpp) requires the following geometry.

- The axes are nonparallel and their projected crossing lies inside both long edges. Along each edge measure the distance to the nearer endpoint from that crossing and multiply by s. Let D be the smaller of these two projected distances.
- Both transverse radii, measured as the largest distance of a remaining corner from its axis, and the normal distance between the axes fit within D times the shortest filament fraction sampled by the [ordinary volume rules](../@simulation/src/gravity-interaction/constant/GravityQuadrature.hpp). The fraction is the sum of the two barycentric weights on a long edge, at least 0.0813479170692227 in those rules. This compares the transverse scale with the sampling scale of the competing method.
- The projection intervals of the two complete tetrahedra on **n** are strictly disjoint. The normal height of every segment pair then has a fixed nonzero sign.

A pair outside this domain proceeds to the [remaining direct rules](gravity-interaction.md#quadrature-and-rejection). The tests on shape select integration coordinates. They change neither matter nor gravity.

## Volume weights

Let a,t range over [0,1]. Take a point **k**(t) on the opposite edge by linear interpolation. A filament has midpoint a**p** + (1−a)**k**(t), with **p** the long-edge midpoint, and half-length aL. At physical distance u along the filament the two long-edge barycentric weights are (a ± u/L)/2. The other weights are (1−a)(1−t) and (1−a)t. The uniform barycentric density 6 and the change of variables give

dm = (3M/L)(1−a) du da dt, with −aL ≤ u ≤ aL.

Integrating over u,a,t returns M. Use b,v for the other filament fraction and share. The map from the two axial positions to their separation has area Jacobian s. Multiply the following surface integrals by 9GMₐMᵦ/(sLₐLᵦ) in N and integrate with weight (1−a)(1−b) da dt db dv. Mass and length exponents are combined separately to avoid overflowing intermediate products.

## Exact axial integral

The separation from a point in A to a point in B is **r** = x**e** + y**f** + h**n**, with signed height h and R = |**r**|. Project the filament midpoint difference onto the two dual directions. The resulting coordinates plus and minus the corresponding half-lengths give bounds for x,y. This is a parallelogram of separation vectors with physical area element dS = s dx dy. The [surface and line identities](credits.md#crossing-slender-volumes) yield the following [boundary evaluation](../@simulation/src/gravity-slender/fn/FilamentInteraction.hpp).

For an edge with outward in-plane unit normal **w**, write p = **w**·**r**, d = √(p²+h²), and l for signed distance along the edge from its closest point to the origin. Use increasing limits l₀,l₁. Brackets mean upper minus lower.

- The edge integral of 1/R is B = [asinh(l/d)].
- The signed solid angle Ω = ∫ h/R³ dS is sign(h) times the sum over edges of ∫ p/(R(R+|h|)) dl. This follows by taking the planar divergence of (**r**−h**n**)/(R(R+|h|)). Substituting z = l/(R+d) gives 2[atan(pz/(d+|h|))]. Combine the endpoint angles with atan2 to preserve signs.
- The dimensionless force integral **Q** = ∫ **r**/R³ dS equals Ω**n** − Σ **w** B by the planar gradient of 1/R. The energy integral −∫ 1/R dS equals hΩ − Σ pB in metres by the planar divergence of (**r**−h**n**)/R.

Let **a** and **b** now denote the arms from the respective centroids to the points on the infinite lines where x = y = 0. The sample arms are **a**−x**e** and **b**+y**f**. Define ΔR as the mixed corner difference R₊₊ − R₋₊ − R₊₋ + R₋₋. Differentiating R twice gives ∂²R/(∂x∂y) = (ch²−s²xy)/R³, hence H = ΔR − chΩ/s = −s∫ xy/R³ dS. Expanding the cross products gives the two moment integrals in metres.

- A contributes **a** × **Q** + H**n** + (h/s)(**m**·**Q**)**j**.
- B contributes −**b** × **Q** − H**n** − (h/s)(**j**·**Q**)**m**.

The common weight converts these to N·m and the potential integral to J. The reaction force uses −**Q**. No adjustment of the resultant balances is needed.

## Transverse quadrature

[FilamentQuadrature](../@simulation/src/gravity-slender/fn/FilamentQuadrature.hpp) uses [Gauss–Legendre nodes](credits.md#crossing-slender-volumes) on each unit interval. The following construction for A uses the distance along **m** from the second axis. Exchange bodies and use **j** for B.

Let W be the absolute centroid separation along **n** and let δ = W/(sLₐ). If a projected endpoint of the opposite edge lies farther than W from the second axis, find the fraction a₀ where one filament endpoint passes the second axis in projection. For a base point at signed distance q and the long-edge endpoint on the other side at signed distance r, a₀ = q/(q−r). Otherwise use a₀ = 0. If the opposite edge crosses the projection and both sides extend beyond W, split the t interval at that crossing too. Both choices cover the full integration domain.

For each side of a₀ with signed extent E, map a unit node z into the fraction interval. Set A = asinh(|E|/δ), k = c²/4, P = expm1(kA).

- For k > 0 use u = log1p(Pz)/k and du/dz = P/(k(1+Pz)).
- In the perpendicular limit use u = Az and du/dz = A.
- Then a = a₀ + sign(E) δ sinh(u), with absolute Jacobian δ cosh(u) du/dz.

This choice puts samples near the rapidly changing projected endpoint and retains samples along the longer intervals. When the axes approach alignment, the term 2cxy in R² makes the simultaneous variation of both lengths important. Reparametrizing the hyperbolic argument limits the growth towards the far end. The squared cosine treats reversing either edge identically. The factor ¼ gives quartic growth away from the narrow layer in the alignment limit. This is a numerical choice. Using k = 0 for all angles left six unresolved cases at 0.2 rad in the sweep below.

The successive (length, opposite-edge) orders are (10,5), (15,7), (20,10), (30,15) for each body. Evaluate the full product with [compensated component sums](credits.md#geometry-and-numerical-methods). Compare successive complete results using the [pair scales](gravity-interaction.md#quadrature-and-rejection) of the finer result. Require the largest scaled change in energy, force or either moment to be at most 10⁻⁴. At most four panels per body give at most 1,800 filaments per body at the last order. Only the two lists and running sums are needed. A nonrepresentable scale, failed allocation or unresolved final comparison rejects the pair. Agreement is an error indicator. Still narrower or more nearly parallel configurations may be unresolved.

## Independent checks

Run `mise run test-core --only gravityField`. The [checks](../@simulation/test/gravity/SlenderGravityTests.cpp) require a successful S01 commit, field assembly and mechanics result. They subtract both self energies from the system energy for comparison with the mutual term. Start with the [perpendicular geometry](gravity.md#crossing-volumes), with Lₐ = 1 m and gap g = h/10. Rotate B around Z so its long axis points along (cos θ,sin θ,0), then translate it by (X,Y,0). Some controls also rotate and translate the whole system, permute corners, reverse the point order and change the masses to 7 and 3 kg.

The independent calculation integrates only A’s long coordinate analytically. Keep a,t in [0,1] with yₐ = h(1−a)t and zₐ = −h(1−a)(1−t). Parameterize B by u ∈ [−Lᵦ,Lᵦ] and v,w ∈ [0,1]. Put b = 1−|u|/Lᵦ. Before rotation and translation the point in B is (hbv,u,g+hb(1−v)w). The remaining measure divided by both masses is 9(1−a)b²(1−v)/(LₐLᵦ) da dt du dv dw.

At a fixed B position let Y′ = yᵦ−yₐ, Z′ = zᵦ−zₐ, d = √(Y′²+Z′²) and R = √(l²+d²). Evaluate the following primitives at l = xᵦ ± Lₐa and subtract the lower value.

- Energy uses −asinh(l/d).
- Force uses (−1/R, Y′l/(d²R), Z′l/(d²R)).
- Every force on A passes through the B sample point. Take the cross product of its arm from each centroid with the corresponding signed force.

For the comparison, use [Gauss–Legendre integration](credits.md#gravity-across-a-prescribed-displacement) in all five remaining variables. Split u at zero. In each half place panels around −Y/sin θ clipped to that half. For a place panels around |X−Y cot θ|/Lₐ. On each side start with width h/sin θ for u and h/(Lₐ sin θ) for a, double the distance to each next boundary and clip at the domain ends. Use a single panel in t,v,w. The [rectangle integral](gravity.md#crossing-volumes) independently checks the perpendicular vertical force.

The table reports energy in m⁻¹ and vertical force in m⁻² after division by Gmₐmᵦ. The final column is the median of three public evaluations on macOS arm64, including S01 commit, assembly and mechanics for two 1 kg bodies. The translated row uses X = 0.1 m and Y = 0.2 m.

| h (m) | Lᵦ (m) | θ (rad) | Reference energy | Reference vertical force | Computed vertical force | Time (ms) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.0001 | 1 | π/2 | −4.20437029671 | 14.1088785622 | 14.1088797874 | 2.75 |
| 0.0001 | 1.000000000001 | π/2 | −4.20437029670 | 14.1088785622 | 14.1088797874 | 2.81 |
| 0.000001 | 1.000000000001 | π/2 | −4.20544198931 | 14.1367293327 | 14.1367293325 | 8.55 |
| 0.000001 | 1.01 | π/2 | −4.18454784586 | 13.9967636944 | 13.9967636961 | 8.70 |
| 0.0015 | 1.01 | π/2 | −4.16866324462 | 13.7131824523 | 13.7131721332 | 2.72 |
| 0.0015 | 1.01 | 1.05 translated | −3.68749447484 | 9.31461446837 | 9.31461689271 | 8.79 |
| 0.000001 | 1.01 | 0.2 | −6.87398908202 | 70.4449731384 | 70.4449778981 | 30.69 |

At θ = 0.2 rad the one-axis result for vertical force at orders 12, 16 and 20 was 70.44497119, 70.44497314 and 70.44497320 m⁻². The change from 16 to 20 in the smaller X component was 1.86 × 10⁻⁸ m⁻² on 7.50 × 10⁻⁴ m⁻². The controls compare vector norms at the 10⁻⁴ force and moment scales, using each half-length as the moment arm. They also require each nonzero component within 10⁻³ relative so that losing a small component cannot pass. This extra regression allowance covers reference resolution and the measured component differences on these shapes. Roundoff allowances for total force and total moment are 10⁻¹⁴ times force and 10⁻¹³ times force multiplied by 1 m.

For a separate sensitivity sweep keep Lᵦ = 1.01 m, use h in {10⁻⁶,10⁻⁴,0.0015,0.01,0.03,0.06} m, g/h in {0.001,0.1,1}, θ in {π/2,1.05,0.5,0.2} and X = Y in {0,0.1} m. Of 144 configurations, 21 lay outside the selector. The other 123 converged. The largest scaled difference against (32,16) was 3.79 × 10⁻⁵ or less. This sweep shares the production axial reduction. The six cases at 0.2 rad and h = 1 μm also returned complete public results in 7.6–30.7 ms. These are numerical checks of uniform volumes. They provide no experimental validation of material density or shape.
