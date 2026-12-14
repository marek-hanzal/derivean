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

Let W be the absolute centroid separation along **n** and let δ = W/(sLₐ). If the projected opposite edge crosses the other axis and both sides extend beyond W, split its share interval at that crossing. For fixed shares t,v the line carrying a B filament moves from B’s opposite-edge point at b = 0 to its long-edge midpoint at b = 1. Its transverse displacement can greatly exceed W.

For each of those two lines measure the signed projected distance q from the line to A’s opposite-edge point. If either magnitude exceeds W, compute the crossing fraction q/(q−r) at both ends, where r is the signed distance from the same line to the long-edge endpoint on the other side. Otherwise use zero for both fractions. The [length quadrature](../@simulation/src/gravity-slender/fn/LengthQuadrature.hpp) follows the resulting split S(b) on each affine branch. If the two distances q₀,q₁ have opposite signs the projected endpoint changes at b₀ = q₀/(q₀−q₁). Here S(b₀) = 0. Joining the two outer fractions directly would miss this minimum and leave a narrow transition inside a panel.

For each side of the split choose e = 0 or 1. Let E be the larger of |e−S(0)| and |e−S(1)|. Skip zero extent. Map a unit node z into the fraction interval with A = asinh(E/δ), k = c²/4, P = expm1(kA).

- For k > 0 use u = log1p(Pz)/k and du/dz = P/(k(1+Pz)).
- In the perpendicular limit use u = Az and du/dz = A.
- Put f = δ sinh(u)/E. Then a = S(b) + (e−S(b))f, with partial Jacobian |e−S(b)| δ cosh(u) (du/dz)/E at fixed b.

When neither endpoint changes, apply the same construction to b. Each [length node](../@simulation/src/gravity-slender/schema/LengthNode.hpp) stores an affine fraction and an affine partial weight, including its one-dimensional quadrature weight. Solve a = a₀ + αb and b = b₀ + βa together. This gives a = (a₀+αb₀)/(1−αβ) and b = (b₀+βa₀)/(1−αβ). Implicit differentiation gives the full area weight as the product of the two partial weights **divided by 1−αβ**. Then apply the two volume factors (1−a)(1−b).

The selector bounds the displacement of the other line by 0.08135 D and leaves at least (1−0.08135)D of endpoint clearance. Each split slope is bounded by the ratio of these two distances, below 0.089. The node slopes multiply the split slopes by 1−f, so the determinant remains positive. Each side maps monotonically to its full interval for fixed opposite coordinate. Together they cover the length square once.

When an endpoint changes, call that body A and split the square into strips [0,b₀] and [b₀,1] in b. Use S at the two ends of each strip to set E. At fixed f the path a(b) = (1−f)S(b)+fe is affine within the strip. Let T(a) denote the second crossing. The slope bound above makes b−T(a(b)) strictly increasing even if T changes branch. Find its single zero using the branch at the lower end of the strip, clipping to the nearer boundary if the zero is outside. If the offset changes sign along this path, T is zero there, so any interior root precedes the sign change.

Integrate b on each side of that zero with the same hyperbolic map in physical fraction distance from the zero. Split the outer f interval wherever a root enters or leaves the strip, by solving T(a(b)) = b at both boundaries for both endpoint signs. On a restricted f interval use the corresponding limits of asinh(fE/δ) for u. The area weight is |e−S(b)| df db. This follows from taking a at fixed b first, then integrating along each path at fixed f. Apply (1−a)(1−b) as before.

This choice puts samples near the rapidly changing projected endpoint and retains samples along the longer intervals. When the axes approach alignment, the term 2cxy in R² makes the simultaneous variation of both lengths important. Reparametrizing the hyperbolic argument limits the growth towards the far end. The squared cosine treats reversing either edge identically. The factor ¼ gives quartic growth away from the narrow layer in the alignment limit. This is a numerical choice. Using k = 0 for all angles left six unresolved cases at 0.2 rad in the sweep below.

The ordinary successive (length, opposite-edge) orders are (10,5), (15,7), (20,10), (30,15) for each body. In R² = (x+cy)² + (sy)² + h², small s can concentrate variation around x = −cy. If s is below the central spacing of the ordinary 30-point length rule on [0,1] (about 0.05147), use (25,3), (40,4), (50,5), (64,7). This reallocates samples towards the lengths and still refines both shares. The largest product per panel per body changes from 450 to 448. This numerical resolution criterion leaves the physical integrals and acceptance tolerance unchanged.

Evaluate the full product with [compensated component sums](credits.md#geometry-and-numerical-methods). Compare successive complete results using the [pair scales](gravity-interaction.md#quadrature-and-rejection) of the finer result. Require the largest scaled change in energy, force or either moment to be at most 10⁻⁴. Only two lists of up to twice the current length order and running sums are needed per share pair. A nonrepresentable scale, failed allocation or unresolved final comparison rejects the pair. Agreement is an error indicator. Still narrower or more nearly parallel configurations may be unresolved.

## Independent checks

Run `mise run test-core --only gravityField`. The [checks](../@simulation/test/gravity/SlenderGravityTests.cpp) require a successful S01 commit, field assembly and mechanics result. They subtract both self energies from the system energy for comparison with the mutual term. Start with the [perpendicular geometry](gravity.md#crossing-volumes), with Lₐ = 1 m and gap g = h/10. Rotate B around Z so its long axis points along (cos θ,sin θ,0), then translate it by (X,Y,0). Some controls also rotate and translate the whole system, permute corners, reverse the point order and change the masses to 7 and 3 kg.

The independent calculation integrates only A’s long coordinate analytically. Keep a,t in [0,1] with yₐ = h(1−a)t and zₐ = −h(1−a)(1−t). Parameterize B by u ∈ [−Lᵦ,Lᵦ] and v,w ∈ [0,1]. Put b = 1−|u|/Lᵦ. Before rotation and translation the point in B is (hbv,u,g+hb(1−v)w). The remaining measure divided by both masses is 9(1−a)b²(1−v)/(LₐLᵦ) da dt du dv dw.

At a fixed B position let Y′ = yᵦ−yₐ, Z′ = zᵦ−zₐ, d = √(Y′²+Z′²) and R = √(l²+d²). Evaluate the following primitives at l = xᵦ ± Lₐa and subtract the lower value.

- Energy uses −asinh(l/d).
- Force uses (−1/R, Y′l/(d²R), Z′l/(d²R)).
- Every force on A passes through the B sample point. Take the cross product of its arm from each centroid with the corresponding signed force.

For the comparison, use [Gauss–Legendre integration](credits.md#gravity-across-a-prescribed-displacement) in all five remaining variables. Split u at zero. In each half place panels around −Y/sin θ clipped to that half. For a place panels around |X−Y cot θ|/Lₐ. On each side start with width h/sin θ for u and h/(Lₐ sin θ) for a, double the distance to each next boundary and clip at the domain ends. Use a single panel in t,v,w. The [rectangle integral](gravity.md#crossing-volumes) independently checks the perpendicular vertical force.

The table reports energy in m⁻¹ and vertical force in m⁻² after division by Gmₐmᵦ. The final column is the median of five public evaluations on macOS arm64, including S01 commit, assembly and mechanics for two 1 kg bodies. The translated row uses X = 0.1 m and Y = 0.2 m.

| h (m) | Lᵦ (m) | θ (rad) | Reference energy | Reference vertical force | Computed vertical force | Time (ms) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.0001 | 1 | π/2 | −4.20437029671 | 14.1088785622 | 14.1088785715 | 5.61 |
| 0.0001 | 1.000000000001 | π/2 | −4.20437029670 | 14.1088785622 | 14.1088785715 | 5.59 |
| 0.000001 | 1.000000000001 | π/2 | −4.20544198931 | 14.1367293327 | 14.1367293328 | 18.97 |
| 0.000001 | 1.01 | π/2 | −4.18454784586 | 13.9967636944 | 13.9967636963 | 18.81 |
| 0.0015 | 1.01 | π/2 | −4.16866324462 | 13.7131824523 | 13.7131824514 | 5.45 |
| 0.0015 | 1.01 | 1.05 translated | −3.68749447484 | 9.31461446837 | 9.31461449617 | 9.41 |
| 0.000001 | 1.01 | 0.2 | −6.87398908202 | 70.4449731384 | 70.4449736031 | 28.64 |

At θ = 0.2 rad the one-axis result for vertical force at orders 12, 16 and 20 was 70.44497119, 70.44497314 and 70.44497320 m⁻². The change from 16 to 20 in the smaller X component was 1.86 × 10⁻⁸ m⁻² on 7.50 × 10⁻⁴ m⁻². The controls compare vector norms at the 10⁻⁴ force and moment scales, using each half-length as the moment arm. They also require each nonzero component within 10⁻³ relative so that losing a small component cannot pass. This extra regression allowance covers reference resolution and the measured component differences on these shapes. Roundoff allowances for total force and total moment are 10⁻¹⁴ times force and 10⁻¹³ times force multiplied by 1 m.

For a separate sensitivity sweep keep Lᵦ = 1.01 m, use h in {10⁻⁶,10⁻⁴,0.0015,0.01,0.03,0.06} m, g/h in {0.001,0.1,1}, θ in {π/2,1.05,0.5,0.2} and X = Y in {0,0.1} m. Of 144 configurations, 21 lay outside the selector. The other 123 converged. The largest scaled difference against (32,16) was 2.38 × 10⁻⁵ or less. This sweep shares the production axial reduction. The six cases at 0.2 rad and h = 1 μm also returned complete public results in 12.8–32.7 ms. These are numerical checks of uniform volumes. They provide no experimental validation of material density or shape.

### Moving projected crossings

Keep the long axes perpendicular with equal half-length L. Use corners (0,w,0), (0,w,−h) opposite A’s long edge and (w,0,g), (w,0,g+h) opposite B’s. The projected crossings occur at a = (w/L)(1−b) and b = (w/L)(1−a). A split at a fixed axis can miss the lateral force even when consecutive estimates agree.

For an independent comparison put p = La−w(1−b), q = La+w(1−b), r = Lb−w(1−a), l = Lb+w(1−a), d = g+h((1−a)t+(1−b)v). Use the [rectangle angles](gravity.md#crossing-volumes) for the vertical force. Integrate the lateral kernel along X first to get the difference between the two edge integrals. Define J(x) = asinh(r/√(x²+d²)) + asinh(l/√(x²+d²)). The X component uses J(p)−J(q), the Y component its negative by symmetry. Integrate over a,b,t,v with weight 9Gmₐmᵦ(1−a)(1−b)/L².

For 0 < w < L put b panels on either side of w/L with initial width h/L and double the distance to each next boundary. At each b split a at 1−Lb/w clipped to [0,1]. Within each resulting interval use the same growing panels around w(1−b)/L clipped to that interval. Use a single panel for each of t,v. These nested intervals are independent of the simultaneous affine map.

- L = 1 m, w = 0.0004373094789373604 m, h = 1.101893707003671 × 10⁻⁶ m, g = h/10, masses 1 kg. Orders 6, 8 and 10 give X forces 2.53008481, 2.53008511 and 2.53008516 × 10⁻¹² N. The mechanical result is 2.53006541 × 10⁻¹² N. The relative vector error is 3.6 × 10⁻⁸ against order 10.
- L = 32 m, w = 0.024 m, h = 0.002 m, g = 0.0002 m, masses 3.5427850167622386 kg. The order-10 reference gives (4.79689949 × 10⁻¹⁴, −4.79689949 × 10⁻¹⁴, 1.153236449 × 10⁻¹¹) N. The relative vector error is 1.12 × 10⁻⁷.

The [tests](../@simulation/test/gravity/SlenderGravityTests.cpp) use both input orders through the S01 commit and graph bindings. Changing each width by factors 0.9, 1 and 1.1 and choosing g/h in {0.05,0.1,0.2} gave at most 1.28 × 10⁻⁷ relative force error against order 8 across 18 pairs. For this sweep normalize lengths by L and masses to 1 kg. Relative errors are unchanged by the common physical scale.

### Change of projected endpoint

For L = 1 m and two 1 kg bodies move both opposite corners of A by D = w/2 along X. Keep g = h/10. In the independent rectangle calculation use X = w(1−b)−D(1−a), p = La−X and q = La+X. The signed rectangle limits are [−p,q] and [−l,r]. For the mixed moment term use R(q,r)+R(−p,−l)−R(q,−l)−R(−p,r). An additional one-axis integration takes the moments directly about the centroids using the B sample point on the force line.

In units of L, put b boundaries at 0, w(1−w)/(1−D−w²), w, 1−D/w and 1. For each b split a at the clipped 1−b/w and at |w(1−b)−D|/(1−sign(w(1−b)−D)D). From both ends of each interval double panel distances starting at h up to the midpoint. For the first row the X force at orders 4, 6 and 8 was 7.28252057, 7.28252551 and 7.28252551 × 10⁻¹³ N. Compare the public result with order 8 in both input orders. The last column gives the median of five evaluations on macOS arm64, including S01 commit and both graph bindings.

| w (m) | h (m) | Reference X (N) | Computed X (N) | Relative force vector error | Largest relative moment component error | Time (ms) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.0004373 | 1.102 × 10⁻⁶ | 7.28252551 × 10⁻¹³ | 7.28288332 × 10⁻¹³ | 4.45 × 10⁻⁸ | 1.93 × 10⁻⁵ | 55.6 |
| 0.0001 | 10⁻⁷ | 1.96288139 × 10⁻¹³ | 1.96300012 × 10⁻¹³ | 1.46 × 10⁻⁸ | 3.00 × 10⁻⁵ | 54.6 |
| 0.04 | 10⁻⁶ | 2.84866003 × 10⁻¹¹ | 2.84896201 × 10⁻¹¹ | 3.93 × 10⁻⁶ | 4.02 × 10⁻⁵ | 55.6 |

The [regression](../@simulation/test/gravity/SlenderGravityTests.cpp) checks the first row including mutual energy, all nine components, vector errors and balances. With a single interpolated split the first two X errors were 0.880% and 0.339% in 32.4 and 31.7 ms. The widest pair exhausted the rule in 149.6 ms. For each row vary D/w over {0.35,0.45,0.5,0.55,0.65} and multiply w and g together by {0.9,1,1.1}. Across these 45 cases in both orders, differences from order 5 were at most 5.04 × 10⁻⁶ for the force vector, 2.66 × 10⁻⁴ for X, 4.31 × 10⁻⁵ per moment component and 1.67 × 10⁻⁸ for energy, all relative.

### Shallow angles

For the one-axis comparison take Lₐ = 1 m, Lᵦ = 1.000000000001 m, h = 0.0001 m, g = 0.00005 m, X = 0.45 m and Y = 0. At small θ the narrow range in a follows the actual B sample. Centre the a panels at |xᵦ|/Lₐ clipped to [0,1] with initial width √(yᵦ²+zᵦ²)/Lₐ. Split u at zero and wherever X+u cos θ equals −Lₐ, 0 or Lₐ. From either end of each subinterval use the same doubling towards the midpoint, starting at h/sin θ at zero and √(h²+(u sin θ)²) elsewhere.

At θ = 0.006 rad, orders 8, 10 and 12 give X components 15.194921270759, 15.194921270770 and 15.194921270770 m⁻² after division by Gmₐmᵦ. The order-12 force is (15.19492127, −494.12180670, 630.41280241) m⁻². The axial rule gives (15.19453787, −494.12386307, 630.41290023) m⁻². Relative errors are 2.61 × 10⁻⁶ for the vector and 2.52 × 10⁻⁵ for X. The controls include rotation, exchange, unequal masses and a second angle of 0.007 rad.

With X in {0.4,0.425,0.45,0.475,0.5} m and θ in {0.004,0.005,0.006,0.007,0.008,0.01,0.02} rad the maximum relative vector and X differences against order 6 were 1.87 × 10⁻⁵ and 3.82 × 10⁻⁴. Repeating at {0.025,0.03,0.04,0.05,0.051,0.052,0.055,0.06,0.08,0.1} rad straddled the rule selection boundary. The corresponding maxima were 4.36 × 10⁻⁵ and 4.35 × 10⁻⁴. These are sample comparisons, with no bound on unresolved features at other angles or aspect ratios.
