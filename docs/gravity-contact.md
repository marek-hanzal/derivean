# Gravity between thin volumes

## Projected slices

For two thin tetrahedra with similar thickness directions, integrate the [single-source field](gravity-kernel.md) over the other tetrahedron in slices. Retain the [same opposite forces and moment arms](gravity-interaction.md#resultants-for-mechanics) at every sample site. The potential provides the mutual energy in joules. This path respects the thickness, mass and position of both bodies even when the gap is much smaller than the longest edge.

[ContactPatches](../@simulation/src/gravity-contact/fn/ContactPatches.cpp) projects along a short edge or the normal of a broad face. The four signed projected double areas are cofactors of the map from four barycentric weights to the two projected coordinates and the sum of weights. The cofactors sum to zero. Normalize the positive and negative parts separately to get two endpoints at the same projected position. Call them P and Q. For every positive slot i and negative slot j, take the two remaining vertices K and L. The tetrahedron P,Q,K,L has fraction pᵢ qⱼ of the original volume by expansion of the barycentric determinant. The pieces tile the tetrahedron. For any barycentric point subtract the largest possible multiples of p and q. Each subtraction exhausts at least one slot of the corresponding sign, leaving the two rim vertices.

Each tetrahedron projects to a triangle. Cut it along the projected lines of all six source edges so that steep spatial variations at a source boundary occur along integration panel boundaries. Track the area fraction of each new triangle in the original projection. A point with projected barycentric coordinates (t,u,v) spans the interval from tP + uK + vL to tQ + uK + vL. With inward coordinate r from the rim to the first vertex of a clipped triangle, the affine volume weight is 6t(1−r) times the projected area fraction and original tetrahedron fraction. This follows by the affine triangle Jacobian 1−r and thickness proportional to t.

For a small source near a large triangle, concentrate samples near the source. At each triangle vertex i take dᵢ as the distance from its column midpoint to the source centroid, bounded below by the source radius R. Use weights wᵢ = √(R/dᵢ). For local triangle coordinates λᵢ replace each by λᵢwᵢ/S where S = Σλᵢwᵢ. On edge ij the endpoint derivatives are wⱼ/wᵢ and wᵢ/wⱼ. Dividing by the respective dᵢ and dⱼ gives equal relative resolution. Differentiating the first two mapped coordinates with λ₃ = 1−λ₁−λ₂ gives area factor w₁w₂w₃/S³. Multiply the affine weight by this factor and evaluate t at the mapped position. Positive weights preserve the full triangle. This change of variables applies to both orientations at every order.

[ContactInteraction](../@simulation/src/gravity-contact/fn/ContactInteraction.cpp) uses [Gauss–Legendre quadrature](credits.md#gravity-across-a-prescribed-displacement) with [Boost.Math](credits.md#crossing-slender-volumes) on each parameter. Map each projected parameter x on [0,1] to x²(3−2x) with derivative 6x(1−x) to resolve both ends. Integrate the depth directly. Repeat with increasing orders in each target orientation. Both sums of absolute patch changes relative to the current finer totals and the disagreement of the orientations relative to their mean must meet the [interaction tolerance](gravity.md#adaptive-interaction-error). Report the mean or reject the pair.

The [independent comparison](../@simulation/test/gravity-interaction/ContactReference.cpp) integrates planar position differences using [Fejér coordinates](credits.md#independent-volume-integration), conditional means along each overlap segment and an exact upper-column integral. It uses no field-kernel calls.

## Selection and bounds

For each volume let R be the enclosing radius and A the largest double face area. Use this rule when A ≥ R²/8, the corresponding altitude 6V/A ≤ R/32 and the absolute dot product of the largest faces’ unit normals is at least 0.9. These numerical choices select broad, nearly parallel layers with an unresolved short direction. Choose each slicing direction separately. A shortest edge below twice that altitude gives a single projected triangle even when the bevels point in different directions. Otherwise use the broad face normal. Geometry outside this selection retains the other [pair rules](gravity-interaction.md#quadrature-and-rejection). The selection does not change the Newtonian kernel or replace a volume with a sheet.

When the smaller enclosing diameter fits within the larger altitude, use the existing adaptive volume rule on the smaller body. The larger body then contributes its continuous field. Sampling the larger body instead would have to resolve a local feature smaller than its depth. This geometric test selects a method before integration. Both methods retain the same 10⁻⁴ tolerance.

Normalize signed areas by R². Treat coefficients within 64 binary64 epsilons of zero as zero when choosing the two convex combinations. A projected edge shorter than 64 epsilons times the sum of radii has no stable direction. Skip its cut and use the same length allowance on line tests. All pieces retain their mass. This prevents a rotation from introducing a spurious division along a collapsed edge.

Orders (surface, depth) are (10,7), (15,10), (20,15), (30,20), with two surface coordinates. Each level raises both orders so a surface refinement cannot repeat an unresolved depth estimate. The full sequence costs at most 26,950 field samples per patch per target. Each of at most four initial triangles is cut by six lines, each creating up to three children per triangle. Storage follows the number of patches. The 10⁻⁴ change tests cannot certify unresolved features common to all rules. Exhaustion rejects the pair. Narrow sources requiring wide arithmetic can be expensive.

## Independent comparison

In [the test](../@simulation/test/gravity-interaction/GravityContactTests.cpp), each wedge has planar parameters u,v ≥ 0, u+v ≤ 1 and fractional depth in [0,1−u−v]. Each normalized density is 6. At fixed planar parameter difference (x,y) the first u,v start at max(−x,0), max(−y,0). Their excess sum ranges from zero to 1−max(−x,0)−max(−y,0)−max(x+y,0). Its value is the integration weight along the overlap line. Each conditional mean excess equals half that value, giving exact first moments. Split the difference hexagon at sign changes and at horizontal coincidence. Use [Waldvogel, equations 2.1 and 2.3](credits.md#independent-volume-integration), on radial panels doubling outward, angular panels, the excess sum and the lower depth.

At fixed lower position, let a and b be the two displacement vectors to the upper column endpoints, r and s their lengths, and L = |b−a| in metres. Integrating the [Newtonian kernel](credits.md#isolated-gravitational-field) along this segment gives mean inverse distance 2 atanh(L/(r+s))/L and mean force kernel (a/r + b/s)/(rs + a·b). The latter follows by taking the negative gradient of the former under translation of both endpoints. Use the same lower position for the reaction moment.

All three cases have gap 0.2 mm and masses 2 and 3 kg. The aligned case uses a unit right triangle and two 2 mm heights. For the 45° bevel move both apices by +2 mm along X. The shifted case uses base vectors (1,0) and (0.25,0.8) m, heights 1 and 1.5 mm and a shift of 0.12 m along X. The table factors out Gmₐmᵦ. The reference columns use orders 20 and 24. The fast test checks orders 10 and 12 within 2×10⁻⁵, then energy, every force component and both couples against order 12 within 10⁻⁴ of the energy magnitude, force magnitude and force magnitude times 1 m respectively.

| Geometry | Reference Fz at 20 (m⁻²) | Reference Fz at 24 (m⁻²) | Computed Fz (m⁻²) | Reference U at 24 (m⁻¹) | Computed U (m⁻¹) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Aligned | 18.40304654 | 18.40304656 | 18.40302512 | −4.893571606 | −4.893571610 |
| Bevel 45° | 18.41847462 | 18.41847463 | 18.41840017 | −4.895812310 | −4.895812443 |
| Shifted | 17.76268840 | 17.76268840 | 17.76268922 | −5.049846949 | −5.049846948 |

The tests also require opposite forces, total moment within 10⁻¹³ of the moment scale, and agreement under exchange and oblique rotation within 10⁻¹³ and 10⁻¹¹ respectively. On the aligned [iron control](gravity-graph.md) at 2.3065006619546 kg per body, the original 512-region rule exhausted its budget. At `d0f0ac73`, the median of five warm calls to the integration binding was 2.81 ms on an Apple M3 Max, macOS arm64 release. Fz was 6.53434574×10⁻⁹ N, the first X couple −3.14391948×10⁻¹⁰ N·m and total energy including both self terms −3.48166215×10⁻⁹ J.

### Different sizes

The 2 kg lower wedge has equal 100 m legs and 1 m height. The 3 kg upper wedge has 0.01 m legs and 0.1 mm height over the same right-angle corner, with a 5 mm gap. An independent calculation integrates the lower vertical columns exactly. For each upper point at height z above the lower face, split that face into triangles from its projection to each edge. Measure distance along the edge from the perpendicular foot as hypot(z, distance to edge) sinh(t), and radial distance from the projection as z sinh(q). Use Gauss–Legendre panels of width at most one in t and q and a tensor rule on the upper simplex with normalized weight 6(1−u)²(1−v).

With orders (columns, upper volume) of (7,5), (10,7), (15,10), the lower Fz in units of 10⁻¹³ N is 3.6415913313, 3.6415912728 and 3.6415912729. The adaptive smaller-target result is 3.6415917317 × 10⁻¹³ N. The relative force vector difference is 3.4 × 10⁻⁸. The test checks both orders of the bodies against the finest energy, force and two moments, with absolute allowances of 1.5 × 10⁻¹⁷ J, 1.5 × 10⁻¹⁸ N, 1.3 × 10⁻¹⁷ and 5 × 10⁻²³ N·m respectively. These cover the measured quadrature differences and remain below the interaction tolerance on each scale.

Keep the same aspect ratio and gap and vary the upper leg length. In the independent calculation apply the endpoint map x²(3−2x) with its derivative to u and v. At 1 m the reference Fz in units of 10⁻¹³ N is 6.64383758, 6.64383606 and 6.64383610 for orders 15, 20 and 30 on u,v, with order 10 on the lower face and 5 on upper depth. Raising these last two to 15 and 7 preserves the displayed order-30 digits. The tests check each case in both input orders and under oblique rotation. For these larger targets the moment allowances are 5 × 10⁻¹⁷ and 2 × 10⁻¹⁹ N·m.

| Upper leg (m) | Reference Fz (10⁻¹³ N) | Computed Fz (10⁻¹³ N) | Relative force vector error |
| ---: | ---: | ---: | ---: |
| 0.8 | 6.24240160 | 6.24239528 | 4.35 × 10⁻⁷ |
| 1.0 | 6.64383610 | 6.64383178 | 3.01 × 10⁻⁷ |
| 1.2 | 6.99646159 | 6.99645793 | 2.51 × 10⁻⁷ |

At 1 m the affine rule on the larger target exhausted the budget with a final change of 5.09 × 10⁻⁴. The weighted rule meets both change tests at (20,15) with 2.43 × 10⁻⁵ and 1.34 × 10⁻⁸ and orientation disagreement 6.02 × 10⁻⁷. The median of seven warm integration calls on macOS arm64 (Clang -O3) was 15.17 ms for the rejection at `e5bec2e0` and 5.05 ms for the resolved pair.
