# Finite material volumes and spatial reads

## Committed inventory

The simulation owner calls `commitMatter` with explicit inputs in planet coordinates. A successful handoff replaces the owner's `MatterView` with an immutable snapshot. The single writer publishes between steps. Parallel readers take their own copy at that boundary. Concurrent mutation of the same shared pointer variable is unsupported. Rejected inputs return a reason and leave the last view intact. There is no implicit initial planet.

`@world` stores a set of typed columns in `MaterialFields`. A point index is local to the retained field revision. All read results retain these fields, including the full composition, energy and momentum behind each section polygon and volume contribution. To add physical memory, the owning law must supply another column indexed by the same point and validate its length and values at the handoff. No material labels or history are required.

| Quantity | Owner and units |
| --- | --- |
| Position and extent | Four corners of a uniform tetrahedron, in metres. The arithmetic mean is its centroid. |
| Components | Sparse ranges into one array of component keys and nonnegative masses in kg. Keys are unique within each point. A zero total is invalid. |
| Internal energy | Extensive J relative to the input inventory's common specific energy reference. Zero means zero assigned internal energy for each component in its reference state. Signed differences are allowed. There is no kinetic energy in this field and no thermal inference. |
| Momentum | Three components in kg·m/s, relative to the planet frame. |
| Derived values | Mass is the component sum. Velocity is momentum divided by mass. Density inside the point is mass divided by its occupied volume. The mean over a query divides the integrated mass by the full query volume, including gaps. |

The frame is right-handed. The fixed planet origin is (0,0,0), positive Z is north, positive X is on the reference equatorial meridian and positive Y completes the frame. The axes define the geometry even at the origin. `planetBox` adds a player's translated origin to both corners of an axis-aligned local box. The caller must express any rotated geometry in the planet frame first.

The [material-point reference](credits.md#geometry-and-numerical-methods) motivates keeping material properties with the finite volumes independently of the working grid. The 3D choice here is a game representation. Four noncoplanar corners suffice for a bounded polyhedron with planar faces. Unconnected tetrahedra can tile a layer, leave gaps or form overhangs. Each piece carries a uniform mixture, energy and momentum per unit volume. A curved interface needs more pieces. Coincident interiors would count space twice and are rejected using [convex separating axes](credits.md#geometry-and-numerical-methods). Touching faces are legal. This test validates geometry only and supplies no contact forces.

## Spatial index

A sparse sorted array records the point indices in each cell touched by the interior of a bounding box. The caller chooses a positive width in metres, world-space coverage and a maximum number of references. Coordinates are signed 32-bit cell indices anchored at the planet origin. The coverage must enclose all input corners and fit the coordinate range. The full inventory is available, so space outside its bounds is known empty. Missing snapshots and invalid queries return errors. An empty inventory is a valid explicit state.

The final cell uses the representable coordinate immediately inside an upper bound. A flat face query also considers the cell immediately below the plane. Multiple references to the same point collapse before integration. Reference counts are checked before allocation. An exhausted budget rejects the complete operation. Rebuilding the index shares the original immutable fields and preserves their revision. A different empty margin changes neither the origin nor the physical resolution. Neither a solver mesh nor a player voxel size is stored here.

A point on a shared face belongs to the side approached by an infinitesimal positive X step, then positive Y, then positive Z for ties. This includes the lower corner and excludes the upper corner of an aligned box. A filtered orientation determinant classifies points, including edges shared by several tetrahedra. Section clipping and overlap tests use a common sorted vertex order on shared faces. A section lying on an interface instead takes the explicit one-sided limit selected by the sign of the cross product of its two spans. A top face viewed from outside samples its inward side.

## Intersections and balances

The volume is the absolute scalar triple product of three edges at a common vertex divided by six. For an axis-aligned query, clip the tetrahedron successively to the six interior half-spaces. Use differences from one source corner to avoid products of absolute planetary coordinates. This uses the [conservative intersection principle and determinant](credits.md#geometry-and-numerical-methods). Our subdivision works as follows.

- A plane retaining one vertex makes a tetrahedron with the three intersections of its incident edges. With three retained vertices the two triangular ends are the retained face and the three cut points.
- With two retained vertices each forms an end triangle with the two intersections on its edges toward discarded vertices. The retained edge joins corresponding ends.
- Label corresponding triangles ABC and DEF. Slicing along BCD and CDE partitions the convex prism into ABCD, BCDE and CDEF. Sum the unsigned volumes after all remaining cuts. Tangencies contribute zero volume.

The intersection fraction multiplies each component mass, energy and momentum independently. The [TwoSum](credits.md#geometry-and-numerical-methods) residual is accumulated for each total. Contributions survive cancellation. Empty space has zero integrated quantities and no point properties. A section clips its unit parameter square against the four face inequalities. A triangle fan gives its area multiplied by the norm of the span cross product. The output retains the convex polygons and their individual point indices.

`@render` projects these polygons directly. Diagnostic colors are keyed by component and weighted by mass within each uniform point. The grid and palette in the test report have no physical meaning. No material appearance, event dates or temperatures are inferred. Only the separate test target supplies fixtures. The game has no committed inventory yet.

## Precision and reproducibility

All physical values use binary64. At a coordinate of 6,371,000 m, adjacent values are about 0.93 nm apart. Features below the input spacing have no reliable representation. The validation threshold of 32 machine epsilons times the cubed bounding diagonal rejects volumes comparable to determinant roundoff. For contact projection and coplanarity, 16 machine epsilons times the sum of absolute product terms bounds small cancellation residuals in ordinary well-conditioned inputs. These are engineering guards for the subtractions, products and additions involved. They give no exact-predicate guarantee for ill-conditioned slivers. Axis-aligned adjacent heights remain distinguishable. Use finite inputs with representable products and derived quantities.

For point ownership, the [orientation filter](credits.md#geometry-and-numerical-methods) uses 64 machine epsilons times the product of the three maximum absolute edge components, with the query offset as the third edge. This covers the six determinant terms with margin for coordinate differences and the product and summation stages in ordinary binary64 arithmetic. A non-normal scale or an uncertain sign triggers an exact determinant. Each nonzero coordinate is a 53-bit signed significand times a power of two. Align all exponents to the smallest one before subtracting the origin with arbitrary-precision integers. The common positive scale leaves the sign unchanged. On exact zero, take the sign of the first nonzero integer normal component. This guard addresses inconsistent signs around rotated interior edges. Intersections and areas retain the floating-point limits above.

Run `mise run test-core` for the analytic unit simplex, including a six-plane inclusion-exclusion reference. Run `mise run test-integration` for the two [specified controls](https://github.com/marek-hanzal/derivean/issues/465), rejection and reindexing at multiple resolutions. The tests use metre-scale geometries. Bounds of 1e-14 to 1e-13 in geometric units cover the small number of cuts and sums. Budgets of 1e-10 kg, 1e-7 J and 1e-12 kg·m/s cover rounding in the specified extensive quantities. They are numerical checks. The independent tile reference integrates a clipped linear height using the difference of two squared positive parts. The right cube center is inside the band from 0.475 to 0.525 m.

Run `mise run test-sections` to print the queries and save the XZ cut at Y = 0.5 m and the front face at Y = 0 m to `.out/app/section.png` and `.out/app/front.png`. Both render after reindexing. The benchmark `.out/app/derivean-section-tests --measure` uses 16³ copies of the separated layers, 49,152 points with two components, 1 m cells, and 4,096 half-box reads with a checked mass sum. Reported field and index sizes include object and vector capacities. They exclude allocator bookkeeping, pointer control blocks, temporary build storage and query results. The validation cost can grow quadratically with points sharing one cell. This workload does not establish a whole-planet budget.
