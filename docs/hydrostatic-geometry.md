# From enclosed volume to occupied tetrahedra

[Build the geometry](../@simulation/src/hydrostatic-geometry/fn/HydrostaticGeometry.hpp) once after [spherical equilibrium](credits.md#hydrostatic-equilibrium) converges. Supply one `GeometryLayer` per radial **shell** from the center out. Each borrows component masses in kg and carries the shell volume in m³ and internal energy in J. A change of composition at a shell boundary stays there. The conversion has no pressure, temperature, phase, radius or density input. Momentum starts at zero.

Pass the returned `points` and `layout` together to [S01](matter.md#committed-inventory). For a standalone check, call `commitMatter(view, geometry.points, geometry.layout)` on an empty private view and require success before any read. The candidate must still pass S01, including the [separating axis test](credits.md#geometry-and-numerical-methods) of Eberly, §4, listing 2. In the graph only a jointly verified sample can be published. `layerByPoint` indexes the input shells from zero in this candidate's point order. Keep it with the initialization diagnostics. The evolving inventory needs no shell mapping or radial reset.

## Partition

The [angular mesh](../@simulation/src/hydrostatic-geometry/fn/ShellSurface.cpp) follows the [S05 sphere construction](gravity-spheres.md#geometry). With φ² = φ + 1 take the cyclic permutations of (0, ±1, ±φ). Eight triangles lie in octants. For each of three coordinate planes, four triangles join (0, ±1, sφ) to (tφ, 0, s) in cyclic coordinates, for independent signs s and t. All edges have length 2. Normalize the vertices and split each triangle into four at normalized edge midpoints on each refinement. The face count is T = 20 × 4^level.

At unit circumradius let U be the sum of volumes from each face to the origin. For shell volumes Vᵢ use compensated sums Wᵢ = Σⱼ≤ᵢ Vⱼ. Multiplying the unit mesh by bᵢ = ∛(Wᵢ/U) m encloses exactly Wᵢ in real arithmetic because volume scales cubically. The spherical comparison radius is ∛(3Wᵢ/(4π)) m. A local interface follows the planar facets. Neither the angular mesh nor its scale depends on the empty margin or spatial index.

[Order](../@simulation/src/hydrostatic-geometry/fn/HydrostaticGeometry.cpp) each face by the lexicographically greater of each unit direction and its opposite. This orders every shared edge consistently and gives antipodal faces matching diagonals. For ordered directions u,v,w and consecutive scales a,b write A,B,C for bu,bv,bw and D,E,F for au,av,aw. The output order is shell, face and then the pieces below.

| Region | Corners in S01 order | Volume divided by abs(det(u,v,w))/6 |
| --- | --- | --- |
| First shell only | origin, A, B, C | b³ |
| Inner piece | D, E, F, A | a²(b−a) |
| Middle piece | E, F, A, B | ab(b−a) |
| Outer piece | F, A, B, C | b²(b−a) |

The two internal cuts EFA and FAB partition the convex frustum as in [S01](matter.md#intersections-and-balances). For instance, along directions u,v the shared wall uses diagonal EA on both sides. Adjacent shells share the same three coordinates across each triangle. The three volume factors sum to b³−a³. Only the first T points include the origin. With N shells the result contains T(3N−2) occupied points. No surface cells are filled through their bounding boxes. [Volume reads](matter.md#intersections-and-balances) clip partial intersections.

The furthest surface point is a vertex. The nearest point on each face is the perpendicular foot from the origin because these triangles are acute. To see the refinement bound, take two normalized midpoints x,y of edges (u,v) and (u,w), allowing v = u for a corner. For maximum parent chord L, normalization gives |x−y| ≤ |v−w|/√(4−L²). Inverting gives v = 2(x·u)x−u and likewise for w. The difference of the two line projections has operator norm sin(angle(x,y)) ≤ |x−y|, hence |v−w| ≤ 2|x−y|. Thus each shortest chord falls by at most a factor two and 1/L² grows to at least 4/L²−1. Starting with L₀ = 2/√(1+φ²), the ratio of longest to shortest edge stays below 1/√(1−L₀²/3) < √2.

## Inventory and numerical limits

For each actual tetrahedron measure v with the [S01 determinant](credits.md#geometry-and-numerical-methods). Powell and Abel (2015), [§3.3, equations 3.2 and 3.3](https://arxiv.org/pdf/1412.4941#page=15), give the volume and the constant integrand case. Their §4.2 explains cancellation in absolute coordinates. S01 uses differences from a corner. Multiply each component mass and the signed energy by v/Vᵢ. This preserves the local composition, density and energy per unit mass to floating-point rounding. Zero amounts stay zero. Positive component masses and nonzero energy must remain normal binary64 values after splitting.

The implementation reports the largest |Σv−Vᵢ|/Vᵢ, using the [compensated sums](matter.md#intersections-and-balances) from S01. Before rounding each inventory product its relative discrepancy per nonzero component or energy is the same signed volume discrepancy. For cancelling energies compare the absolute error against the sum of absolute contributions. A [numerical guard](../@simulation/src/hydrostatic-geometry/constant/LayerVolumeTolerance.hpp) requires 40 bits of relative agreement per shell, 2⁻⁴⁰ ≈ 9.095 × 10⁻¹³. This reserves 12 of the 52 binary64 fraction bits for coordinate, determinant and boundary subtraction losses. It is a rejection budget, independent of the radial iteration and of the much larger physical shape error. A thin shell can amplify scale rounding by order b/(b−a). A collapsed separation, unrepresentable point or excess discrepancy rejects the candidate. `GeometryError.layer` identifies the affected shell when available. The discrepancy message includes both volumes. No redistribution among cells masks a failure.

The sparse index covers ±(largest surface radius + empty margin) on each axis. Its cell width equals the largest axis span over the tetrahedra. One point spans at most two cells per axis in exact arithmetic. The reference budget allows three per axis for rounding at a cell plane. Reject invalid margins, unrepresentable coverage and counts outside the S01 point index range. Allocation can still fail within this range. Increasing angular resolution multiplies work and storage by four per level. Each central fan also shares one vertex, so [gravity cost](gravity-scaling.md) requires its own measurement.

## Reproducing the geometry checks

Local CPU measurements at `37733e90`, macOS arm64, Apple M3 Max, Apple Clang 21 release. Build with `mise run test-core`. All controls below use a fixed input with no seed or time advance. The standalone measurements include S01. They exclude S05 mechanics, the rendering path and any graph publication.

### Coverage and local shape

Use 10²² kg at 4,000 kg/m³ in four shells with boundaries q = (i/4)³, two component mass fractions 0.7 and 0.3 and specific internal energy −1,000 J/kg. Each row uses the same radial volume. The equal-volume radius R is 841,945.15048 m. At each refinement bisect [0,2R] 52 times with `readPosition`, looking for the transition to the next shell or to vacuum. Distances below are in metres.

| Faces | Points | Minimum | Maximum | Ray (1,0,0) | Ray (1,1,1) | Ray (2,3,6) | Maximum shell volume error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 200 | 790860.677 | 995225.856 | 846589.679 | 790860.677 | 871697.829 | 1.78 × 10⁻¹⁶ |
| 80 | 800 | 822806.283 | 880786.372 | 880786.372 | 822806.283 | 846486.867 | 3.45 × 10⁻¹⁶ |
| 320 | 3200 | 836542.527 | 851662.130 | 851662.130 | 836542.527 | 848332.690 | 3.55 × 10⁻¹⁶ |

Group sorted face triples by their stored coordinates. Every internal triangle had two owners with opposite orientation, every free triangle one. Each shell boundary had T triangles. Compare the bisection with the first positive supporting-plane intersection along each unit ray. Include the other two coordinate axes, (−2,−3,−6), (−5,2,−1) and (0,1,φ). Repeat with an extra 10R of empty margin. The largest distance disagreement was 3.5 × 10⁻¹⁰ m across the three meshes, the 80-face cases with 1, 8 and 16 shells and the following two-density control. All point owners and stored inventories were unchanged by the margin. The center read belonged to the first shell.

For the two-density control split at q = 0.5. Use two equal steps in ∛q on each side, 8,000 and 4,000 kg/m³, first component fractions 1 and 0.3, specific energies −1,000 and +200 J/kg. Center a 10 km cube at every composition and free-face centroid. A plane through the cube center splits its volume equally. S01 gave a full cube at the interface and half at the surface within 1.89 × 10⁻¹⁴ of the query volume. The relative mean density error against 6,000 and 2,000 kg/m³ was below 3.78 × 10⁻¹⁴. Use a section from the centroid spanning one eighth of each of the two edges from the first outer vertex. Move it 1 µm along either unit normal. Each occupied side returned exactly its expected shell and area. The vacuum side was empty. These offsets resolve the two sides explicitly. A rounded centroid need not lie on its face. For instance, the first free face at level zero gave an X displacement of 5.82 × 10⁻¹¹ m into vacuum. An exactly coincident section has the separate [S01 ownership rule](matter.md#precision-and-reproducibility).

### Profiles from S04

Use 10²² kg, `evaluateMaterial`, 4 GPa initial estimate, 128 sweeps maximum, relative tolerance 10⁻¹² and four shells equally spaced in ∛q. For the third case use two such steps per composition interval, pure Fe through q = 0.5 then 30% Fe and 70% Mg₂SiO₄ by mass. The table uses 80 faces. Recompute the equivalent radius from `readVolume` over the coverage, then use the same bisection on the committed fields. All distances are in metres.

| Input | Sweeps | Radial radius | Equal-volume radius | Ray (1,0,0) | Ray (1,1,1) | Ray (2,3,6) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Fe 1500 K | 8 | 680475.080 | 680475.080 | 711867.247 | 665006.706 | 684145.776 |
| Fe 2400 K | 9 | 708313.950 | 708313.950 | 740990.400 | 692212.750 | 712134.818 |
| Two compositions 2400 K | 9 | 818768.929 | 818768.929 | 856540.968 | 800156.897 | 823185.626 |

The q = 0.5 change of composition at radial radius 561104.637 m was at 586989.922, 548349.760 and 564131.412 m on these rays. Over 20, 80 and 320 faces for all three profiles, the largest relative discrepancies were below 9.36 × 10⁻¹⁶ per shell volume, 3.88 × 10⁻¹⁶ for the whole occupied volume, 6 × 10⁻¹⁶ per total component mass, 3.49 × 10⁻¹⁶ for total energy and 2.86 × 10⁻¹⁶ per local density. `recoverMaterialStates` on all 12,600 S01 points gave maximum differences below 0.000384 Pa and 4.46 × 10⁻¹¹ K from the shell samples. These check arithmetic consistency with [S04](thermodynamics.md). They provide no independent validation of a material law.

Measure shape by the longest edge divided by the smallest altitude of each tetrahedron, using 3v/area for the altitude to each face. For 20, 80 and 320 faces the worst ratios over the two Fe profiles were 6.04, 3.65 and 5.17. For the two compositions they were 9.58, 4.94 and 5.20. Refining only the surface can eventually produce narrow central cones.

### Radial refinement and conditioning

Use [the analytical control](../@simulation/test/hydrostatic-analytical/ControlMaterial.hpp) with `Control::polytrope`, 10²² kg, 500 MPa initial pressure, `refinedBoundaries`, 128 sweeps maximum and relative tolerance 10⁻¹¹. Keep 80 faces. [Chavanis, Appendix D, D37–D39](https://arxiv.org/pdf/1810.08948#page=51) gives the [index-one solution](credits.md#hydrostatic-controls). With K = 100 Pa·m⁶/kg² and the [S05 value of G](credits.md#physical-constants-and-blackbody-color) held fixed, the comparison radius √(πK/(2G)) is 1,534,112.03 m. All inputs to the geometry remain extensive shell quantities. For each point evaluate K(m/v)² from its committed mass and volume. The pressure discrepancy below compares against the corresponding shell sample. The radius discrepancy includes the radial integration error. Local surface deviations are separate.

| Shells | S01 points | Equal-volume radius (m) | Relative radius error | Maximum relative pressure discrepancy | Worst edge / altitude |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 800 | 1474339.962 | 0.038962 | 5.56 × 10⁻¹⁶ | 10.21 |
| 8 | 1760 | 1503471.407 | 0.019973 | 5.56 × 10⁻¹⁶ | 37.28 |
| 16 | 3680 | 1521126.935 | 0.008464 | 4.45 × 10⁻¹⁶ | 143.27 |
| 32 | 7520 | 1529320.324 | 0.003123 | 6.67 × 10⁻¹⁶ | 561.74 |
| 64 | 15200 | 1532497.477 | 0.001052 | 6.67 × 10⁻¹⁶ | 2223.47 |

At 64 shells all eight combinations of 10²² and 2 × 10²² kg with 0.1, 0.5, 1 and 2.5 GPa initial pressure passed S01. The largest relative shell volume discrepancy was 4.92 × 10⁻¹³. Total mass and energy agreed within 2.23 × 10⁻¹⁶ relative and the point pressure comparison within 8.89 × 10⁻¹⁶. The eight runs took 7.33 s together with a peak of 14.03 MB resident. These thin volumes test conversion only. For comparison, four shells equally spaced in ∛q at 80 faces reduce the worst edge to altitude ratio to 3.76 but increase the radius error to 8.32%. The gravity workload needs a separate choice of both resolutions.

At 128 shells some combinations exceeded the volume limit. At 256 shells, 20 faces, 10²² kg and 1 GPa initial pressure, shell 254 from zero requested 3,082,917,697,806,876 m³ and occupied 3,082,917,697,813,416 m³. The relative difference 2.1214 × 10⁻¹² caused rejection. The last radial shell was only 28.77 m thick at a radius near 1.53 × 10⁶ m. The exact rejection location can depend on rounding. A successful high-resolution radial calculation alone does not establish a representable or mechanically suitable 3D mesh.

### Construction cost

Use the four-shell constant-density mixture above, zero margin, and an empty view per repetition. Time construction and S01 commit separately on one thread. Take the median of 31 calls after one warm-up. Storage is the sum of `materialStorageBytes` and `indexStorageBytes`. Peak residence from macOS `time -l` includes the executable, inputs and outputs in a separate process per row.

| Points | Construction (µs) | S01 commit (ms) | S01 storage (bytes) | Peak residence (MB) |
| ---: | ---: | ---: | ---: | ---: |
| 200 | 7.46 | 1.095 | 44208 | 2.28 |
| 800 | 24.42 | 3.145 | 179488 | 2.59 |
| 3200 | 98.71 | 15.222 | 738288 | 3.80 |
