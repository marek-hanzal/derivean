# Refinement control checks

The [S09e controls](https://github.com/marek-hanzal/derivean/issues/505) run in the native spatial accuracy test executable. Build and run from the checkout root.

```sh
(cd @app && xmake f -m release -y && xmake build -j 2 derivean-spatial-accuracy-tests)
.out/engine/derivean-spatial-accuracy-tests
```

The test prints the position, accuracy, work, retained bytes and failure location for the controlled cases.

## Density and evidence

The cuts run along X from 0 to 1 m at Y = 0.375 m and Z = 0.625 m. Both trials use the original S09d unit cube. The quiet control and every position of the [prescribed S09c–d peak](spatial-accuracy.md#accepted-representation) return 0 kg/m³ for the tracer at X = 0, 0.25, 0.50, 0.75 and 1 m. The native test checks the five actual `readPosition` results exactly. The known trace has affine ramps over a 0.10 m base and a maximum of approximately 2 kg/m³, with the few rounding ulps from the S09d input construction. Quiet carries a certified bound of zero. The test reduces the five sample values to their maximum and supplies it to the production activity assessment as one lower-bound witness for the maximum density. The upper bound between sample points is unknown.

The checks cover peaks at X = 0.31, 0.35, 0.41, 0.58, 0.62 and 0.68 m. The peak and finer sections follow that position while the five coarse observations stay fixed. Cut tolerances of 0.125, 0.25 and 0.5 kg/m³ require additional detail. The local strategy needs fewer sections than the uniform strategy at each of those tolerances. Both strategies retain the four coarse sections at 2.5 kg/m³. Observations alone leave every one of these decisions unresolved.

## Error and cost of the cut

Both readouts use the same original, undivided inventory. They start from the same five coarse observations and have the same maximum absolute error target in kg/m³. Each candidate section performs a certified S09d range query. The four original sections represent the coarse value zero. Finer sections carry the midpoint of the enclosed minimum and maximum. The certified error is the larger distance to either endpoint, rounded outward. The local readout bisects only failing sections. The uniform readout uses the deepest local level across the full metre, with no charge for a resolution search.

The independent error evaluation uses the prescribed S09c linear profile at every section endpoint and every interior reference knot. This exhausts the possible maxima of the absolute error against each constant. The test checks both the bound and the independent error for every position and tolerance. The test counts range calls and reports wall time for the readouts, including the failed parent queries needed by the local search. Broad exact clipping can cost more per call than a narrow query, so calls and milliseconds measure different things. These times are single native runs on short fixtures.

## The separate 3D control

The affine density is known before any split. For a test calculation that uses one mean tracer density per tetrahedron, measure the volume-weighted root mean square error over the entire test body. The S02 graph requests a split through S03 while the error exceeds the separate 3D target of 0.125 kg/m³. The local request spans 1/64 m on either side of the S09d witness in X and the full Y and Z cross-section. The uniform control requests the entire body from the same starting inventory. Both timed paths evaluate the same error on every attempt and prepare the witness in advance.

The two requests use the same fixed directional metric. The X scale is the distance over which the prescribed ramp changes by the error target, `0.125 kg/m³ / (40 kg/m⁴) = 0.003125 m`. Density is constant along Y and Z, so the scale in each direction is the full body width of 1 m. The subdivision ranks eligible edges by the sum of squared displacements divided by their squared scales. The full-body RMS check still decides when the trial can commit. These scales describe the prescribed tracer profile. The local load control uses the standard isotropic metric.

For a tetrahedron of volume `V` with density deviations `d_i` between its corners and centroid, the integrated squared error is `V Σ d_i² / 20`. The deviations sum to zero. The degree-two simplex integral gives mean squares of the barycentric weights of 1/10 and mean pair products of 1/20. The computation retains exact arithmetic on the stored binary64 values until reporting the upper-rounded root. [Lasserre (2021), theorem 1.1 at degree two, p. 2 of preprint v2 (2020), in credits](credits.md#spatial-accuracy-and-refinement).

An independent evaluation uses the prescribed triangle integral of density squared, equal to cross-sectional area times base width times peak density squared divided by three. Subtract the sum of `m_i² / V_i` for the actual inventory, divide by the occupied volume and take the root. Across the original, local and uniform inventories, the two checks must agree within 10⁻¹⁰ kg/m³, allowing for rounding of the stored densities and masses. The tracer mass must also agree with the independent triangle integral. S03 reruns its 3D error check on the new geometry and commits only when it meets the target. An untimed S09d check repeats every final 1D cell range on its corresponding committed 3D partition and checks that both extrema are preserved within 10⁻¹⁰ kg/m³.

For the decimal X coordinates of the ramps, a mixed-axis edge may have a midpoint whose rounded X value moves it off its exact segment. Pure X edges can still have a representable interior point. Transverse splits have no effect on the volume-average density error when every child keeps its parent's centroid in X. The fixture retains the full 1 m² cross-section and checks for new interior X coordinates as well as a lower error.

The geometry check matches each committed tetrahedron to its original support by closed containment of its corners, independently of storage order. The children must have disjoint interiors and exactly cover their parent. The two ramp slabs must split and both background slabs must keep their original corners on the local path. On the uniform path every parent must split. The retained byte count uses the field and index storage reported by `@world`. The peak and copied byte counts cover the executive's tracked material payloads. These fixtures measure neither process-wide memory nor planetary workload.

## Local load and retained detail

Two prescribed forces of magnitude 8 N act in opposite directions at X = 0.125 and 0.875 m, at the same Y and Z as the density trace. The native test sums the signed force vectors and their moments about the fixture origin. Both results are exactly zero. The largest local force exceeds the 5 N decision threshold. This control supplies external load evidence to the spatial graph. Its output concerns the refinement decision rather than mechanical deformation or fracture. [Widnall and Peraire (2008), lecture L10, p. 3, derivation of equation (3), in credits](credits.md#spatial-accuracy-and-refinement).

The same material store commits three one-second Day Time samples. The first is quiet. The second receives the prescribed forces. Each load keeps requesting its slab while any original parent remains there. The committed geometry must split both outer slabs, preserve each parent of the two middle slabs and cover every original support. The third receives zero load. Each tetrahedron in that partition must retain its corners through the final quiet sample. Compare the first and final rows to see the cost of carrying the detail after the forcing ends.
