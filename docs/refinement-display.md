# Seeing where physics asks for detail

The standalone [S09e control](https://github.com/marek-hanzal/derivean/issues/505) writes `.out/spatial-accuracy/refinement.html`. Build and run from the checkout root.

```sh
(cd @app && xmake f -m release -y && xmake build -j 2 derivean-spatial-accuracy-tests)
.out/engine/derivean-spatial-accuracy-tests
open .out/spatial-accuracy/refinement.html
```

Open the file directly in a browser. All results, scripts and graphics are embedded. The selectors choose a precomputed native trial. The browser only formats numbers and draws traces and schematics. For the code revision of a regenerated artifact, run `git rev-parse HEAD` in the build checkout. The page carries the inventory revisions and the elapsed seconds relative to the start of each fixture.

## Density and evidence

The cuts run along X from 0 to 1 m at Y = 0.375 m and Z = 0.625 m. Both trials use the original S09d unit cube. The quiet control and every position of the [prescribed S09c–d peak](spatial-accuracy.md#accepted-representation) return 0 kg/m³ for the tracer at X = 0, 0.25, 0.50, 0.75 and 1 m. The native test checks the five actual `readPosition` results exactly. The known trace has affine ramps over a 0.10 m base and a maximum of approximately 2 kg/m³, with the few rounding ulps from the S09d input construction. Quiet carries a certified bound of zero. The observation-only card carries five witnesses and no enclosure for the intervening intervals. It uses the same production activity assessment as the other cards.

Try X = 0.35 and 0.62 m at 0.25 kg/m³. The peak and finer sections follow the witness while all five dots stay fixed. Choose 0.125 kg/m³ to demand a finer readout. At 2.5 kg/m³ the bound permits the coarse approximation even with the peak present. An affirmative quiet decision in the sample-only card, a stationary detail footprint after moving the peak, or an approximation exceeding its stated tolerance would each fail the intended control.

## Error and cost of the cut

Both readouts use the same original, undivided inventory. They start from the same five coarse observations and have the same maximum absolute error target in kg/m³. Each candidate section performs a certified S09d range query. The four original sections represent the coarse value zero. Finer sections carry the midpoint of the enclosed minimum and maximum. The certified error is the larger distance to either endpoint, rounded outward. The local readout bisects only failing sections. The uniform readout uses the deepest local level across the full metre, with no charge for a resolution search.

The independent error evaluation uses the prescribed S09c linear profile at every section endpoint and every interior reference knot. This exhausts the possible maxima of the absolute error against each constant. The test checks both the bound and the independent error for every preset. The table counts range calls and shows wall time for the readouts, including the failed parent queries needed by the local search. Broad exact clipping can cost more per call than a narrow query, so calls and milliseconds measure different things. These times are single native runs on short fixtures.

## The separate 3D control

The affine density is known before any split. For a test calculation that uses one mean tracer density per tetrahedron, measure the volume-weighted root mean square error over the entire test body. The S02 graph requests a split through S03 while the error exceeds the separate 3D target of 0.125 kg/m³. The local request spans 1/64 m on either side of the S09d witness in X and the full Y and Z cross-section. The uniform control requests the entire body from the same starting inventory. Both timed paths evaluate the same error on every attempt and prepare the witness in advance.

For a tetrahedron of volume `V` with density deviations `d_i` between its corners and centroid, the integrated squared error is `V Σ d_i² / 20`. The deviations sum to zero. The degree-two simplex integral gives mean squares of the barycentric weights of 1/10 and mean pair products of 1/20. The computation retains exact arithmetic on the stored binary64 values until reporting the upper-rounded root. [Jean B. Lasserre, 2021, *Simple formula for integration of polynomials on a simplex*, BIT Numerical Mathematics 61, pp. 523–533, theorem 1.1 at degree two, p. 2 in the manuscript.](https://arxiv.org/pdf/1908.06736#page=2)

An independent evaluation uses the prescribed triangle integral of density squared, equal to cross-sectional area times base width times peak density squared divided by three. Subtract the sum of `m_i² / V_i` for the actual inventory, divide by the occupied volume and take the root. Across the original, local and uniform inventories, the two checks must agree within 10⁻¹⁰ kg/m³, allowing for rounding of the stored densities and masses. The tracer mass must also agree with the independent triangle integral. S03 reruns its 3D error check on the new geometry and commits only when it meets the target. An untimed S09d check repeats every final 1D cell range on its corresponding committed 3D partition and checks that both extrema are preserved within 10⁻¹⁰ kg/m³.

For the decimal X coordinates of the ramps, a mixed-axis edge may have a midpoint whose rounded X value moves it off its exact segment. Pure X edges can still have a representable interior point. Transverse splits have no effect on the volume-average density error when every child keeps its parent's centroid in X. The fixture retains the full 1 m² cross-section and checks for new interior X coordinates as well as a lower error.

The geometry check matches each committed tetrahedron to its original support by closed containment of its corners, independently of storage order. The children must have disjoint interiors and exactly cover their parent. The two ramp slabs must split and both background slabs must keep their original corners on the local path. On the uniform path every parent must split. The retained byte count uses the field and index storage reported by `@world`. The peak and copied byte counts cover the executive's tracked material payloads. These fixtures measure neither process-wide memory nor planetary workload.

## Local load and retained detail

Two prescribed forces of magnitude 8 N act in opposite directions at X = 0.125 and 0.875 m, at the same Y and Z as the density trace. The native test sums the signed force vectors and their moments about the fixture origin. Both results are exactly zero. The largest local force exceeds the preset 5 N decision threshold. This control supplies external load evidence to the spatial graph. Its output concerns the refinement decision rather than mechanical deformation or fracture. [S. Widnall and J. Peraire, 2008, *Angular Impulse and Momentum for a Particle*, MIT 16.07 Dynamics, lecture L10 version 2.0, p. 3, equation (3) and its derivation.](https://ocw.mit.edu/courses/16-07-dynamics-fall-2009/5d437178b3b987828bb1062eb5d020ef_MIT16_07F09_Lec10.pdf#page=3)

The same material store commits three one-second Day Time samples. The first is quiet. The second receives the prescribed forces. Each load keeps requesting its slab while any original parent remains there. The committed geometry must split both outer slabs, preserve each parent of the two middle slabs and cover every original support. The third receives zero load. Each tetrahedron in that partition must retain its corners through the final quiet sample. Compare the first and final rows to see the cost of carrying the detail after the forcing ends.
