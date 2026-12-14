# Seeing where physics asks for detail

The standalone [S09e control](https://github.com/marek-hanzal/derivean/issues/505) writes `.out/spatial-accuracy/refinement.html`. Build and run from the checkout root.

```sh
(cd @app && xmake f -m release -y && xmake build -j 2 derivean-spatial-accuracy-tests)
.out/engine/derivean-spatial-accuracy-tests
open .out/spatial-accuracy/refinement.html
```

Open the file directly in a browser. All results, scripts and graphics are embedded. The selectors choose a precomputed native trial. The browser only formats numbers and draws traces and schematics. For the code revision of a regenerated artifact, run `git rev-parse HEAD` in the build checkout. The page carries the inventory revisions and the elapsed seconds relative to the start of each fixture.

## Density and evidence

The cuts run along X from 0 to 1 m at Y = 0.375 m and Z = 0.625 m. The quiet control and every position of the [prescribed S09c–d peak](spatial-accuracy.md#accepted-representation) return 0 kg/m³ for the tracer at X = 0, 0.25, 0.50, 0.75 and 1 m. The native test checks the five actual `readPosition` results exactly. The known trace has affine ramps over a 0.10 m base and a maximum of approximately 2 kg/m³, with the few rounding ulps from the S09d input construction. Quiet carries a certified bound of zero. The observation-only card carries five witnesses and no enclosure for the intervening intervals. It uses the same production activity assessment as the other cards.

Try X = 0.35 and 0.62 m at 0.25 kg/m³. The peak and finer sections follow the witness while all five dots stay fixed. Choose 0.125 kg/m³ to demand a finer readout. At 2.5 kg/m³ the bound permits the coarse approximation even with the peak present. An affirmative quiet decision in the sample-only card, a stationary detail footprint after moving the peak, or an approximation exceeding its stated tolerance would each fail the intended control.

On the preset peak trials, the S02 graph requests a single local split through S03 when the certified maximum exceeds the permitted error of the initial zero approximation. The accuracy box spans 1/64 m on either side of the S09d witness in X and the full Y and Z cross-section. The law reads the full fixture. The displayed parent footprints are measured from the geometry that actually changed between the two committed inventories. The native check compares the component mass before and after the remap and against the independent triangle integral. Each readout queries its own committed candidate for the same prescribed input.

## Error and cost of the cut

Both readouts start from the same five coarse observations and have the same maximum absolute error target in kg/m³. Each candidate section performs a certified S09d range query. The four original sections represent the coarse value zero. Finer sections carry the midpoint of the enclosed minimum and maximum. The certified error is the larger distance to either endpoint, rounded outward. The local readout bisects only failing sections. The uniform readout uses the deepest local level across the full metre, with no charge for a resolution search.

The independent error evaluation uses the prescribed S09c linear profile at every section endpoint and every interior reference knot. This exhausts the possible maxima of the absolute error against each constant. The test checks both the bound and the independent error for every preset. The table counts range calls and shows wall time for the readouts, including the failed parent queries needed by the local search. Broad exact clipping can cost more per call than a narrow query, so calls and milliseconds measure different things. These times are single native runs on short fixtures.

The readout sections describe a one-dimensional approximation. The inventory figures underneath compare three-dimensional remaps through the same S02 and S03 path. The whole-fixture variant selects every parent once from the same starting inventory and uses the same conservative split. Each trial uses the same space tolerance, time transition and independent mass and density checks. The retained byte count uses the field and index storage reported by `@world`. The peak candidate and copied field counts come from the executive and cover its tracked material payloads. They do not measure process-wide peak memory. The whole-fixture variant bisects the same pre-existing tetrahedra across the metre. This preserves their affine field and yields no planetary workload estimate.

## Local load and retained detail

Two prescribed forces of magnitude 8 N act in opposite directions at X = 0.125 and 0.875 m, at the same Y and Z as the density trace. The native test sums the signed force vectors and their moments about the fixture origin. Both results are exactly zero. The largest local force exceeds the preset 5 N decision threshold. This control supplies external load evidence to the spatial graph. Its output concerns the refinement decision rather than mechanical deformation or fracture. [S. Widnall and J. Peraire, 2008, *Angular Impulse and Momentum for a Particle*, MIT 16.07 Dynamics, lecture L10 version 2.0, p. 3, equation (3) and its derivation.](https://ocw.mit.edu/courses/16-07-dynamics-fall-2009/5d437178b3b987828bb1062eb5d020ef_MIT16_07F09_Lec10.pdf#page=3)

The same material store commits three one-second Day Time samples. The first is quiet. The second receives the prescribed forces and refines both load regions. The third receives zero load. The native check compares every retained corner and verifies that the final quiet sample performs no further spatial repair. Compare the first and final rows to see the cost of carrying the detail after the forcing ends.
