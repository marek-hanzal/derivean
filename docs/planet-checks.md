# Planet run checks

Build and run the short engine controls with `mise run test-engine`. To repeat only the run commands, execute the standalone test binary from the repository root.

```sh
.out/engine/derivean-engine-tests --planet-controls
```

[The transfer model](../@engine/test/planet-run/TransferModel.cpp) runs the existing [S03 energy graph](../@engine/test/calculation-acceptance/StepGraph.hpp) through the same asynchronous [controller](../@engine/src/planet-run/service/RunController.hpp) used by the game. It consumes the controller's prepared physical interval. The test owns the two occupied layers, fault injection, barriers and retained history. Each accepted step has two graph passes and a single 10 J settlement. The energies start at 1,000 and 100 J, reach 950 and 150 J at step 5 and 940 and 160 J at step 6.

[Command checks](../@engine/test/planet-run/CheckPlanetControls.cpp) compare every accepted clock, revision, S01 column, index entry and continuation for a direct start at target 5, +5, +2/+2/+1 and five +1 requests, then one further step. Exact ages use the independent integer factors in [sample time](intervals.md#deep-time-and-day-time).

The worker blocks inside a selected model call. The test reader can then observe the previous commit, request a pause or start a replacement without depending on thread speed. A pending pause must stop at the end of the accepted step. A separate attempt breaks the third energy balance by 1 J, retains the complete second snapshot and resumes to the original target after repair. Two overlapping jumps can accept only one target. Failed creation and late results from a superseded run cannot supply a new world's measurements. The synchronization deadlines bound test failures and have no physical meaning.

## One fixed CPU site

```sh
.out/engine/derivean-engine-tests --planet-query 42 1 8 0 -2496000 1872000 2340000
```

The arguments select seed, surface refinements, total steps, target step and planet coordinates X, Y, Z in metres. This example uses [S08 site A](seeded-display.md). The [query](../@engine/test/planet-view/QueryPlanet.cpp) starts the production run, waits for the requested boundary and prints one JSON object. Compare the top-level measurements with `game_query.reading` on a separately started run with the same configuration, step, revision and coordinates. Run identities are local to the two processes. The 64-bit integers are decimal strings. The exact seconds and Julian years are reduced rational strings.

[Direct measurements](../@engine/test/planet-view/DirectReading.cpp) bypass the view, renderer and application. They use S01 position ownership and component masses, the committed S04 mixture and phases, S05 acceleration at that position, and the retained [surface reference](surface-height.md). Vacuum has null material and depth values. A fixed coordinate at a rounded boundary can have different ownership from a surface pick with its one-sided ray. Compare identical query types.

## Whole-planet histories

```sh
.out/engine/derivean-engine-tests --planet-history
```

This opt-in test retains the year-zero sample and each of the first six steps. The [recorder](../@engine/test/planet-run/CheckPlanetHistory.cpp) delegates to the production model inside the run controller. A new call must use exactly the preceding result as its base. Each requested stop must expose the same handle. This captures intermediate results even if a reader never saw them on screen.

For seed 42, four shells, refinement 1 and eight steps, compare a direct target of 5 with +5 from zero, +2/+2/+1 and five +1 commands. Follow each route with +1. At every boundary the [inventory comparison](../@engine/test/planet-run/PlanetInventory.cpp) checks the revision and exact clock, all S01 fields and index data, the continuation, shell map, surface reference, every S04 state and constituent phase, and every S05 mass and mechanical result. It also checks rest momentum and recomputes the [S08 totals](seeded-checks.md) at 100 decimal digits. The same-grid replay comparisons use exact equality. The independent prescribed mass checks use the S08 relative allowance of 16 binary64 epsilons.

The test compares year zero for seeds 42 and 43 to the S08 initializer with a separate store and one worker. It runs the 16-step clock on 800 volumes and checks 200 and 3,200 volumes on their own grids. Each retains its own initial inventory while the graph has no law producing transfers. The short 10 J control above tests nontrivial changes.

A separate production run starts at step 2, takes +1 and +2, runs to 7, then requests +5. The final Deep Time clock must still be exactly 4,568,000,000 Julian years. Explicit Day Time entry preserves the same matter handle. Each of 128 subsequent intervals adds exactly 1/128 s and one revision. Every accepted state is compared against the end of Deep Time.

The [short view control](../@engine/test/planet-view/ViewControls.cpp) uses two S01 layers with no S04 measurements. A surface pick has zero depth, four ordered crossings, measured zero iron and no phase fraction. A position in the gap has negative height, no depth and a gravitational field. References and gravity from an unrelated inventory must fail even at the same revision number.

## Step input regression

[The shared input check](../@engine/test/planet-run/CheckStepInputs.hpp) exercises the paused controller at step 2 of 8 and at step 3 of 18,446,744,073,709,551,615. It requires a diagnostic and unchanged target, run, sample, clock and revision after `advance(-1)`, `advance(0)` and `runTo(-1)`. The large count makes an accidental conversion of −1 into an unsigned target observable. Compile-time checks require both commands to accept signed integers and unsigned 64-bit counts, and exclude boolean and floating-point arguments. The history test repeats the step 2 case with seed 42 on 200 and 800 volumes.

Both arguments of `ageYears` exclude boolean and fractional inputs. The control rejects a negative index even when the count is the largest unsigned integer, a negative count and a zero count. The valid age at one step before that largest count is checked by exact cross multiplication.

## Ownership and inspection

The history check retains the [S08 mixing version](seeded-graph.md) through every step and Day Time tick. At steps 2 and 5, use the 200-volume runs for seeds 42 and 43 at the same revision. Swapping the entire S04 or S05 column must fail both the next step and projection. Replacing only the last S04 energy or component phases must fail construction of the bound column and projection of the unbound data. Retry with the original snapshot and compare the complete next state.

The [view checks](../@engine/test/planet-view/CheckPlanetView.cpp) inspect site A before and after projection, turn to the far hemisphere, pick a surface, visit half depth and the center, then recover the original anchor. At steps 2, 3 and 5 they retain the same cut and XYZ through +1 and +2. They check every value in all six layers, S01 section patches and the selected point against direct measurements. The gravity layer uses the volume mean. The inspector also reports acceleration and potential at the exact position, even in vacuum.

A slanted pick at (0.53, 0.44) in the two-layer control moves 0.125 m inward along a radius off the viewing ray. The new XYZ must have its own S01 owner and no inherited intersections. Returning to zero depth must recover the original one-sided measurement and intersections. From below, moving 0.25 m to the top of the lower layer must use the vacuum side of that S01 contact.

The [camera contract](planet-view.md) supplies the marker round-trip allowance of 128 binary64 epsilons times camera depth. Turning a cut through an off-center selection permits 128 epsilons in normalized viewport coordinates and must restore both original axes exactly on return. Depth in the metre-scale control allows eight epsilons times one metre for radial arithmetic. Independent percentage calculations multiply by 100 before division, allowing four epsilons times the expected value for the two rounding orders.

For the selected surface at step 2, open a cut at 0.75 radians and aspect ratio 1.6. Change section zoom from 1 to 2, 32, 4 and back to 1. At every stop check both physical spans, the unchanged XYZ, marker coordinates within 128 epsilons and the inverse mapping through both the camera and S01 plane. At unit zoom require the original marker, center of mass and all original cut patches exactly.
