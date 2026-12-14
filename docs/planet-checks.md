# Planet run checks

Build and run the short engine controls with `mise run test-engine`. To repeat only the run commands, execute the standalone test binary from the repository root.

```sh
.out/engine/derivean-engine-tests --planet-controls
```

[The transfer model](../@engine/test/planet-run/TransferModel.cpp) runs the existing [S03 energy graph](../@engine/test/calculation-acceptance/StepGraph.hpp) through the same asynchronous [controller](../@engine/src/planet-run/service/RunController.hpp) used by the game. It consumes the controller's prepared physical interval. The test owns the two occupied layers, fault injection, barriers and retained history. Each accepted step has two graph passes and a single 10 J settlement. The energies start at 1,000 and 100 J, reach 950 and 150 J at step 5 and 940 and 160 J at step 6.

[Command checks](../@engine/test/planet-run/CheckPlanetControls.cpp) compare every accepted clock, revision, S01 column, index entry and continuation for a direct start at target 5, +5, +2/+2/+1 and five +1 requests, then one further step. Exact ages use the independent integer factors in [sample time](intervals.md#deep-time-and-day-time).

The worker blocks inside a selected model call. The test reader can then observe the previous commit, request a pause or start a replacement without depending on thread speed. A pending pause must stop at the end of the accepted step. A separate attempt breaks the third energy balance by 1 J, retains the complete second snapshot and resumes to the original target after repair. Two overlapping jumps can accept only one target. Failed creation and late results from a superseded run cannot supply a new world's measurements. The synchronization deadlines bound test failures and have no physical meaning.

The [production socket checks](motion-protocol.md) run separately with `mise run test-mcp`. They compare the same committed sample across native diagnostics, site queries and submitted frames.

## One fixed CPU site

```sh
.out/engine/derivean-engine-tests --planet-query 42 1 14415511680000000 0 -2496000 1872000 2340000
```

The arguments select seed, surface refinements, total steps, target step and planet coordinates X, Y, Z in metres. A final optional argument selects the mixing amplitude. This example reuses the coordinates of [S08 site A](seeded-display.md#geometry-and-point-queries) from `c6c27ce5` on 800 initial volumes at initialization. Requery ownership, depth and composition on the current run. The old measurements apply only to their original inventory. For the next boundary, change the target from 0 to 1 and keep the same coordinates. The [default time division](architecture.md#desktop-lifecycle) makes that interval 10 s. Increasing the target requests more steps of that duration. The [query](../@engine/test/planet-view/QueryPlanet.cpp) starts the production run, waits for the requested boundary and prints one JSON object. Compare the top-level measurements with `game_query.reading` on a separately started run with the same configuration, step, revision and coordinates. Run identities are local to the two processes. The seed, step count, step and revision are decimal strings. The exact seconds and Julian years are reduced rational strings.

[Direct measurements](../@engine/test/planet-view/DirectReading.cpp) bypass the view, renderer and application. They use S01 position ownership and component masses, the committed S04 mixture and phases, S05 acceleration at that position, and the retained [surface reference](surface-height.md). For occupied material, compare both the velocity sampled at XYZ and the mean velocity derived from integrated momentum. The two acceleration contributions and their vector sum belong to the owning volume. Both paths use the same committed acceleration column, so this comparison tests the binding and reporting of forces. Vacuum has no material measurements. The CPU query prints nulls where the socket omits owner fields. A fixed coordinate at a rounded boundary can have different ownership from a surface pick with its one-sided ray. Compare identical query types.

## Whole-planet histories

```sh
.out/engine/derivean-engine-tests --planet-history
```

The [history control](../@engine/test/planet-run/CheckPlanetHistory.cpp) exercises the production model separately from the short command fixture. For seed 42 on 800 initial volumes it compares a direct start at target 5, `+5`, `+2/+2/+1`, five `+1` requests and a route with inspections. Each route continues through step 6. The [comparison](../@engine/test/planet-run/PlanetInventory.cpp) covers geometry, material fields with their spatial coefficients, derived material states, gravity, the exact clock and continuation. A point index alone does not establish correspondence after subdivision.

The same target also runs separate controls with seed 43, twice the default step count, zero mixing, and 200 or 3,200 initial volumes. Doubling the count halves the duration per main step. Compare corresponding accepted boundaries only within one configuration and sequence of physical intervals.

The S09 history control at local revision `c6c27ce5` used eight or sixteen divisions of Deep Time, rest momentum and a stationary inventory after initial refinement. The earlier [production measurements](planet-delivery.md) describe their recorded revisions. For [S10 motion](architecture.md#motion-under-pressure-and-self-gravity), only initialization starts at rest.

Two tests use the [boundary fixture](../@engine/test/planet-restart/FinalIntervalControl.hpp) with seed 42 and 200 initial volumes. It copies a moving inventory, binds the derived columns to that copy and supplies an exact clock. Both inputs omit the intervening ages.

- The history control places the inventory from step 1 at the final Deep Time boundary. Entering Day Time keeps the same matter and clears interval work. The test checks the clock, revision and receipt for each of 128 successive intervals of 1/128 s.
- The [restart control](../@engine/test/planet-restart/PlanetHistory.cpp) places the inventory from step 4 exactly one main step before the end of Deep Time. The production calculation advances the last 10 s. Entering Day Time preserves the instant and matter. Subsequent intervals of 1/128 s use the same physical law.

## Short view controls

The [short view control](../@engine/test/planet-view/ViewControls.cpp) uses two S01 layers with no S04 measurements. A surface pick has zero depth, four ordered crossings, measured zero iron and no phase fraction. A position in the gap has negative height, no depth and a gravitational field. References and gravity from an unrelated inventory must fail even at the same revision number.

The [motion reading check](../@engine/test/planet-view/MotionReadings.cpp) uses two 10 kg owners with prescribed fields that exchange places. A fixed site and a retained owner must give different observations. The first owner has a local X velocity of 2 m/s at the test site and a mean of 3 m/s. Removing the acceleration report must preserve velocity, withhold acceleration readings and prevent projection of the pressure acceleration layer. These are observation checks with prescribed endpoints.

## Step input regression

[The shared input check](../@engine/test/planet-run/CheckStepInputs.hpp) exercises the paused controller at step 2 of 8 and at step 3 of 18,446,744,073,709,551,615. It requires a diagnostic and unchanged target, run, sample, clock and revision after `advance(-1)`, `advance(0)` and `runTo(-1)`. The large count makes an accidental conversion of −1 into an unsigned target observable. Compile-time checks require both commands to accept signed integers and unsigned 64-bit counts, and exclude boolean and floating-point arguments.

Both arguments of `ageYears` exclude boolean and fractional inputs. The control rejects a negative index even when the count is the largest unsigned integer, a negative count and a zero count. The valid age at one step before that largest count is checked by exact cross multiplication.

## Ownership and inspection

Keep the [S08 mixing version](seeded-graph.md) across each accepted step. To test provenance, use two runs with different seeds on the same grid at the same revision. Swapping the entire S04 or S05 column must fail both the next step and projection. Replacing only the last S04 energy or component phases must fail construction of the bound column and projection of the unbound data. Retry with the original snapshot and compare the complete next state.

The [view checks](../@engine/test/planet-view/CheckPlanetView.cpp) inspect site A before and after projection, turn to the far hemisphere, pick a surface, visit half depth and the center, then recover the original anchor. They compare the [ten layers](../@engine/src/planet-view/schema/Layer.hpp), S01 section patches and the selected point against direct readings. The gravity layer uses the volume mean. The additional pressure, gravity and resultant acceleration layers use magnitudes from the motion report. Speed uses the magnitude of the owner’s mean velocity. The inspector also reports the local gravity vector and potential at the exact position, even in vacuum.

A slanted pick at (0.53, 0.44) in the two-layer control moves 0.125 m inward along a radius off the viewing ray. The new XYZ must have its own S01 owner and no inherited intersections. Returning to zero depth must recover the original one-sided measurement and intersections. From below, moving 0.25 m to the top of the lower layer must use the vacuum side of that S01 contact.

The [camera contract](planet-view.md) supplies the marker round-trip allowance of 128 binary64 epsilons times camera depth. Turning a cut through an off-center selection permits 128 epsilons in normalized viewport coordinates and must restore both original axes exactly on return. Depth in the metre-scale control allows eight epsilons times one metre for radial arithmetic. Independent percentage calculations multiply by 100 before division, allowing four epsilons times the expected value for the two rounding orders. The four motion layers have the same relative allowance for the difference between `hypot` and an independent vector norm using products, sums and a square root.

For the selected surface, open a cut at 0.75 radians and aspect ratio 1.6. Change section zoom from 1 to 2, 32, 4 and back to 1. At every stop check both physical spans, the unchanged XYZ, marker coordinates within 128 epsilons and the inverse mapping through both the camera and S01 plane. At unit zoom require the original marker, center of mass and all original cut patches exactly.
