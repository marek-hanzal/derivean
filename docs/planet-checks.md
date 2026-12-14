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
