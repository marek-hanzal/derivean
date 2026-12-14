# Planet run checks

Build and run the short engine controls with `mise run test-engine`. To repeat only the run commands, execute the standalone test binary from the repository root.

```sh
.out/engine/derivean-engine-tests --planet-controls
```

[The transfer model](../@engine/test/planet-run/TransferModel.cpp) runs the existing [S03 energy graph](../@engine/test/calculation-acceptance/StepGraph.hpp) through the same asynchronous [controller](../@engine/src/planet-run/service/RunController.hpp) used by the game. It consumes the controller's prepared physical interval. The test owns the two occupied layers, fault injection, barriers and retained history. Each accepted step has two graph passes and a single 10 J settlement. The energies start at 1,000 and 100 J, reach 950 and 150 J at step 5 and 940 and 160 J at step 6.

[Command checks](../@engine/test/planet-run/CheckPlanetControls.cpp) compare every accepted clock, revision, S01 column, index entry and continuation for a direct start at target 5, +5, +2/+2/+1 and five +1 requests, then one further step. Exact ages use the independent integer factors in [sample time](intervals.md#deep-time-and-day-time).

The worker blocks inside a selected model call. The test reader can then observe the previous commit, request a pause or start a replacement without depending on thread speed. A pending pause must stop at the end of the accepted step. A separate attempt breaks the third energy balance by 1 J, retains the complete second snapshot and resumes to the original target after repair. Two overlapping jumps can accept only one target. Failed creation and late results from a superseded run cannot supply a new world's measurements. The synchronization deadlines bound test failures and have no physical meaning.
