# Mechanical intervals in one planet run

## Boundaries and units

[PlanetModel](../@engine/src/planet-run/fn/PlanetModel.cpp) starts from the
[S08 publication](seeded-graph.md) on the selected grid. It evaluates
`advanceMotion(matter, revision, 0)` for the instantaneous pressure and
gravity columns and verifies that the matter handle and time are unchanged.
Restoration evaluates the same instant. Each positive
[Deep Time or Day Time interval](intervals.md#deep-time-and-day-time)
uses one [S02 plan](../@simulation/src/motion-graph/fn/MotionGraph.hpp)
and one private S03 store. Changing the clock mode alone retains the
acceleration, clears the previous interval work and keeps the revision.

1. S09e inspects the current material contacts and settles the inventory.
   The [request law](../@simulation/src/motion-accuracy/fn/MotionAccuracy.cpp)
   owns the spatial criterion. Each repair invalidates any derived stage.
   [Layer labels](../@engine/src/planet-run/fn/RefinedPlanetLayers.cpp)
   follow actual parent and child indices. They identify material origin
   even when the new geometry crosses an initial shell boundary.
2. The [motion node](../@simulation/src/motion-graph/fn/MotionGraph.cpp)
   evaluates a single [mechanical step](../@simulation/src/planet-motion-stage/fn/AdvanceMotionStage.cpp).
   The starting stage contains S04, S05, the connected mesh and forces.
   A retry reuses this stage. An accepted endpoint becomes the next start
   only on the identical immutable matter view inside that S03 attempt.
   Only the just completed step is kept alive. There is no lookup by seed,
   revision, time or material values. Publication and restart end the reuse.
3. [S03 cuts](../@simulation/src/motion-graph/fn/MotionBoundary.cpp) use the
   law's suggested offset in seconds. Divide its exact binary64 value by the
   exact duration of the current occurrence before binding the position to
   the root. This permits off-centre contacts. The epoch never enters
   floating-point subtraction. The law receives each positive duration
   rounded once to binary64 seconds. An unrepresentable S02 position, a
   nonpositive or nonfinite duration or a cut outside the open interval
   rejects the whole request.
4. [The integral](../@simulation/src/motion-graph/fn/RecordMotion.cpp)
   checks exact contiguity and coverage. It accumulates the accepted pressure
   and gravity work in J and both vector impulses in kg·m/s per persistent
   owner, in physical time order, with the [compensated sum](credits.md#geometry-and-numerical-methods).
   Each step passes the [mechanical balance](../@simulation/src/motion-balance/fn/CheckMotionBalance.cpp)
   before acceptance. The accumulated work and the start and end mechanics
   must pass it again over the entire interval. Only the last acceleration
   in m/s² describes the new instant.
5. The [bindings](../@engine/src/planet-run/fn/PlanetBindings.cpp) require
   unchanged component identities, masses and order during motion. The
   final inventory, its index, the clock and the revision commit together.
   A fresh gravity field on the revision must have the same ordered sources
   as the accepted stage. S04 is checked against the new fields. The
   [service](planet-run.md) makes these columns and the measured surface
   available together, or retains the previous snapshot on failure.

The isolated energy is the sum of internal, kinetic and S05 binding energies.
The binding integral contains the factor ½. Pressure work changes internal
energy. Gravitational work measures conversion during the accepted motion.
Adding it as another stored energy would count that conversion twice.
[Mullen, Hanawa and Gammie (2021)](credits.md#isolated-gravitational-field),
§2.1 equations 9–11 and the text following equation 57, tie gravitational
work to the transported mass. In these moving volumes only the solved
trajectories contribute work. A pure S09e partition has no physical duration.
Its [binding energy check](../@engine/src/planet-run/fn/GravitationalRemapAllowance.hpp)
compares the old inventory and the final starting partition independently
of the drift. The latter supplies the displacement origin and the initial
mechanics of the work integral.

## Resolution and rejection

For an interval that needs a cut, the executive estimates admission using
the [local stable duration](../@simulation/src/planet-motion-stage/fn/StepResolution.cpp)
and any smaller configured step limit. It reserves one step for each pending
sibling. If the requested seconds exceed the remaining step count times the
current limit in seconds, it rejects the request. This is a conservative
work policy at the present rates. Future rates can change in either direction.
Both the number of accepted steps and the number of subdivisions are bounded.
The [production limit](../@simulation/src/planet-motion/schema/MotionLimits.hpp)
is 4,096 steps. The law and the graph permit up to 24 retries at an unchanged
start. No duration is credited for a rejected trial.

[Planet limits](../@engine/src/planet-run/fn/PlanetDerivation.cpp) allow
up to four times the initial owner count, the capacity of two complete binary
generations. Allocation follows local demand. S09e additionally limits
repairs to 32, retained material and index storage to 64 MiB, and charges
its copy, search and partition work plus one unit per time cut. The graph
allows a pass per node on each leaf, each internal cut and each repair.
These counters bound the S09e work and the retained S01 payload. Process
memory also includes the force, mesh and integration workspaces.

A spatial split requested after the first accepted drift would require
redistributing previous impulses and work to descendants. Lacking an
integral over those descendant trajectories, this case rejects the entire
root. A smaller requested interval can place the split at a new starting
boundary. A state outside S04 validity can still fail at any resolution.
Reducing the step duration cannot extend the range of a material law.

## Historical controls with the initial planet at c6c27ce5

All measurements below use the original S07/S08 at `c6c27ce5`, with
initial mixing algorithm 1, total mass 0.85 × 5.97217 × 10²⁴ kg, Fe mass
fraction 0.30 and potential temperature 2,400 K. They record the earlier
initial condition only. The S10 stage at `225d3b6f` supplied the first
200-volume comparison, `4ee89772` the reuse comparison and 800-volume
check, and `3be8556f` the mode and subdivision controls.

### Initial column check

Compare the pressure recovered from the original S08 fields and the S05
binding energy in the motion stage with the corresponding S08 initialization
columns on the same inventory. Use four shells, the default mixing amplitude
and `evaluateStage` directly on `initial.sample->matter`. The table gives
the largest absolute relative pressure difference over all owners and the
absolute relative difference in total binding energy. Each denominator is
the corresponding S08 value.

| Seed | Volumes | Pressure | Binding energy | Initial duration limit (s) |
| ---: | ---: | ---: | ---: | ---: |
| 42 | 200 | 3.4861 × 10⁻¹⁴ | 7.39259 × 10⁻⁹ | 16.9691 |
| 43 | 200 | 4.04121 × 10⁻¹⁴ | 7.39259 × 10⁻⁹ | 16.9604 |
| 42 | 800 | 3.54161 × 10⁻¹⁴ | 3.51195 × 10⁻⁸ | 11.2943 |

The small differences are in the recovered columns. S01 matter, velocities
and the S03 clock remain unchanged. The S10 stage is used consistently for
the first interval and restoration to avoid a change of integration method
in the measured energy balance.

### Measurements

Release CPU checks on macOS arm64 used seed 42, four shells, zero surface
refinements, 200 initial tetrahedra, the default S08 amplitude and two queue
participants. Times vary with concurrent load. These measurements cover the
first seconds of this discretization. They cannot establish hydrostatic
stability or the validity of later material states.

* Start with `N = 14415511680000000`. Prepare six successive Deep Time
  samples. With 10 s per sample the run reached 60 s and revision 7. A
  standalone run at `ecb37430` before retaining the last stage took 8.54 s including
  initialization and used 7,569,408 peak resident bytes. Each sample
  accepted one interval. The largest displacement of a material corner in
  the fifth interval was 6,883.62 m. This statistic includes interior
  corners. It cannot measure free-surface motion on its own.
* Round-trip the v2 archive at steps 0, 4 and 6. The restored snapshots
  retained acceleration and had no previous work receipt. From step 4
  compute the next 10 s both directly and after restoration with one
  participant for decoding. With the new run identity normalized, the
  complete step-5 archives matched byte for byte. The check used a single
  process. The [restart control](../@engine/test/planet-restart/verify.py)
  covers the separate-process procedure.
* On the original snapshot, use `planetDerivation` and set
  `motionLimits.maximumSubstepSeconds = 3`. Give each call to
  `executeSample` a budget of one evaluation. Request cancellation once
  `acceptedIntervals == 1`. The store retained revision 1, time 0 and
  identical archived state. Restart from that store without cancellation.
  After 27 pauses, the four intervals of 3, 3, 3 and 1 s produced one
  publication at 10 s, revision 2. Including the archive checks, this
  process took 25.65 s and 8,634,368 peak resident bytes.
* Use the [final boundary control](../@engine/test/planet-restart/FinalIntervalControl.hpp)
  to copy the moving step-1 state to the last Deep Time boundary as an
  independent test input. Enter Day Time through `computeBoundary`. A
  request for 144,155,116,800,000,000 s failed and retained the complete
  archive. A new 10 s request with one participant reached exactly
  144,155,116,800,000,010 s. After normalizing clock and revision, its
  archived physical state matched the second Deep Time step with two
  participants byte for byte. The process took 9.13 s and 7,995,392 peak
  resident bytes. The control does not evolve the intervening ages.
* Repeat the first 100 s with `N = 1441551168000000`. Use the same S03
  budget of one evaluation per call. In a separate comparison driver,
  release the private stage at each pause for one run and leave it intact
  for another. Both runs took seven accepted intervals and six cuts, from
  4.83032 to 16.1206 s per accepted interval, with no spatial repair.
  The v2 archive, per-owner work, impulses, endpoint acceleration and
  balance matched byte for byte. The signed energy residual divided by
  actual exchange was −1.31318 × 10⁻⁵. The S09e peak retained payload was
  196,832 bytes in both cases. Time just the execution from the prepared
  starting snapshot through publication. Measure the complete process with
  `/usr/bin/time -l`.

| Use of the last stage | Seconds for 100 s | Peak process bytes |
| --- | ---: | ---: |
| Recompute after each pause | 12.565 | 7,962,624 |
| Retain within this attempt | 6.473 | 7,651,328 |

Holding the measured 100 s cost and resolution fixed for the full Deep Time
duration would take about 296 million Julian years on this CPU. This linear
cost estimate omits changes of state, finer steps and later failures.
It illustrates the limits of explicit integration at geological scales.

With `N = 1` and `N = 8`, the initial limit at point 35 was
16.969068565787868 s. Both requests exceeded 4,096 steps at that rate.
They failed at the first assessment in 0.42 and 0.50 s respectively, after
initialization. The exact requested durations were 144,155,116,800,000,000
and 18,019,389,600,000,000 s.

### Sensitivity to time subdivision

Keep the original 200-volume state, seed 42 and first 10 s sample fixed.
In a separate calculation driver, set
`planetDerivation(...).motionLimits.maximumSubstepSeconds` to 5 and then 2.5
before starting S03. For every initial owner and corner, compare the final
position to the single 10 s calculation and measure the velocity difference
from each owner's total momentum divided by its mass. Compare the endpoint
S04 pressures. Take the maximum of each quantity independently.

| Intervals over 10 s | Maximum displacement (m) | Maximum position difference (m) | Maximum mean velocity difference (m/s) | Maximum pressure difference (Pa) |
| --- | ---: | ---: | ---: | ---: |
| 1 × 10 s | 799.531 | 0 | 0 | 0 |
| 2 × 5 s | 798.860 | 0.673685 | 0.0703755 | 805,845 |
| 4 × 2.5 s | 798.693 | 0.841828 | 0.0878041 | 1,005,200 |

The largest mean speed at four steps was 25.2953 m/s. The observed motion
persists under both refinements. The differences measure sensitivity to
the temporal subdivision only. The local mechanical acceptance criterion
does not bound the relative error in every derived reading. The combined
comparison took 17.89 s and 8,159,232 peak resident bytes.

### The 800-volume desktop preset

On the same CPU with two participants, seed 42, four shells, **one**
surface refinement, default mixing and `N = 14415511680000000`, a direct
evaluation of `stableDuration` on the initial stage gave 11.2943 s at
point 122. The first 10 s sample therefore passed the initial duration
test. It also passed the midpoint and endpoint checks in one accepted
step, with zero cuts, zero spatial repairs and maximum relative error
2.13182 × 10⁻⁵. Initialization took 7.76 s and that sample took 6.81 s.
Peak process size was 11,911,168 bytes. The greatest material corner
displacement in those 10 s was 758.062 m. This is a separate calculation
on its own geometry. The limit depends on the state at each evaluation.
Later samples can require cuts or fail, and the 10 s choice does not
remove an initial force imbalance.

### Rejected material trials

For seed 42 on 200 volumes, the isolated 100 s control committed once.
In a separate direct integration a trial at 110.842439 s queried point 3
with 1.1883210513340912 × 10²¹ kg of Fe, 2.777573089290909 × 10²¹ kg
of Mg₂SiO₄, a volume of 6.254761551164114 × 10¹⁷ m³ and internal energy
3.0499630805429234 × 10²⁸ J. S04 found no state within its 170 GPa
domain. This records a failed trial. It establishes neither a measured
pressure above the limit nor the exact instant at which a physical solution
would reach it. Different subdivisions visit different trial states.

The graph keeps each unsupported material trial together with the end of
the corresponding unresolved parent interval. A shorter attempt may succeed.
The diagnostic expires when the whole parent interval is covered.
If the root fails, the terminal failure and the last still relevant S04
trial are reported separately. An unsuccessful predictor contributes no
elapsed time, impulse or work to the published run. For this historical initial state,
the last valid publication stayed at 100 s. A successful beginning with six
10 s samples covers only 60 s.
