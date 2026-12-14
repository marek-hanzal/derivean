# Running one planet

[PlanetRun](../@engine/src/planet-run/service/PlanetRun.hpp) owns one background
coordinator and a [work queue](architecture.md#work-queue) of four participants
including that coordinator. Window and [MCP](planet-control.md) commands share
this service. A successful command means that the service accepted the request.
Read the resulting status to find out which boundary it has reached.

## Commands and observations

- `start` checks the [configuration](../@engine/src/planet-run/fn/CheckConfiguration.hpp)
  before replacing any state. Seed zero is valid. Seed, step count and target
  retain all 64 bits. Four shells and surface refinements 0, 1 and 2 give the
  desktop presets of 200, 800 and 3,200 initial occupied volumes. The temporal
  division and the current number of material owners are separate. A positive
  step count and a target from zero through that count are required.
  The S08 mixing amplitude in [0, 1] belongs to the initial configuration.
- Each start gets a new identity within the controller. An empty or initializing
  run has no measurements. Keep the immutable snapshot returned by one `read()`
  for a whole frame or query. Use its sample for revision, step, mode and exact
  elapsed seconds. The configuration records the original request. The separate
  status field `targetStep` tracks the current destination.
- `advance(m)` caps a positive jump at the end of Deep Time using
  [S03](intervals.md#deep-time-and-day-time). `runTo(k)` chooses a strictly
  later boundary within the run. Neither can replace an active request. After
  pausing, a new destination replaces the previous target. Use [ageYears](../@engine/src/planet-run/fn/AgeYears.hpp)
  to preview a boundary or convert an observed clock to exact Julian years.
  Both preview arguments and both commands accept [integer inputs](../@engine/src/planet-run/schema/StepInput.hpp)
  with the original sign and magnitude. The public C++ signatures exclude
  floating-point and Boolean arguments. Only a checked destination becomes
  an unsigned step index. A nonpositive relative request leaves the run intact.
- `pause()` between steps stops immediately. During initialization or an accepted
  step, `pauseRequested` allows that operation to finish. A successful commit
  then becomes `paused`, with its destination intact. Reaching the destination
  also pauses the run. A failed operation retains its last complete snapshot,
  request and diagnostic. Failed initialization has no snapshot. `resume()`
  retries from that boundary or retries initialization after the cause is removed.
- At step N, `enterDayTime()` preserves the matter handle, continuation, revision,
  indices and instant. Its new snapshot differs in clock mode. No excess jump
  enters Day Time. `advanceDayTime` accepts one positive exact duration per
  request. Both operations are asynchronous. A mode change alone cannot be
  identified from a matter revision number.

## Publication and cancellation

[The worker](../@engine/src/planet-run/service/RunController.hpp) releases the
status lock before computation. It runs [S08](seeded-graph.md) in an empty
store with the S07 defaults, zero empty margin, the selected seed and amplitude,
and the
[S06 force budget](hydrostatic-balance.md) of 1/3 divided by two for each
surface refinement. The first publication has revision 1 and step zero.
A later target needs no acknowledgment from the display. Each snapshot
retains the S08 algorithm version returned by initialization. The version
identifies the mixing algorithm and stays fixed as matter revisions advance.

For each following boundary the worker prepares one exact S03 transition.
[PlanetModel](../@engine/src/planet-run/fn/PlanetModel.cpp) seeds a private
S03 store with the previous sample, retaining its immutable S01 inventory.
The same [production graph](../@engine/src/planet-run/fn/PlanetGraph.hpp)
runs in both time modes using the shared S09e plan and executive.
[The composition accuracy request](planet-adaptation.md) can divide the
material around a resolved S08 interface. S09e checks both sides of the
partition and rebuilds the index. The S04 and S05 nodes both depend on the
accepted S09e settlement and evaluate its exact candidate view. Their decisions
can reject the interval before S03 assigns the successor revision. The current
planet settlement retains the existing component, energy and momentum fields
across the new supports.

[The S04 column](../@engine/src/planet-run/service/MaterialColumn.cpp) owns
a shared immutable vector and the exact S01 fields it describes. At construction
the [S08 inventory check](seeded-matter.md) compares occupied volume, density,
internal energy, ordered components and phase masses against those fields.
A copied column from another inventory is rejected before the next attempt,
even at the same seed and revision. With unchanged fields the successor shares
the recovered states and binds them to the new revision. A fresh gravity field
must match every ordered mass and vertex bit for bit before retaining the
mechanical results. On partition, recover S04 and integrate S05 over the
actual children and all other owners before publishing.

[The surface reference](surface-height.md) is measured once for each new
inventory. The sample, S04 states, S05 mechanics, shell mapping and reference
become visible together. [Publication](../@engine/src/planet-run/fn/ComputeBoundary.hpp)
requires the expected run identity, successor revision and exact clock.
Failure discards the private candidate. Under the status lock the worker
checks that the request still belongs to the active run. Readers can retain
older handles, while the service keeps no history. Exhausting the unsigned
64-bit revision space rejects the next sample without wrapping. Revision 1
belongs to initialization, so the clock can describe one more Deep Time
step than can be committed in a single run at the largest possible division.

Restart and destruction request cooperative cancellation outside the lock.
The worker checks cancellation before each scheduled calculation and material
task and during the gravity integration. Work already inside a task or interaction
can finish. Cancellation leaves the physical arithmetic unchanged. A late
result or error from a superseded run is discarded even if work finished
before noticing cancellation. Destruction wakes and joins the coordinator
before releasing the queue and model. See the [C++ thread and mutex contract](credits.md#sample-execution-and-transfers).

## CPU observations before partitioning

Single release runs on Apple M3 Max, macOS arm64, at `2caf1d3c`. Compare the
[synchronous S08 control](seeded-checks.md) with the service on the same
seed and grid in each row. The control uses one clock division and times
initialization alone. The service uses eight divisions. Its target time
includes initialization and any requested steps. Peak resident bytes from
`/usr/bin/time -l` cover the entire respective process, including retained
samples and checks. The processes have different drivers. These measurements
exclude the display and vary with concurrent load.

| Points | Seed | S08 seconds | S08 peak bytes | Target | Seconds to target | Service peak bytes | Remaining steps to 8, ms |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 0 | 0.801 | 5,685,248 | 0 | 0.826 | 5,816,320 | 8.87 |
| 800 | 42 | 3.235 | 8,667,136 | 0 | 3.313 | 9,945,088 | 29.55 |
| 3,200 | 43 | 22.436 | 19,103,744 | 2 | 22.191 | 21,118,976 | 100.20 |

For the service, time `start` through the first paused observation with a
steady clock, sleeping 100 microseconds between reads. Then advance one
step at a time through 7 and request +5. Compare every S01 column against
the retained target and the gravitational energy against the S08 control.
On the first two grids, enter Day Time separately and request 128 successive
intervals of 1/128 s. Each run gained exactly one second in 134 and 459 ms
respectively. The largest observed start call took 0.062 ms. The longest
read during these runs took 0.012 ms rounded up. These are observations,
without a scheduling guarantee.

With seed 42, refinement 2 and target zero, destroying the service three
seconds after start took 0.262 ms. In a separate restart check replace that
grid after two seconds with seed zero, refinement zero, maximum step count
and maximum target. Request pause during initialization. The start call
took 0.004 ms and the replacement reached step zero in 818 ms. After resuming
and observing step 5, a pause completed at 6 in 0.906 ms. A new target of 8
then completed in the same run. See [command and site checks](planet-checks.md)
for repeatable graph, rejection, replacement and clock controls.

At `1a72116d`, all three service runs above retained the same S04 storage,
the correct S01 association for each snapshot and the S08 algorithm version
through every observed step. The respective times to target
were 0.847, 3.248 and 29.778 s, with 9.33, 28.66 and 101.58 ms for the
remaining steps to 8. Peak resident sizes were 5,570,560, 9,420,800 and
20,496,384 bytes. Single runs under varying load cannot isolate the cost of
the new check. The 800-point Day Time sequence took 435 ms. Swapping the
entire material column between seeds 42 and 43 at step 2/8, refinement 0,
previously published 200 inconsistent energies on the next step. The model
now rejects that input, as well as a column from a separate seed-42 run.
