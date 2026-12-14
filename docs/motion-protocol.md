# Motion over the local socket

Run `mise run test-mcp` from the repository root with a working desktop and graphics device.
The [socket suite](../@app/test/mcp/test_socket.py) launches private instances of the game.
It uses the [native calls](planet-control.md) and checks the text and structured replies
together. Input and command refusals return tool errors without physical readings.
See the [MCP tools specification](credits.md#third-party-libraries--fonts), sections
*Structured Content* and *Error Handling*.

## Controls and time

The [control check](../@app/test/mcp/verify_planet_control.py) interrupts an initialization
with 3,200 initial volumes and replaces it with an unmixed seed 0 run on 200 volumes.
The replacement uses the largest unsigned 64-bit step count. The client computes each
expected clock as a reduced fraction from the [scenario duration](intervals.md#deep-time-and-day-time).
A pair of requests against the same starting revision must advance exactly once.
A pause may finish the step in flight. Resume keeps the target. An invalid duration,
a stale identity or revision, and a valid Day Time interval sent during Deep Time
must fail at their respective checks.

The [capture check](../@app/test/mcp/verify_planet_capture.py) uses seed
`18446744073709551615`, 200 initial volumes, mixing amplitude 0.01 and
`N = 14415511680000000`. The first step runs from revision 1 at 0 s to revision 2 at
10 s. The last submitted pressure cut and its PNG must survive a new selection,
a physical step and further reads until another frame is submitted. The client then
checks a new view at `(0, 0, 20000000) m`. This vacuum site retains its S05 field
and has no material velocity or owner work.

The socket check explicitly selects the [default division](architecture.md#desktop-lifecycle).
The player can specify another `N` to change the duration per main step. In the
separate 100 s control with `N = 1441551168000000` and 200 initial volumes,
the second step was rejected when pressure exceeded the
[S04 limit of 170 GPa](forsterite.md#range-and-purpose) near 110.842 s of
physical time. The published boundary must remain at 100 s. Observing the
first 10 s leaves the initial imbalance and the pressure limit unresolved.

## Cross-checks on one revision

The [motion check](../@app/test/mcp/verify_motion.py) pairs each diagnostic cursor
with the paused boundary. The first interval must link both exact clocks and report
the same number of accepted substeps as the executive. The pressure and gravity
work totals include separate sums of absolute owner contributions. Each absolute
sum bounds the magnitude of its signed total and of each sampled contribution.
The larger absolute sum is the exchange scale used by the
[energy check](../@simulation/src/motion-balance/fn/CheckEnergy.cpp).

The client compares the reported internal energy change to the difference of the
two state totals. It allows one binary64 unit in the last place for each endpoint
and one for the difference to account for rounding the separate totals and the
change. The [endpoint reduction](../@engine/src/planet-diagnostics/fn/ReadPlanetMaterialTotals.cpp)
combines signed contributions before rounding. Subtracting two large rounded
totals can miss small exchanges. The physical balance has its own acceptance
criteria. The initial velocity is zero, so the first kinetic energy change equals
the new resolved kinetic energy. The gravitational endpoint difference includes
any change of partition.

Select the central globe ray at `[0.5, 0.5]` on revision 2 and open a section.
Compare the point reading with the same owner's centroid computed from its four
corners. The integrated momentum, mean velocity, accelerations and interval work
must agree. Point velocity may vary within the tetrahedron. Each reported
maximum of mean speed, corner speed or acceleration supplies its own centroid
for a second query. Use the owner's ordered corners to identify the fastest
corner. A query exactly on a shared vertex may select its neighbor. Compare the
reported magnitudes with the norms of the vectors and the largest reported
corner displacement with the distance between its endpoints. Allow four
binary64 epsilons relative to each norm for rounding the products, sums and
square root, as in the [layer checks](planet-checks.md#ownership-and-inspection).
Check the three acceleration layers and speed against their submitted frames. Repeating the diagnostic read after these observations must leave the
inventory and interval unchanged.

A maximum-size jump checks the capped target at acceptance. The suite interrupts
the request and starts seed 42 on 800 initial volumes for the orientation and
local frame controls. It never waits for a traversal of Deep Time. A successful
transition to Day Time uses a prepared final boundary in the separate
[restart control](planet-checks.md#whole-planet-histories). These checks cover protocol consistency and published measurements.
Validation of the motion law and restart equivalence requires independent controls.
