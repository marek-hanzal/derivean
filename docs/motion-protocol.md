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
checks a fixed vacuum site selected from the initial measurement. It retains
its S05 field and has no material velocity or owner work.

Use the initial equal-volume radius R and mass center C from `game_query`.
The [cut check](../@app/test/mcp/verify_section.py) offsets C by R/2 along
+X and then +Y. The [exterior probe](../@app/test/mcp/verify_neighborhoods.py)
sets X and Y to zero. It adds four reference radii and 500,000 m to the Z
coordinate of C and rounds up to a whole metre for exact inspector cube spans.
The queries must confirm that the site, both cubes and the 1 m sphere are empty.
In `610ad597` the cut used fixed offsets of 3,000 km and the exterior probe
used Z = 20,000 km.

The whole dry body must report both component masses. In the zero-mixing
control, each [S07 owner](../@simulation/src/initial-planet/fn/VerifyEquilibrium.cpp)
contains both components. At the occupied surface, check their local
fractions and phase sums against the measured masses.

The socket check explicitly selects the [default division](architecture.md#desktop-lifecycle).
The player can specify another `N` to change the duration per main step.

## Historical pressure rejection

The [earlier S07/S08 control at `588e5bbf`](https://github.com/marek-hanzal/derivean/issues/474#issuecomment-7716701674)
used seed 42, four layers, 200 initial volumes and 100 s per main step
(`N = 1441551168000000`). In the second step the [recorded trial at
110.842439 s](motion-state.md#historical-s07-and-s08-planet-measurements)
had no joint S04 solution at point 3 within the [170 GPa pressure limit](forsterite.md#range-and-purpose).
That timestamp identifies a rejected trial. The last accepted boundary was
100 s. Zero mixing also encountered the limit. These observations belong to
that initial state. Repeat the longer control after changing initialization.
A 10 s sample alone cannot establish longer pressure coverage.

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
