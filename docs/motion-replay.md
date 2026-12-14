# Replay of a moving planet

## Reproduction

From a configured native release checkout, run the two opt-in checks separately from the short engine tests.

```sh
(cd @app && xmake build -j 2 derivean-motion-replay-tests)
python3 @engine/test/motion-replay/verify.py .out/engine/derivean-motion-replay-tests
(cd @app && xmake build -j 2 derivean-planet-diagnostics-tests)
.out/engine/derivean-planet-diagnostics-tests
```

[The driver](../@engine/test/motion-replay/verify.py) creates a private directory beside the binary.
Only the production archive crosses the process boundary as simulation input. The [S09g evidence
stream](planet-restart.md) is a test oracle for the same binary on the same platform. It checks scalar
representations, including signed zeros, names the first difference and checks for missing or extra data.
A different simulation version, platform, input history or root interval sequence needs its own reference.

The common case uses seed 42, normal mixing and 200 initial tetrahedra on surface refinement 0.
The chosen Deep Time count is 14,415,511,680,000,000 intervals. Each interval spans exactly 10 s.
The run covers 0 to 60 s. The absolute interval count, the requested number of steps and the number
of private substeps are three distinct quantities.

1. `reference` runs the production model through the four-worker controller. The recorder retains every
   immutable publication of a single +5 followed by +1. It first reads the physical fields after step 6.
2. `save` issues five separate +1 commands and one more +1. It reads the published inventory, motion and work
   repeatedly at rest, while an advance is requested and at step 5. At step 5 it also saves the moving planet
   before continuing. Each step must match the reference, including the first subsequent step.
3. `resume` starts in a fresh process. The driver checks the file signature, archive version 2 and graph
   version 3 independently of the loader. The production decoder reconstructs the paused step 5 and a new
   run identity with the original revision as its origin. One worker continues through step 6.
4. `limit` isolates the measured pressure-domain failure below and tests S03 rejection during compression.
5. `long` repeats the jump and single-step comparison to 600 s. This mandatory phase must exercise
   multiple physically selected substeps on each 100 s interval.

[The S09j diagnostic route](../@engine/test/planet-diagnostics-replay/PlanetDiagnosticsReplayMain.cpp)
compares all seven boundaries with an independently initialized single-worker run. It also checks
unrelated material and gravity columns, a restored Deep Time continuation and two Day Time intervals
of 1/128 s with and without observation, including the second tick after restoration.

## What must agree

[S09g](../@engine/test/planet-restart/PlanetEvidence.cpp) compares the rational clock, revision,
spatial index, tetrahedra, conserved fields and sparse gradients, shell ownership, S04 states,
S05 sources and volume mechanics, surface reference and instantaneous pressure and gravity accelerations.
[Motion evidence](../@engine/test/motion-replay/Replay.cpp) also covers the accepted interval's duration,
substep counts, extremes and error, energy, momentum and center of mass residuals, and both kinds of
work plus three impulses per volume. Starting a run, entering Day Time and restoring an archive expose
instantaneous acceleration without carrying a receipt or work from a preceding interval.

The [diagnostic check](../@engine/test/planet-diagnostics-replay/CheckMotionReadings.cpp) recomputes
each maximum from the published columns before 32 consecutive reads. Require the exact magnitude,
vector, first maximizing owner and, for the corner speed, vertex index. Mean velocity uses integrated
momentum divided by mass. Corner velocity uses the shared S01 trace evaluation. Require matching
homogeneous and resolved motion when gradients are absent. Compare the work interval, each owner's
signed work, all three impulses and the complete totals. Sum the signed and absolute work and the
Cartesian impulse components as binary64 rationals and round once. Reject incomplete or nonfinite
columns. The first out-of-range owner must have no reading. Keep the S05 volume load separate from
the two impulses assigned to motion. The arithmetic control inserts (1, −2, 3) kg·m/s between
opposite loads of magnitude 2⁶⁰ per axis, where a running binary64 sum would lose the middle term.
Both owner and aggregate readings must reject a nonfinite load component.

[Every moving interval](../@engine/test/motion-replay/CheckReportedBalance.cpp) checks the reported
changes against the interval receipt. On unchanged support, require exact agreement for every
constituent mass change, the internal, kinetic and potential energy changes and both momenta.
Recombining three separately rounded energy changes allows four binary64 epsilons times their
absolute sum for input, addition and final rounding. Check the motion residual and its allowance
separately against 0.001 times the larger of the two absolute work totals. Check the signed thermal,
kinetic and gravitational work identities independently. The same-support path also reapplies the
local balance checks to the published owners and verifies the reported center transport. A private
copy of step 1 must reject an inflated energy allowance, a 1 m center drift and nonfinite momentum,
angular momentum, energy changes, work or acceleration, each injected separately.

The global transport checks use the [motion budgets](motion-balance.md#state-impulses-and-transport)
with the largest radius, diameter and recorded vertex displacement as upper bounds for individual
radii, arms and displacements. The net pressure and gravity impulses have separate limits based on
their respective sums of magnitudes. With a [remap](spatial-accuracy.md#accepted-control-budgets),
allow 10⁻¹⁰ of the corresponding opening contributions for the transfer alone. Maximum corner speed
bounds the kinetic contribution of each affine owner. Radius times the absolute momentum scale bounds
its angular contribution. Verify the [S05 allowance](planet-adaptation.md) numerically and include
it only in comparisons spanning the remap. Work conservation still uses the mechanical budget alone.

The [transition control](../@engine/test/motion-replay/DayTime.cpp) uses the [shared boundary
fixture](../@engine/test/planet-restart/FinalIntervalControl.hpp). It copies a moving step 4 as an
independent initial condition for the last Deep Time interval, rebinding the columns to that revision.
The production storage controller loads that file. A +5 request has just one remaining interval.
Entering Day Time must preserve the same matter and continuation with zero extra elapsed time.
The next 10 s use Day Time. The two results are compared with ordinary Deep Time steps 5 and 6.
Clock and revision are verified independently at both origins, then only these two values are aligned
for physical comparison. A restored Day Time +1/128 s must agree with the uninterrupted continuation.
This isolates sensitivity to the clock origin and mode. It gives no evidence about the intervening
4.568 billion years.

For [rollback](../@engine/test/motion-replay/Rollback.cpp), start at 50 s. Limit a single private
interval to at most 2.5 s. A clean solve measures the required split count. Repeat in a separate
store with one fewer S03 subdivision available. Keeping the motion budget unchanged lets earlier
private intervals advance before the failing split. Require a later failing occurrence of `advanceMotionInterval`,
a reason and a positive rejected duration after at least one private acceptance. The execution must
release its working state and lease without publishing the candidate. Re-read all fields of the
original public boundary.
Retry on that same store with adequate capacity and compare its fields and report against the clean
solve. Check the original default continuation independently against step 6. The four-substep route
has its own reference because changing the integration schedule may change the numerical solution.

## Independent inventory calculation

The [reference](../@engine/test/planet-diagnostics-replay/CheckMotionInventory.cpp) integrates
affine momentum density over a tetrahedron with uniform positive mass density. It rejects a component
density gradient. The measured inputs are the stored binary64 values, including the S01 volume in m³.
Let `P` be the owner's total momentum in kg m/s, `m` its mass in kg, `c` its geometric centroid in m,
`V` its volume and `G` the gradient of momentum density in kg/(m³ s). Then
`Q(r) = P + V G (r − c)` has units kg m/s. Using the volume mean, kinetic energy is
`mean(Q · Q) / (2 m)` in J and angular momentum about the fixed planet origin is
`mean(r × Q)` in kg m²/s. The energy split follows [Ketcheson, LeVeque and del Razo, chapter 9,
Energy conservation](credits.md#sample-execution-and-transfers). The angular integral follows
[Peraire and Widnall, L26, equation 2](credits.md#geometry-and-numerical-methods).
Only the kinematic identities enter the check.

Both integrands have degree at most two. [Powell and Abel, equation 3.3, p. 15](credits.md#geometry-and-numerical-methods)
gives the mean of a barycentric coordinate as 1/4, its square as 1/10 and a distinct pair's product as 1/20.
A weight of 16/20 at the centroid and 1/20 at each vertex reproduces these moments exactly. Evaluate the
five samples using rationals constructed from the stored coefficients. Round each kinetic quotient once
to binary64 to keep the sum dyadic across unrelated masses. All other sums are exact before the final
conversion, including the signed endpoint differences. S05 already accounts for each gravitational pair
once, following [Mullen, Hanawa and Gammie, equations 9 and 11](credits.md#isolated-gravitational-field).
Compare the change of that single stored estimate with the mechanical change, allowing the separate S05
remap budget only when spatial refinement occurred.

The comparison uses binary64 epsilon times the sum of absolute contributions, avoiding normalization
by a near-zero signed residual. The kinetic allowance of 12 covers mass normalization, products,
three-component reduction and the separate bulk and internal terms. Angular products use 32 for
coordinate differences, moments and the two terms of each cross product. Linear stocks use four for
compensated accumulation and final rounding. Signed endpoint momentum from the exact accumulator must
match with zero allowance. These are numerical checks for this well-scaled fixture. Replay itself uses
no tolerance. Neither calculation validates the material law experimentally.

## Scope of the controls

The short engine suite retains the transfer and storage controller fixtures and adds the opposing normal
velocity check. The separate `--planet-history` engine test retains additional seeds, resolutions,
jump patterns and 128 physical Day Time ticks of 1/128 s at 200 initial volumes. It compares moving
runs at corresponding times. The independent year-zero reference starts S08 and evaluates S10 at zero
duration. A remap-only check compares density, mass, energy and gravity on the same supports at zero
elapsed time. The S09h transaction test prescribes one local resolution request on a conforming edge.
The actual motion-based selection rule is tested separately in [the contact fixture](../@engine/test/motion-accuracy/CheckMotionAccuracy.cpp).

S09j previously assumed 800 initial owners, exactly two prescribed iron-interface splits, unchanged
inventories and a complete 16-step passage through Deep Time. The moving replay covers 200 initial
owners and six real intervals plus separate end-of-clock controls. It no longer makes a claim about a
full geological trajectory, a fixed number of splits or a stationary zero-amplitude solution.

## Pressure boundary and longer intervals

[The isolated input](../@engine/test/motion-replay/PressureLimit.cpp) uses the S04 inventory recorded at
owner 3 in [the earlier 200-volume seed 42 run](motion-state.md#reproduction-on-a-moving-planet).
The test places those two constituent masses and that internal energy in one right tetrahedron.
Two edge lengths are 2²⁰ m and the third is chosen for the recorded volume. A budget of two binary64
epsilons covers rounding of the height and conversion back to volume. Both calls to the motion law
use zero elapsed time. The larger control volume (relative increase 10⁻⁸) admits a solution below the
pressure ceiling. The smaller recorded volume must return the affected owner, supplied volume and
energy, the specific S04 pressure domain and the material-limit classification. At the maximum
170 GPa the isobaric solve must admit the enthalpy while requiring more volume than supplied.
The measured excess was 17,377,920 m³ against an allowance of 4,444.2754 m³.
Check that lowering the test pressure by 100 Pa further increases that residual. These two offsets
only distinguish the constraint from roundoff and other kinds of rejection. The fixture prescribes
no path or work and makes no prediction of pressure beyond the table.

A separate [S03 trial](../@engine/test/motion-replay/Rollback.cpp) opens with the same inventory
in 1.0016 times the recorded volume, initially at 169.764698 GPa. Give the owner zero mean velocity
and a uniform inward velocity gradient of −0.001 s⁻¹ on each axis. These are control inputs only.
The solver determines subsequent compression and heating. Allow one and eight subdivisions of 1 s
to intercept the S04 cut before and after private progress. Require the exact failing occurrence,
owner 0, the 170 GPa table, and no outstanding state, lease or publication. Read volume and internal
energy from the rejected trial and check the same isobaric constraint as at zero duration.
At `e1e14f72` the first control failed at 0.25 s with a volume deficit of 8.44323 × 10¹⁴ m³.
The second accepted four substeps to 0.125 s, then failed on a 1/32 s interval with a deficit of
9.18815 × 10¹³ m³. Both tolerances were below 4,450 m³.

The driver runs the 100 s case automatically. To reproduce that phase alone, run
`.out/engine/derivean-motion-replay-tests long .out/engine`. This selects seed 42 and 200 initial tetrahedra with 1,441,551,168,000,000 intervals. Each of five
requested 100 s advances and a sixth continuation checks the full receipt. Repeat from an independent
start with +5 and +1 and compare all seven publications and six interval reports bit for bit.
A failure reports the last reached interval and its reason. The diagnostic time of a past failure
is never a target.
With the earlier S07 initial condition a [trial at 110.842439 s](motion-run.md#rejected-material-trials)
in the direct material study requested an unsupported point 3 state. That trial time only identifies
a rejected evaluation on its own subdivision schedule. For a reproduction with the S03 code of
`d9fb4ded`, use `c98bd63e` (the same production code with the test binding updated) and run

```sh
.out/engine/derivean-engine-tests --planet-query 42 0 1441551168000000 1 0 0 0
.out/engine/derivean-engine-tests --planet-query 42 0 1441551168000000 2 0 0 0
```

An earlier replay at `88ba113d` retried until the cut at approximately 110.742551 s exhausted the S02
coordinate representation. At that point its reported work discrepancy no longer identified the
material-domain failure. Changing the requested interval to 10 s for the 60 s controls does not
resolve any initial force imbalance or extend S04's domain.

## Local measurements

All measurements here use macOS arm64 and a release build on a shared host. Durations are wall
times for the stated workloads. Process memory is the maximum resident size from `/usr/bin/time -l`.

### Earlier initialization

With the production code of `d9fb4ded`, all six 10 s intervals at seed 42
and 200 initial volumes used one accepted substep and retained 200 volumes. The 50 s inventory
had 4.9029608953987622 × 10²⁸ J of resolved kinetic energy. With the 2.5 s cap the private execution
rejected a split at 55 s after two accepted subintervals. Both the clean and retried solve accepted
four. The recorded times include test overhead for each native process separately.

| Process | Wall time (s) | Maximum resident bytes |
| --- | ---: | ---: |
| Reference plus S09e and S09h controls | 15.16 | 9,420,800 |
| Observed route, save, transition and rollback | 33.12 | 11,649,024 |
| Fresh restoration and continuation | 1.93 | 5,783,552 |
| S09j diagnostic route | 27.63 | 12,386,304 |

### Revised S07 initialization

With the production code of `45c33794`, seed 42, 200 initial volumes and the same 10 s schedule, all
six advances again used one accepted substep each. The 50 s inventory gave 2.2775096918939292 × 10²⁶ J
of resolved kinetic energy. The four-process check took 61.22 s, including the pressure control.
The forced subdivision still rejected at 55 s after two private acceptances, kept the 50 s state and
matched the clean replay on retry. S09j took 59.06 s with 11,681,792 peak resident bytes and
matched the single-worker reference through 60 s and both restored continuations.

The separate six single 100 s requests through 600 s took 83.61 s with 7,454,720 peak resident
bytes. The complete `long` command, including an independent +5 then +1, took 146.41 s with
9,814,016 peak resident bytes. All seven boundaries and all six motion reports agreed bit for bit.
Each 100 s request took seven accepted substeps ranging from 6.57145 s to 15.58157 s.
The pressure maximum in the table is over the 200 material owners at each committed boundary.
It does not bound intermediate pressures. The energy residual and allowance refer to that root alone.

| Boundary (s) | Maximum pressure (GPa) | Energy residual (J) | Allowance (J) |
| ---: | ---: | ---: | ---: |
| 100 | 151.950249 | -3.600179e+22 | 4.675160e+25 |
| 200 | 152.543074 | -6.498897e+21 | 8.339443e+25 |
| 300 | 153.370092 | 2.715575e+22 | 5.794361e+25 |
| 400 | 154.716922 | 2.115456e+22 | 7.307513e+25 |
| 500 | 155.447030 | 8.155253e+22 | 6.854647e+25 |
| 600 | 154.566341 | 7.530995e+22 | 7.661696e+25 |

On `bc537d63` the five phases took 184.06 s, including 134.31 s for `long`. With the 3D
S07 start the six 100 s requests took 8, 7, 8, 7, 7 and 7 substeps. The largest pressure sampled at
those boundaries was 160.931125 GPa at 400 s. The separate 10 s route gave 6.844345 × 10²³ J
of kinetic energy at 50 s. The late S04 control was added after the single-owner correction in `a3382385`.
