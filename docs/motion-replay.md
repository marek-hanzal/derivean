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
The 60 s run requests six such intervals. Each may contain several private substeps.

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
work plus three impulses per volume. Require receipts on both sides for completed intervals and
neither side at initialization. Restoration and Day Time entry retain acceleration without prior work.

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
Both owner and aggregate readings must reject a nonfinite load component. Two finite loads at
the most negative binary64 value must leave both owners readable while the total fails.

[Every moving interval](../@engine/test/motion-replay/Replay.cpp) checks the receipt against
independent integrals of the two published material fields. With unchanged support the report must
match each mass, energy and momentum change exactly. At step 2 a shared +1 kg·m/s error in both
reported X momentum changes must fail. A private copy of step 1 tests inflated allowances, 1 m
center drift and nonfinite momenta, energy changes, work or acceleration.

[Work identities](../@engine/test/motion-replay/CheckReportedBalance.cpp) use the planet frame.
Recombining three rounded energy changes allows four binary64 epsilons times their absolute sum for
input, addition and final rounding. For the [energy allowance](motion-balance.md#energy-and-work),
sum opening momenta and owner masses on the **motion partition** as rationals and round their
quotient once to obtain center velocity V. Given pressure work H, gravity work G and source load
impulse I per owner, the exchange in J is max(Σ|H|, min(Σ|G|, Σ|G − V·I|)). Sum absolute binary64
differences as rationals before rounding. Check the exchange and 0.001 times that value with zero
tolerance even after refinement. The smaller gravity sum limits the potential-energy discrepancy.

The [transport checks](motion-balance.md#state-impulses-and-transport) bound individual radii, arms
and displacements by the largest radius, diameter and vertex displacement. Each net impulse allows
10⁻¹⁰ times its sum of magnitudes. A [remap](spatial-accuracy.md#accepted-control-budgets) allows
10⁻¹⁰ of corresponding opening contributions for transfer alone. Maximum corner speed bounds kinetic
energy. Radius times the absolute momentum scale bounds angular momentum. Check the [S05 allowance](planet-adaptation.md)
numerically and include it only across the remap. Recheck local balances on matching supports.

The [transition control](../@engine/test/motion-replay/DayTime.cpp) loads a [copy of step 4](../@engine/test/planet-restart/FinalIntervalControl.hpp)
as a moving initial condition one interval before the Deep Time limit. A +5 request has one interval
left. Day Time entry must preserve matter and continuation with zero extra elapsed time. Compare
the final Deep Time interval and next 10 s of Day Time with ordinary steps 5 and 6. Check clocks and
revisions independently before aligning only those values. Compare a restored Day Time +1/128 s with
uninterrupted continuation. This tests clock origin and mode without simulating 4.568 billion years.

[Rollback](../@engine/test/motion-replay/Rollback.cpp) starts at 50 s with a 2.5 s cap. Measure the
clean split count and allow one fewer S03 subdivision in a separate store. Require a later failure
in `advanceMotionInterval` with a reason and positive duration after private progress. Verify release
of the lease and working state without publication. Re-read all original fields, retry on that store
and compare against the clean solve on the same schedule. Compare default continuation with step 6.

An [edge request](../@engine/test/planet-run/RepairOnce.hpp) at 50 s split four moving parents in S03,
giving 204 owners through two substeps to 60 s. Check both public endpoints and repeat the motion
integrals from the post-repair fields. The contact fixture below tests selection separately.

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
conversion of signed endpoint differences. Compare the mechanical potential change against the
difference of stored S05 estimates. Each counts every pair once, following
[Mullen, Hanawa and Gammie, equations 9 and 11](credits.md#isolated-gravitational-field).

For center transport, round each owner mass once as in S05. Form X = Σmc/M separately on each
boundary, allowing different sums M only across repair. Compare X₁ − X₀ − Δt ΣP₀/M₀ with the report.
For each axis let D = Δt Σ|P₀|/M₀. Allow 8ε (D + maximum displacement) for subtraction, products,
rounded mass, reciprocal and final rounding. Only transfer adds 10⁻¹⁰ (D + maximum absolute opening
coordinate). The `limit` arithmetic control starts at 2³⁰ m with 1 kg moving at 2 m/s for 0.5 s.
Changing the closing mass to 1 + 2⁻⁵² kg must leave both 0 m and 0.25 m residuals exact.

Scale the sum of absolute contributions by binary64 epsilon. Use 12ε for kinetic normalization,
products, vector reduction and the bulk and internal terms. Angular products use 32ε for coordinate
differences, moments and cross products. Linear stocks allow 4ε for compensated sums and rounding.
Endpoint momentum changes and bitwise replay allow zero discrepancy. These numerical checks on
well-scaled inputs cannot validate a material law experimentally.

## Scope of the controls

The short suite keeps transfer, storage and opposing normal velocity checks. `--planet-history` covers
additional seeds, resolutions, jumps and 128 Day Time ticks of 1/128 s at 200 initial volumes.
S08 and S10 at zero duration provide a year-zero reference. A zero-time partition checks density,
mass, energy and gravity. S09h requests one conforming edge split. The [contact fixture](../@engine/test/motion-accuracy/CheckMotionAccuracy.cpp)
checks selection by actual motion.

The old S09j assumed 800 owners, two iron-interface splits, unchanged inventories and 16 steps through
Deep Time. Six moving intervals at 200 owners and separate clock controls establish neither a full
geological trajectory nor a fixed split count or static zero-amplitude solution.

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

To repeat just the 100 s phase, run `.out/engine/derivean-motion-replay-tests long .out/engine`.
Seed 42 uses 200 initial tetrahedra and 1,441,551,168,000,000 intervals. Each of six advances
checks the full receipt. A separate +5 and +1 run must match every boundary and report bit for bit.

The earlier S07 [material trial at 110.842439 s](motion-run.md#rejected-material-trials) rejected point 3
on its own schedule. Reproduce S03 at `c98bd63e` (production `d9fb4ded`, updated test binding).

```sh
.out/engine/derivean-engine-tests --planet-query 42 0 1441551168000000 1 0 0 0
.out/engine/derivean-engine-tests --planet-query 42 0 1441551168000000 2 0 0 0
```

At `88ba113d` the cut near 110.742551 s exhausted S02 coordinates and the work error obscured the
material-domain failure. A 10 s step cannot correct initial force imbalance or extend S04's domain.

## Local measurements

Seed 42, 200 initial volumes, shared macOS arm64 host, release build. Wall time and peak resident
bytes use `/usr/bin/time -l`. Windows x64 and multi-resolution `--planet-history` were unverified here.

### Earlier initialization

At `d9fb4ded`, all 200 volumes remained through six single-substep 10 s intervals. The 50 s
kinetic energy was 4.9029608953987622 × 10²⁸ J. The private 2.5 s cap led to a split rejection
at 55 s after two accepted subintervals. Both the clean and retried solve accepted four.

| Process | Wall time (s) | Maximum resident bytes |
| --- | ---: | ---: |
| Reference plus S09e and S09h controls | 15.16 | 9,420,800 |
| Observed route, save, transition and rollback | 33.12 | 11,649,024 |
| Fresh restoration and continuation | 1.93 | 5,783,552 |
| S09j diagnostic route | 27.63 | 12,386,304 |

### Revised S07 before the 3D solve

At `45c33794`, the planet had 2.2775096918939292 × 10²⁶ J kinetic energy at 50 s.
The same six single-substep intervals and rollback took 61.22 s across four processes including
the isolated pressure control. S09j matched the serial and restored routes in 59.06 s (11,681,792 B).
The six single 100 s commands took 83.61 s (7,454,720 B). Including the matching +5 and +1 run,
`long` took 146.41 s (9,814,016 B). Each root used seven substeps of 6.57145 s to 15.58157 s.
Pressures sample committed boundaries only. Energy residuals and allowances cover the preceding 100 s.

| Boundary (s) | Maximum pressure (GPa) | Energy residual (J) | Allowance (J) |
| ---: | ---: | ---: | ---: |
| 100 | 151.950249 | -3.600179e+22 | 4.675160e+25 |
| 200 | 152.543074 | -6.498897e+21 | 8.339443e+25 |
| 300 | 153.370092 | 2.715575e+22 | 5.794361e+25 |
| 400 | 154.716922 | 2.115456e+22 | 7.307513e+25 |
| 500 | 155.447030 | 8.155253e+22 | 6.854647e+25 |
| 600 | 154.566341 | 7.530995e+22 | 7.661696e+25 |

### 3D S07 initialization

| Revision and process | Wall time (s) | Included `long` (s) | Peak resident bytes |
| --- | ---: | ---: | ---: |
| `bc537d63` · `verify.py` | 184.06 | 134.31 | 19,234,816 |
| `150e2087` · `verify.py` | 118.95 | 80.16 | 19,202,048 |
| `150e2087` · `derivean-planet-diagnostics-tests` | 44.05 | — | 15,024,128 |
| `3b637b4d` · `verify.py` | 133.87 | 81.93 | 19,283,968 |
| `2ba0cd96` · `verify.py` | 120.32 | 77.44 | 19,218,432 |
| `4c7fcf31` · `verify.py` | 160.13 | 118.91 | 19,136,512 |

Driver memory covers Python separately from native children. All five phases passed. At `150e2087`,
S09j also matched serial and observed runs through 60 s and restored continuations in both modes.
The late S04 control joined after `a3382385`. Inventories and 100 s results through `2ba0cd96` agreed across the
[work frame change](motion-balance.md#uniform-translation) at `3b637b4d`. The 10 s route gave 6.844345 × 10²³ J kinetic energy at 50 s.
The 100 s roots used 8, 7, 8, 7, 7 and 7 substeps with peak boundary pressure 160.931125 GPa at 400 s.

At `4c7fcf31` both routes matched bitwise in a test limited to the first 600 s. Accepted substeps per
route rose 36% from 44 at `2ba0cd96` to 60 (9, 9, 10, 10, 11, 11). Logging the [pressure increment estimate](../@simulation/src/planet-motion-stage/fn/PressureChange.cpp)
from `8191242e` on six separate +1 commands showed 11 cuts in 71 evaluations. The first 15.788 s trial
at owner 38 gave 83,713 Pa versus a 65,932 Pa limit. Two half steps changed the endpoint by 83,698 Pa.
The peak boundary pressure was 160.932004 GPa at 400 s. Contact changes and concurrent tracing also affect timings.
