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
[The run](../@engine/test/motion-replay/Replay.hpp) fixes `N = 14,415,511,680,000,000` at startup.
Each Deep Time step advances from `k/N` to `(k+1)/N` of the scenario. Here the total duration
`T = 4,568,000,000 × 31,557,600 s` gives `T/N = 10 s`. S03 subdivides the dimensionless root [0, 1].
The laws receive `(b − a)T/N` seconds for a part [a, b]. The first six publications after initialization
cover 60 s. This short control measures replay and scheduling. Geological run cost and stability remain open.

1. `reference` runs the production model through the four-worker controller. The recorder retains every
   immutable publication of a single +5 followed by +1. It first reads the physical fields after step 6.
2. `save` issues five separate +1 commands and one more +1. It reads the published inventory, motion and work
   repeatedly at rest, while an advance is requested and at step 5. At step 5 it also saves the moving planet
   before continuing. Each step must match the reference, including the first subsequent step.
3. `resume` starts in a fresh process. The driver checks the file signature, archive version 2 and graph
   version 3 independently of the loader. The production decoder reconstructs the paused step 5 and a new
   run identity with the original revision as its origin. One worker continues through step 6.
4. `limit` isolates the pressure-domain failure, repeats it on a repaired mesh and checks a contact
   away from the midpoint in Day Time.
5. `long` repeats the comparison with a new run at `N = 1,441,551,168,000,000`. This gives `T/N = 100 s`.
   Require multiple physically selected substeps on each of the first six roots through 600 s.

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

### Comparing direct integration and S03

[Rollback](../@engine/test/motion-replay/Rollback.cpp) opens root 5 at 50 s. Compare the default
advance and two test ceilings on individual attempts. The run configuration stays fixed.
[The direct call](motion-run.md#isolated-controls) receives the same settled matter, exact dyadic
duration and limits. It supplies no clock or publication. Independently validate the S03 clock
and compare every field and the complete report, including rejected counts, bit for bit.

| Test ceiling as a share of the root | Direct at `00beb612` | S03 at `00beb612` and both paths at `0a2ba801` |
| --- | --- | --- |
| Default | Whole root, no cuts | Whole root, no cuts |
| 1/4 | Four quarters, no counted cuts | Four quarters, three cuts |
| 3/10 | Four quarters, no counted cuts | 3/10, 3/10, 3/10, 1/10 with three cuts |

At `00beb612`, the direct caller divided the remaining duration equally before invoking the law.
S03 instead retried the suggested prefix and retained its sibling. Both selected retries, enforced
a 24-cut limit and accumulated work independently. For matching quarters, S01, work and impulses
already agreed. With the 3/10 ceiling the largest corner difference was 0.00178448 m at 60 s.
Both balances passed. The two partitions sampled different intermediate states. The test now
checks the successive cuts at 3/10, 6/10 and 9/10, private coverage and untouched public matter.

For the quarters, remove one S03 subdivision. The third cut must fail in `advanceMotionInterval`
on [1/2, 1] of the root, exactly [55, 60] s, after two private acceptances. Check release of the
lease and working state and reread the original fields. Retry from the same store with two workers
and compare against the clean one-worker solve. Compare default continuation with step 6.

[ClockRounding](../@simulation/test/motion-reference-layers/ClockRounding.cpp) independently
prescribes intervals for a 1 kg, 1 J gas tetrahedron over 2⁻¹⁰ s. The direct caller at `00beb612`
chose thirds for a 3/8 ceiling. At `651b9f25` it retained each 3/8 boundary when the
local error halved the attempt. This gave four rejections and five accepted parts.
At `439238f6` a shorter proposal replaces an unconfirmed cut. The remaining root exceeds 3/8 at
0, 3/16, 6/16 and 9/16. At each start one attempt exceeds the ceiling and the next exceeds
the local error limit. Eight rejections give four internal boundaries. Three slots exhaust the
budget after 3/16 since the remaining 13/16 exceeds the capacity of two slots at 3/8.
Five cover four parts of 3/16 and the last 1/4. Sum each prescribed partition in integer
units of 2⁻⁶⁶ s for exact coverage. The prescribed sequence matched every corner position,
velocity and the final internal energy exactly. Relative to the old thirds the maxima changed
by 7.89 × 10⁻¹² m and 2.64 × 10⁻⁸ m/s, and energy by +5.21 × 10⁻¹¹ J. The root residuals were
+7.60 × 10⁻¹⁷ J for thirds and −3.52 × 10⁻¹⁸ J for five parts, within 2.55 × 10⁻⁸ J.
For independent rounding checks, two thirds rounded up leave a third
two units of 2⁻⁶⁴ s shorter. Nine binary64 tenths leave a tenth four units of 2⁻⁶⁶ s shorter.
Nine slots must fail before any progress. These checks cover one root per case.

[RefinedImpact](../@simulation/test/motion-reference-layers/RefinedImpact.cpp) checks the physical
proposal directly. With a 2⁻¹⁰⁷⁴ m half gap the predicted 2.8046299583901894 × 10⁻¹⁶⁶ s is
4655142270916057 / 2⁵⁷⁶ of the 2⁻²⁶ s root. S02 has a 128-bit denominator, so execution
must reject this existing arithmetic control without a retry, elapsed time or motion.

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

### Off-center impact and angular roundoff

[Scheduling](../@engine/test/motion-replay/Scheduling.cpp) places the two 1 m S04 tetrahedra
from [BoostContact](../@simulation/test/motion-reference-layers/BoostContact.cpp) in Day Time at
epoch T. They approach at 2 m/s each. Pause at the first cut of a 2⁻¹⁹ s root. Compare both exact
children to the binary64 offset returned by a single trial. Require no credited time or work,
then finish the root, check opposite pressure impulses and compare with isolated integration.
The two placements translate both owners equally along X and Y. Each has its own rounded inputs.
At `00beb612` the isolated calculation accepted 39 and rejected 143 attempts in each placement.
S03 accepted 33 and rejected 32. At `651b9f25` both paths used the S03 counts. At `439238f6`
both accepted 39 and rejected 143. Each rejection charges work, including replaced proposals.

The five-point angular integral must agree exactly with
`c × P + mean((r − c) × (Q(r) − P))`, since both deviations average to zero.
Sum absolute products in this separated expression per axis before cancellation, over both
endpoints. This tracks the terms in the [local angular calculation](../@simulation/src/motion-balance-integral/fn/MeasureOwnerMotion.cpp).
The 32ε allowance is an arithmetic margin for these well-scaled fixtures. For scale,
[Ogita, Rump and Oishi, equation 2.4](credits.md#exact-geometry-of-repeated-gravity-pairs)
give a summation bound of γ₆₃ for 64 terms, below 32ε. This comparison alone supplies
no general forward error bound for arbitrary geometry.

The following angular measurements use the two S03 placements at `651b9f25`.

| X and Y origin (m) | First offset (s) | Net momentum residual (kg·m/s) | Reported ΔLz (kg·m²/s) | Exact integral ΔLz (kg·m²/s) | Absolute difference (kg·m²/s) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1.0000000000003426e−6 | 4.74e−11 | −3.42557e−12 | −2.82455e−12 | 6.01e−13 |
| 2 | 9.999999999986028e−7 | 5.52e−11 | −1.33456e−10 | −1.34232e−10 | 7.76e−13 |

At the origin, the old planet-frame product sum was only 11.102 kg·m²/s. Its 7.89e−14 kg·m²/s
allowance falsely rejected a committed result in the test. The separated sum gives 17,304.05
kg·m²/s. After translation it gives 17,309.85 in place of 138,352.62 kg·m²/s. The resulting
32ε allowances are both about 1.23e−10 kg·m²/s. Each placement must reject a +10⁻⁶ kg·m²/s
bias in a private receipt. Both production balances passed unchanged. The discrepancy between
the receipt and the integral has no path back into the inventory. These single impacts do not
measure long-term accumulation of state errors.

### Common motion across a contact boundary

Use the [S04 frame control](motion-boost.md#two-impacts-under-a-change-of-frame) at the origin
for two consecutive Day Time roots. The duration of each is the exact value of binary64 `1.e-6` s,
matching the input to the direct caller. Add (128, 128, 0) m/s to both owners. On each root
check S03 balances and exact agreement with the direct result. The impact can fall on either
side of their shared boundary. Across both roots compare the change in owner 0 X momentum
from the committed fields, including gravity. The frame control's 512ε × 512 m/s times owner
mass allows 4.21 × 10⁻⁸ kg·m/s, including cancellation of the common momentum.

At `00beb612`, only the [isolated pressure impulses](motion-run.md#isolated-controls) agreed
across the two frames. S03 gave 0.3010848122593 and −0.7240498103784 N·s. At `651b9f25` both
paths matched S03 bitwise within each frame. Both balances passed. The committed X momentum changes
were +0.3010848122421 and −0.7240498104075 kg·m/s. Their difference of 1.02513 kg·m/s changes
the owner's mean velocity by 0.00142 m/s in 2 µs. At `439238f6` the two changes were
+0.3010839838753 and +0.3010839838098 kg·m/s, differing by 6.55 × 10⁻¹¹ kg·m/s.
Longer-term accumulation remains unmeasured.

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

At `439238f6`, five successive halvings accept the first 1/32 s. Three more halve the entire
remaining 31/32 s. The same eight-request budget stops on a trial of 31/256 s at 1/32 s.
Separate single attempts on these fields identified the same failure at 626205468622684032 m³
and 3.0545747936227064 × 10²⁸ J. The isobaric deficit was 6.60558 × 10¹³ m³ against 4,449.46 m³.

On the first retry the [repair control](../@engine/test/motion-replay/Scheduling.cpp) requests
a bisection of the compressed owner before motion. Discard its old stage and associated failure.
Recompute the 1/2 s trial on the two children and compare the reported S04 cause with a separate
single attempt on those exact fields. The midpoint at 1/4 s failed for 3.13003588365753664 × 10¹⁷ m³
and 1.5289688057151155 × 10²⁸ J. Exhausting the subdivision budget must preserve that new cause
and leave the original store untouched.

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

### Shared scheduling controls

The seven recorded boundaries, six interval reports and both v2 archives from the 60 s run
matched byte for byte between `00beb612` and `0a2ba801`. Each default root used one attempt.
The table reports one run per revision. Both save runs included direct comparisons. The earlier
run measured discrepancies while the later one required exact agreement. The pressure and contact
process added the translated pair and both angular bias checks. Its timing includes different work.
The shared host and single samples preclude a speedup estimate.

| Process | `00beb612` (s) | Peak bytes | `0a2ba801` (s) | Peak bytes |
| --- | ---: | ---: | ---: | ---: |
| Reference | 14.97 | 12,320,768 | 14.68 | 11,337,728 |
| Save, transition, repair and rollback | 34.78 | 14,024,704 | 35.21 | 14,303,232 |
| Fresh restoration and continuation | 1.41 | 6,291,456 | 1.43 | 6,078,464 |
| Pressure and contact | 4.61 | 6,291,456 | 2.14 | 6,455,296 |

The independent S09j diagnostic route passed at `0a2ba801` in 31.95 s with 13,860,864 peak bytes.

With the frame control added, `limit` reached the failed momentum check at `651b9f25` in 5.33 s
(6,602,752 peak bytes). At `439238f6` it passed in 23.74 s (6,684,672 peak bytes).
At the origin the 2⁻¹⁹ s control went from 65 to 182 attempts per path. The two 1 µs roots
together went from 68 to 188 attempts per frame and path. The run includes repeated contact
searches. Its cost cannot be extrapolated to a planet without measuring the contact workload.

### Six roots with the revised cut policy

Run `long` with seed 42, normal mixing, 200 owners and `N = 1,441,551,168,000,000` fixed at startup.
The first six roots each span `T/N = 100 s`. At each revision the six +1 commands and the +5
followed by +1 gave bitwise identical fields and reports at every boundary. Counts below cover
one route. The baseline log identifies `324a1a14`, with the same executable source as `00beb612`.

| End (s) | Accepted / rejected at `324a1a14` | Accepted / rejected at `d2859e8e` | New peak pressure (GPa) | New energy residual (J) | Allowance (J) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 9 / 8 | 8 / 10 | 160.798236 | −1.70453e+20 | 3.43361e+24 |
| 200 | 9 / 8 | 8 / 10 | 160.821378 | −6.04442e+19 | 4.78430e+24 |
| 300 | 10 / 9 | 10 / 16 | 160.890097 | +4.10016e+19 | 4.70917e+24 |
| 400 | 10 / 9 | 10 / 16 | 160.931709 | +1.02036e+19 | 4.32001e+24 |
| 500 | 11 / 10 | 10 / 16 | 160.901876 | +4.50713e+19 | 4.71736e+24 |
| 600 | 11 / 10 | 9 / 13 | 160.842869 | +3.80617e+19 | 3.99661e+24 |

Each earlier rejection left two children, adding one final part. This gives 60 − 6 = 54
rejections from the logged accepted counts. At `d2859e8e`, [replaced cuts](motion-run.md#resolution-and-rejection)
also count as rejected attempts. The reports give 55 accepted and 81 rejected, or 136 attempts
compared with 114. The largest absolute energy residual divided by its root allowance changed
from 4.67 × 10⁻⁵ to 4.96 × 10⁻⁵.

Pressure is the largest owner value at each published boundary. The largest of those six values
changed from 160.932004 to 160.931709 GPa at 400 s. These maxima alone cannot identify a local
pressure error or an extremum inside a root. Wall time for both routes went from 236.59 s to
127.91 s in separate shared-host runs. Neither log isolates the native `long` process peak memory.
The two samples cannot establish a speedup or predict geological evolution.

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
