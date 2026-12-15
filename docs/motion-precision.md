# Precision of planetary motion

Apply the [numerical findings rule](architecture.md#numerical-findings) in Deep Time and Day Time.
Fix the site, starting matter, timed inputs, observable and duration. Report discrepancies and limits in SI units.
The 0.125 m voxel grid only projects the result. It sets no minimum motion, transfer or contact area.

## Decisions before publication

Check balances for each drift, instantaneous impulse, their composition and the entire physical root interval.
Check affected owners before opposite contributions can cancel. Current motion assumes an isolated system. Any external exchange
requires constituent fluxes, energy including work, impulse and angular impulse in each affected balance.
Here h is the trial duration in s and H the [shape gradient norm](motion-law.md#duration-and-error) in m⁻¹.

| Check and units | Reference and limit | Time and accumulation | On failure | Cost and scope |
| --- | --- | --- | --- | --- |
| [Coverage](motion-run.md#boundaries-and-units) (s) | Exact rational boundaries and effective input times | Cover each root once in order. Round each duration once for the law. | Reject gaps, overlaps and invalid cuts. | [Up to 4,096 substeps per root](motion-run.md#resolution-and-rejection) |
| [Replay](motion-replay.md#what-must-agree) (bits) | Exact physical state for the same platform, version, configuration, timed inputs and ordered roots | Compare boundaries and continuation across worker counts, scheduling, passive reads, pauses and restore. | Fail on the first different bit. | [Repeat runs](motion-replay.md#3d-s07-initialization). Cross-platform bit equality is best effort. |
| [Constituents](motion-balance.md#state-impulses-and-transport) (kg) | Exact keys and kilograms per moving owner | Every balance. Check each [remap](material-refinement.md#restriction-and-acceptance) separately at zero elapsed time. | Reject unexplained changes. | [Remap storage](material-refinement.md#cost-and-failure) |
| [Linear and angular momentum, center of mass](motion-balance.md#state-impulses-and-transport) (kg·m/s, kg·m²/s, m) | 10⁻¹⁰ of pre-cancellation scales plus propagated storage errors in momenta, arms and displacements | Every balance. Check owner impulse, separate impulse sums and whole-body transport. | Reject imbalance. | [Endpoint reduction](motion-balance.md#smooth-expansion) |
| [Energy](motion-balance.md#energy-and-work) (J) | Owner heating versus work, then 0.001 of each relevant exchange. Separate storage bounds at zero work. | Every balance. Compensate signed work and impulses per owner. Recompute root limits. | Reject any failed identity. | [Temporary work rows](motion-balance.md#load-diagnostics-and-retry) cost 176 bytes per owner. |
| [Trajectory](motion-law.md#duration-and-error) (s, m, m/s) | Acoustic and deformation limits. Divide position error by 1/H and velocity error by the largest of sound speed, velocity spread and 1/(hH). | Each trial. Errors can alter later loads. | Shorten unstable or inaccurate trials. | [Finer steps](motion-reference.md#equilibrated-200-volume-result) repeat force solves. |
| [Pressure work](motion-work.md#turning-points-and-quadrature) (m³, J, Pa) | Compare stored and swept volumes, work and pressure quadrature against local changes and midpoint pressure. | Each smooth drift. Check reversals before work cancels. | Retry resolvable conflicts. | [Turn controls](motion-work.md#reproduction-on-a-liquid-element) including reference solves took 0.25 → 0.74 s and 3.16 → 3.33 MB peak across builds. |
| [Pressure increment](motion-reference.md#estimating-the-pressure-increment-before-acceptance) (Pa) | Estimated split difference ≤ 10 × integration limit × maximum absolute pressure change + 0.1 Pa | Each trial per connected body. Skip bodies with changing neighbours or unilateral reactions. | Retry excess. Keep work checks everywhere. | [600 s replay](motion-replay.md#3d-s07-initialization) grew from 44 to 60 substeps. |
| [Contact resolution](planet-adaptation.md#error-on-one-occupied-patch) | Divide the smaller opposing normal speed (m/s) by the normal speed range on the patch (m/s). Round the dimensionless ratio (1) outward. Limit 0.001. | Each start and retry. A mean can hide simultaneous opening and closure. | Bisect and reassess at the same time or reject. | [Search timings](planet-adaptation.md#cost-of-finding-requests) exclude remap. |
| [Coordinate storage](motion-work.md#geometry-and-storage) (m, m³, J) | Project half coordinate spacings into volume and work. | Each drift endpoint. Repeated bias can accumulate. | Stop at an unresolved coordinate conflict once other retryable errors clear. | [Halving can lose resolution](motion-reference.md#first-step-and-numerical-resolution). |
| [Material validity](motion-state.md#joint-recovery) (kg, m³, J, Pa, K) | Joint phase domain and recovery residuals for the supplied inventory | Each stage. Assess persistent parameter bias separately. | Reject unsupported states. Preserve inputs. | [170 GPa control](motion-replay.md#pressure-boundary-and-longer-intervals) tests coverage only. |

## Independent limits

[`MotionLimits::maximumRelativeError`](../@simulation/src/planet-motion/schema/MotionLimits.hpp) defaults to 0.001.
[StepResolution](../@simulation/src/planet-motion-stage/fn/StepResolution.cpp) checks trajectory and pressure work
together because both estimate error on the same drift. [`MotionReport::maximumRelativeError`](motion-monitor.md#work-and-balance)
records their largest accepted indicator. The pressure increment can independently force a cut. Its factor of ten
allows one fewer relative digit than pressure quadrature. [Two recovery allowances](mixture.md#numerical-scope) contribute 0.1 Pa.

Tightening integration to 0.0005 reduces the pressure increment factor from 0.01 to 0.005. Its 0.1 Pa term stays fixed.
On the [same 1/512 s iron drift](../@simulation/test/motion-balance/MotionWorkTests.cpp) both settings must give identical
exchange and [energy allowance](motion-balance.md#energy-and-work). Setting the limit to half the measured indicator
must request a 1/1024 s retry. The [contact check](../@engine/test/motion-accuracy/CheckMotionAccuracy.cpp) requires
0.001 on the split request. Its [selector](../@simulation/src/motion-accuracy/fn/MotionAccuracy.cpp) takes no integration limit.
A different trajectory can still change subsequent exchanges and contact traces.

Compare trajectory, work, pressure and spatial detail separately against a control or finer calculation at the same
physical time. The [layer](../@simulation/test/motion-reference-layers/LayerChecks.hpp) and [sphere](motion-sphere.md#independent-observations)
controls set their own 0.001 energy targets. Measure wall time and peak resident bytes on both paths.
Both platforms require the same laws and balances.

[Retry](planet-run.md#failed-motion-trials) from the same private start only when the trial requests a shorter duration.
Rejected trials earn no time, impulse or work. A failed root preserves committed matter, time and continuation.
A shorter trial may stay within S04 validity. It cannot extend the material law's range. If storage cannot resolve a [required exchange](motion-balance.md#resolution-of-a-small-change-in-binding-energy),
improve its representation before accepting it.

## Evidence by consequence

- **Local motion.** After 1 µs / 256, the [quarter-length trial](motion-contact-resolution.md#separating-the-two-acceptance-decisions)
  passed the balances but lost contact. The full second request failed. In a separate [control](motion-contact-resolution.md#checking-the-initial-trace),
  an earlier construction completed the interval by erasing a 0.49070846484 m/s tangential difference.
  Check contact area and each corner's trajectory and velocity. Clearance alone cannot establish physical release.
- **Storage.** The [0.5 s drift](motion-balance.md#reproduction-and-limits) at 6,371,000 m leaves an angular residual
  of −1.49 × 10⁻⁸ kg·m²/s within 6.88 × 10⁻⁸ kg·m²/s. Four additional coordinate spacings fail.
  The first discrepancy alone is advisory. This control covers one write.
- **Accumulation.** In [`checkCancellation`](../@simulation/test/motion-balance/MotionWorkTests.cpp), four impulses
  of 0.75 kg·m/s between opposing ±2⁸² kg·m/s loads must survive as 3 kg·m/s.

Compare both signed and absolute residual sums. The [600 s replay](motion-replay.md#pressure-boundary-and-longer-intervals)
ran on macOS arm64 at `0e3ce68a` with seed 42 and 200 owners. Production physics and replay were unchanged at `612580f5`.
The first two 100 s roots reached −2.20835 × 10²⁰ J together. Four positive residuals reduced the net to −9.25692 × 10¹⁹ J.
All six passed individually. Their absolute sum was 3.49100 × 10²⁰ J against summed allowances of 2.59669 × 10²⁵ J.
These [six root reports](../@engine/test/motion-replay/MotionReplayMain.cpp) cannot reveal cancellation inside
the 60 substeps or certify long-term stability.

The separate [200-volume comparison](planet-reference.md#equilibrated-200-volume-planet) measured the physical signal.
At 600 s the largest ray displacement difference between seed 42 at 0.01 and zero mixing was 790.688 m against
0.97336 m of control drift and refinement changes. Measure the frequency, sign and persistence of small contributions
and their effect on the next state. Never discard them or widen unrelated tolerances to finish a run.
