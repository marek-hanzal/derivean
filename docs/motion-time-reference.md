# Time resolution on moving S01 fields

## One clock

These CPU measurements use `00beb612`, macOS 27.0.1 arm64, Apple M3 Max, release, two participants on a shared host.
Each Deep Time run fixes **N** at creation. Its only published cuts are k/N. S03 chooses [dimensionless subdivisions](intervals.md)
inside each root. The laws receive the corresponding durations in seconds. With T = 144,155,116,800,000,000 s, the
following independent runs all finish at exactly 100 s. The default N serves as a short motion check.

| N | k | T/N in s |
| ---: | ---: | ---: |
| 1,441,551,168,000,000 | 1 | 100 |
| 14,415,511,680,000,000 | 10 | 10 |
| 28,831,023,360,000,000 | 20 | 5 |

### Reproduction

Use the [planet reference](planet-reference.md) input, seed 42, four shells, surface refinement 0 (200 tetrahedra),
mixing 0 and 0.01. Leave all tolerances and limits at their defaults. For each of the six cases in its own process:

1. Set the configuration and target above on a fresh `RunStatus<Snapshot>`. Call
   [computeBoundary](../@engine/src/planet-run/fn/ComputeBoundary.hpp) with `PlanetModel`, `WorkQueue{2}`,
   no cancellation or Day Time request, first to initialize, then once per root. Retain the initial and previous snapshots.
   Require exact time, revision k+1, 200 owners, zero spatial repairs, matching accepted counts and elapsed duration.
2. Run [independent balances](../@engine/test/motion-reference/Conservation.hpp) per root and over the full history with
   the sum of those energy allowances. Check every component identity and mass. Read accepted and rejected counts from
   the motion report and evaluations, batches, cuts and peak candidate bytes from the committed interval.
3. In a separate measurement build under `.out`, time nested calls with a steady clock and process user + system
   `getrusage` differences, subtracting child times. Measure initialization and each complete boundary separately.
   Read the process peak in bytes with `/usr/bin/time -l`. A probe around
   [advanceMotionStage](../@simulation/src/motion-graph/fn/MotionGraph.cpp) records the exact occurrence and
   the start's [duration limit](../@simulation/src/planet-motion-stage/fn/StepResolution.cpp). Record the first start,
   then only successful endpoints' corner positions, velocities, owner pressures and balances. Check exact contiguity
   through the committed end. Discard readings from an incomplete root. The probes only observe the solve.

### Admission and work

At rest the maximum corner speed difference is zero. H is the norm of the four shape gradients in m⁻¹.
The limiting owner has the following sound speed c and maximum corner acceleration difference Δa.

| Mixing | Owner | c (m/s) | H (m⁻¹) | Δa (m/s²) | Range of 1/(3cH) across owners (s) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 65 | 11,175.9221 | 1.794494 × 10⁻⁶ | 3.58085 × 10⁻⁶ | 16.620858–88.884256 |
| 0.01 | 23 | 11,177.3044 | 1.794494 × 10⁻⁶ | 0.0409710 | 16.618802–88.891031 |

All 200 pass the opening acoustic condition at 10 s. All 200 fail it at 100 s. Holding the opening limits fixed
would give Σ ceil(100 × 3cH) = 772 owner updates versus 1,400 with a shared acoustic bound. This arithmetic ignores
time evolution, coupling, global gravity and error checks. It gives no measured acceleration factor.

The first 100 s trial at mixing 0.01 requests 15.787862 s at owner 23. The next trial reports
`motion impulse or swept volume exceeds error limit` at 38. The same diagnostic occurs at 43 after 31.575722 s.
The diagnostic alone cannot distinguish the pressure increment from other error estimators. Accepted durations in s,
rounded here to six decimals, were 7.893931 twice, 15.787860, 7.893940 twice, 15.787974, 15.788237, 15.788738 and 5.271449.
At 15.787862 s owner 23 has speed spread 0.629439 m/s and acceleration spread 0.036674 m/s².
The unmixed run takes six durations near 15.789815 s and a final 5.261112 s.

| Mixing | T/N (s) | Accepted / rejected | S03 evaluations / batches / cuts | Start CPU / wall (s) | Advance CPU / wall (s) | CPU s per physical s | Peak RSS / candidate (B) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 100 | 7 / 6 | 52 / 39 / 6 | 6.683 / 4.192 | 4.819 / 4.837 | 0.0482 | 8,912,896 / 202,128 |
| 0 | 10 | 10 / 0 | 40 / 30 / 0 | 6.679 / 4.193 | 9.823 / 9.843 | 0.0982 | 9,158,656 / 219,408 |
| 0 | 5 | 20 / 0 | 80 / 60 / 0 | 6.717 / 4.234 | 20.091 / 20.291 | 0.2009 | 8,912,896 / 219,408 |
| 0.01 | 100 | 9 / 8 | 68 / 51 / 8 | 6.669 / 4.187 | 7.121 / 7.131 | 0.0712 | 8,962,048 / 201,904 |
| 0.01 | 10 | 10 / 0 | 40 / 30 / 0 | 6.689 / 4.201 | 9.748 / 9.766 | 0.0975 | 8,978,432 / 219,072 |
| 0.01 | 5 | 20 / 0 | 80 / 60 / 0 | 6.685 / 4.201 | 19.993 / 20.063 | 0.1999 | 8,978,432 / 219,072 |

Advance time includes probes, excludes independent post-checks. Candidate storage is the maximum reported by S03.
The next table partitions advance CPU seconds. Count only the outer gravity overload with a batch argument,
`recoverMotionMaterial`, contact search and motion constraints, the S09e accuracy callback and `checkMotionBalance`.
Other mechanics includes initial stage and trial work outside these functions. Control includes cut decisions,
recording, publication and the unassigned remainder of `computeBoundary`. This includes timing overhead.
The small control times cannot isolate scheduling alone. One run per case gives no timing confidence interval.

| Mixing | T/N (s) | S05 calls / s | S04 | Other mechanics | Contact | S09e accuracy | Balance | Control | Probes |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 100 | 14 / 4.4953 | 0.1478 | 0.1586 | 0.0033 | 0.0028 | 0.0084 | 0.00115 | 0.00204 |
| 0 | 10 | 29 / 9.2424 | 0.3046 | 0.2340 | 0.0053 | 0.0025 | 0.0222 | 0.01011 | 0.00228 |
| 0 | 5 | 59 / 18.9010 | 0.6245 | 0.4799 | 0.0108 | 0.0053 | 0.0454 | 0.02053 | 0.00377 |
| 0.01 | 100 | 21 / 6.6464 | 0.2189 | 0.2332 | 0.0050 | 0.0036 | 0.0102 | 0.00133 | 0.00235 |
| 0.01 | 10 | 29 / 9.1818 | 0.3034 | 0.2224 | 0.0053 | 0.0025 | 0.0210 | 0.00952 | 0.00217 |
| 0.01 | 5 | 59 / 18.8274 | 0.6194 | 0.4635 | 0.0110 | 0.0053 | 0.0434 | 0.01916 | 0.00377 |

In the mixed 100 s root the nine accepted trials used 5.768 CPU s. Six acoustic refusals together used 0.000109 s.
The other two refusals used 0.339 and 0.677 s with one and two S05 calls respectively. Resolving all eight
failures into cuts took another 0.000166 s inside control. Initialization had its own 15 S05 calls (4.776 CPU s).
The advance's 21 calls include one opening evaluation. Ten publications require ten such openings. Costs depend
on the actual sequence of accepted and rejected solves and the frequency of publication.

### Repeat without concurrent project workloads

At `aa62ec50` only the test and this document changed from `00beb612`. Repeat the measurement in a reserved slot,
after the other builds exit and with no running game. OS and desktop background activity remains. The six processes
ran sequentially in 95.10 s. The recorded binary corner samples and all non-timing rows, including exact cuts, balances
and counts, matched the shared-host run byte for byte. This compares the recorded observables.
[Full state replay](motion-replay.md) is a separate check.

| Mixing | T/N (s) | Start CPU / wall (s) | Advance CPU / wall (s) | S05 CPU (s) | Control CPU (s) | Peak RSS (B) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 100 | 6.591 / 4.134 | 4.689 / 4.693 | 4.368 | 0.00108 | 8,962,048 |
| 0 | 10 | 6.587 / 4.131 | 9.618 / 9.625 | 9.048 | 0.00971 | 9,076,736 |
| 0 | 5 | 6.601 / 4.142 | 19.477 / 19.492 | 18.313 | 0.02018 | 8,978,432 |
| 0.01 | 100 | 6.623 / 4.156 | 7.039 / 7.047 | 6.569 | 0.00134 | 9,109,504 |
| 0.01 | 10 | 6.620 / 4.151 | 9.609 / 9.615 | 9.051 | 0.00898 | 9,027,584 |
| 0.01 | 5 | 6.574 / 4.123 | 19.489 / 19.500 | 18.349 | 0.01873 | 9,158,656 |

In the mixed 100 s root the nine accepted trials used 5.706 CPU s and the eight rejected trials 1.004 CPU s.
Six acoustic refusals took 0.000105 CPU s combined. The two other refusals used 0.334 and 0.670 CPU s.
One repeat under a different host load establishes neither a performance improvement nor a variance estimate.

## Trajectory and balances

Compare maxima across matched corners, mean velocities of uniform owners and pressures with the largest change from
the same initial fields on the finer path. At 10 s use the [first-step limits](motion-reference.md#first-step-and-numerical-resolution)
of 1% plus 10⁻⁸ m, 10⁻¹⁰ m/s and 0.1 Pa. The runs with T/N = 10 and 5 s reproduce the first-step checks for both
inputs. At mixing 0.01 the errors at 10 s are 0.010304 m, 0.0016461 m/s and 13,471.4 Pa against changes of
3.37676 m, 0.327354 m/s and 2,639,504 Pa. At 100 s report sensitivity separately. No global bound follows from a local limit.

| Mixing | T/N (s) | Max position difference (m) | Max mean velocity difference (m/s) | Max pressure difference (Pa) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 100 | 0.000040585 | 2.66846 × 10⁻⁷ | 33.3241 |
| 0 | 10 | 0.000012048 | 8.57995 × 10⁻⁸ | 9.82983 |
| 0.01 | 100 | 0.525493 | 0.0121200 | 595,284 |
| 0.01 | 10 | 0.326676 | 0.00556276 | 286,419 |

The T/N = 5 s reference has 100 s scales of 0.0112722 m, 0.0000695904 m/s and 8,441.94 Pa without mixing,
262.638 m, 2.13297 m/s and 199,397,700 Pa with mixing. The unmixed owner 100 centroid moves 3.83384 × 10⁻⁶,
9.62760 × 10⁻⁵ and 0.000389006 m after 10, 50 and 100 s. Zero mixing leaves a measurable acceleration.
The mixed centroid moves 0.223629, 5.35213 and 18.8619 m.
All 200 centroids move on both fine paths. Displacements at 100 s range from 0.133 to 4.325 mm in the control
and from 3.915 to 133.902 m with mixing.

### An interior reversal

Follow X at corner 1 of owner 6, shared with corner 0 of 38. Start at (18044.801083, 878909.760752, 1459763.286608) m.
This example was selected after scanning the mixed path. Compare the same node, component, order and overlapping
sign-change windows. No lower bound on acceleration throughout a window is available. The only timing resolution
claimed is the spacing of samples. The sign of velocity at 40 s is sensitive to N.

| T/N (s) | Sign-change window (s) | X velocities at its ends (m/s) | First sampled X minimum relative to start (m) | X shift at 100 s (m) | X velocity at 100 s (m/s) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 39.46966–47.36360 | −0.0121173, +0.0947088 | −2.19171 | 41.92854 | 1.738834 |
| 10 | 40–50 | −0.0006079, +0.1461242 | −2.21231 | 41.58914 | 1.731040 |
| 5 | 35–40 | −0.0391832, +0.0069221 | −2.12268 | 41.51141 | 1.719526 |

The 100 and 5 s windows overlap. The 10 and 5 s windows only touch at 40 s. A single initial and final
reading misses the negative excursion. Across all six runs the two copies of the shared corner agree in position and
velocity at every sampled endpoint. The neighbouring pressures evolve separately. Changes by 100 s for owners 6 and
38 are +29,883,529 and +64,586,175 Pa in the single root, +30,050,636 and +65,132,285 Pa on the fine path.
This checks continuity of their common motion. Both owners already have nonzero opening loads.

### Accumulation

All six histories preserve every constituent exactly (0 kg discrepancy). The energy columns sum accepted substep
residuals with and without sign and their individual allowances. The last two columns integrate the initial and final
physical fields independently about the fixed world origin. Every root was checked separately before publication.

| Mixing | T/N (s) | Signed / absolute / allowed (J) | Linear (kg·m/s) | Angular (kg·m²/s) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 100 | +1.3580 × 10¹⁶ / 6.7351 × 10¹⁶ / 6.6692 × 10¹⁹ | 6.0774 × 10¹⁰ | 3.6938 × 10¹⁸ |
| 0 | 10 | −2.5646 × 10¹⁶ / 1.8261 × 10¹⁷ / 6.6581 × 10¹⁹ | 1.0999 × 10¹¹ | 1.8505 × 10¹⁸ |
| 0 | 5 | +2.5294 × 10¹⁶ / 3.2282 × 10¹⁷ / 6.6531 × 10¹⁹ | 7.5289 × 10¹⁰ | 1.3380 × 10¹⁸ |
| 0.01 | 100 | −1.6034 × 10²⁰ / 1.6034 × 10²⁰ / 3.4613 × 10²⁴ | 8.0338 × 10¹⁰ | 1.3353 × 10¹⁸ |
| 0.01 | 10 | −8.2535 × 10¹⁹ / 8.2535 × 10¹⁹ / 3.4636 × 10²⁴ | 8.6081 × 10¹⁰ | 3.4350 × 10¹⁸ |
| 0.01 | 5 | −2.0590 × 10¹⁹ / 2.0590 × 10¹⁹ / 3.4603 × 10²⁴ | 4.2556 × 10¹⁰ | 1.0355 × 10¹⁸ |

For the mixed 100 s root the recomputed energy allowance is 3.4318 × 10²⁴ J. The independent 100 s momentum
scales give limits near 2.207 × 10¹⁷ kg·m/s and 1.679 × 10²⁴ kg·m²/s. Maximum center drift is 2.67 × 10⁻¹⁰ m
or less against 2.16 × 10⁻⁷ m. The [separate replay](motion-precision.md#evidence-by-consequence) extends the
mixed history through six roots at this N. At 600 s the signs have changed. The 100 s trend cannot predict later drift.

## Day Time

Use the production `00beb612` binary with `--mcp --headless` on macOS arm64. In the
[comparison of five +1 requests with +5](motion-time.md#two-ways-to-request-the-same-boundaries), take the
[v2 save](planet-archive.md#binary-layout-version-2) at 3/N from the +1 sequence at N = 1,441,551,168,000,000.
Keep the same seed 42, 200 owners, mixing 0.01 and no timed physical inputs. Use two new processes with
separate private profiles.

1. Restore that save and issue `game_advance` twice, one root per request. Compare the fields and readings at
   3/N, 4/N and 5/N against the original uninterrupted run.
2. On a copy of the 3/N data use the [test helper](../@engine/test/planet-restart/FinalIntervalControl.hpp)
   `detail::boundaryControl(status, 3, 0)`. Encode this independent initial condition at N/N with revision N+1.
   It supplies no history through the intervening ages. Restore it and call `game_enter_day_time`. Compare both
   sides of entry before advancing. Then issue two `game_advance_day_time` requests, each for T/N = 100/1 s.
   Both keep k = N and increment the revision once. The final time is exactly T + 200 s.

At each paused boundary verify `game_get_state`, read `game_get_planet_diagnostics`, call `game_query` at the
same fixed site in owner 100 and save. Entry preserves time T, revision, fields and readings. Diagnostics report
a cursor gap (`timeModeChanged`) and no previous work at entry. Both following intervals are adjacent.
The site's Z velocity is the owner's mean plus the contribution from its momentum gradient.

| Matched Deep Time k | Seconds since entry | Mean Z velocity (m/s) | Gradient contribution at site (m/s) | Owner Z acceleration (m/s²) |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 0 | +0.04914868 | +0.00790930 | −0.00218773 |
| 4 | 100 | −0.11807190 | +0.05773280 | −0.00105721 |
| 5 | 200 | −0.21589683 | +0.00761965 | −0.00090689 |

At each match compare all 50,216 bytes from the v2 material counts through the end of the payload
(200 volumes, 400 components, 600 gradients, zero continuation bytes). All bytes, full site readings and
planet inventories agreed. Reconstruct the [affine velocity](motion-balance.md#state-impulses-and-transport)
at the site from the stored corners, momentum, slopes and masses using rational arithmetic. The largest
absolute Z difference from MCP was 1.11 × 10⁻¹⁷ m/s rounded up. The site samples bracket a sign change in
the first 100 s. They cannot resolve its instant, intervening excursions or a material particle trajectory.

Apart from the boundary identifiers and clocks, the full interval reports and owner work matched across modes.
In the first interval the Z impulses on owner 100 from pressure and gravity were +1.2858354001984598 × 10²⁵ and
−1.2864284915056874 × 10²⁵ kg·m/s. Their sum accounts for the negative mean velocity change.
Over the two successive intervals the [owner impulse residual](motion-balance.md#state-impulses-and-transport)
norms were 8.31 × 10⁸ and 1.57 × 10⁹ kg·m/s rounded up, each below 10⁻¹⁰ of the summed impulse magnitudes
(about 4.35 × 10¹⁵ kg·m/s). The corresponding Z discrepancies divided by owner mass were below
2.70 × 10⁻¹⁴ m/s. Both intervals passed their [balance checks](../@app/test/planet/motion_balance.py).
The first restored interval reported 232,736 peak candidate bytes in both modes against 226,016 uninterrupted.
The next reported 226,128 in all three paths.

On a shared host the two advances took 9.277 and 10.665 s wall in Deep Time and 9.245 and 10.589 s in Day Time
including MCP polling. The complete observations took 20.778 and 20.754 s wall with game peak resident sizes
15,384,576 and 15,302,656 bytes. These single observations exclude initial planet generation.

## Weak attraction

Run the [pressure bodies check](../@engine/test/motion-reference/PressureBodies.cpp) with the existing opt-in target.

```sh
(cd @app && xmake build -j 2 derivean-motion-reference-tests)
.out/engine/derivean-motion-reference-tests 200
```

Use the regular tetrahedra at 1.0001 times the [equilibrium length](motion-reference.md#estimating-the-pressure-increment-before-acceptance).
Both start at rest with the same S04 inventory, 27.246 GPa and 3,500 K. Each has mass M = 2.732115 × 10²⁴ kg.
`regularBodies` builds four corners with two positive and two negative offsets on each axis about (0, 0, 0)
and (D, 0, 0), D = 10⁹ m. Averaging the stored opening coordinates as rationals gives these centers exactly.
The largest opening corner radius is 10,706,503 m rounded up. The bodies deform under internal loads while
mutual gravity accelerates their centers in opposite directions. Removing the second body in a separate control
leaves the first center within 10⁻⁹ m of its origin after 4,000 s at N = 144,155,116,800,000.
With both bodies, the first center advances 1,458.797775 m.

Use the [inverse-square law for particles](credits.md#spherical-gravity-controls) in Newton I.XII, Proposition LXXV,
and [CODATA G](credits.md#physical-constants-and-blackbody-color). The theorem for two spheres does not apply to
tetrahedra. Instead bound the change of the particle kernel from the initial center separation. Let r be the vector
between two mass elements divided by D. The normalized X attraction is f(r) = rₓ/|r|³. The projected acceleration
is GM/D² times the mass-weighted mean of f. For the control each center may move up to 2 × 10⁻⁶ D and each corner
may be at most 0.011 D from its center. The test verifies these size and displacement conditions at each
published boundary of the two test runs. The 0.64% estimate below is conditional on both bounds holding throughout.

Expand about the initial X unit vector. The mean first-order term has magnitude at most 2 × 4 × 10⁻⁶ because
internal offsets average to zero. Along any unit direction u, writing n = r/|r|, the second derivative is
(15 nₓ(n·u)² − 6 uₓ(n·u) − 3 nₓ)/|r|⁴. With b = 0.022004, the total relative bound is
8 × 10⁻⁶ + 12 b²/(1−b)⁴ < 0.0064. The same bound on velocity ±GMt/D² and displacement ±GMt²/(2D²)
follows by integrating from rest while the geometry stays in range. The endpoint checks cannot certify every
intermediate configuration. This conditional control tests the cumulative weak signal, independently of internal deformation.
It holds G fixed at the simulation value. Its experimental standard uncertainty of 0.00015 × 10⁻¹¹ m³ kg⁻¹ s⁻²
would separately give about 0.033 m of uncertainty on the leading 4,000 s displacement.

Follow corner 0 of body 0 relative to its own centroid along X. Compare four boundaries at N = 144,155,116,800,000
to every fortieth boundary at 40N. Require the same velocity signs there, a resolved reversal and the same number
of sign changes on both sampled paths. The implementation uses the same [S03 advance](../@engine/src/planet-run/fn/PlanetModel.cpp)
as the planet. Exact cuts, component masses and the independent full-history balances must pass.

| N | k | T/N (s) | Center X (m) | Relative corner shift (m) | Relative velocity (m/s) | Pressure (Pa) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 36,038,779,200,000 | 1 | 4,000 | 1,458.79777518 | −14.94432 | 0.238245 | 27,247,348,759 |
| 144,155,116,800,000 | 4 | 1,000 | 1,458.79777502 | −17.84514 | 0.236807 | 27,247,535,493 |
| 5,766,204,672,000,000 | 160 | 25 | 1,458.79777619 | −25.99550 | 0.236380 | 27,248,059,847 |
| 14,415,511,680,000,000 | 400 | 10 | 1,458.79777624 | −26.17637 | 0.236806 | 27,248,071,486 |
| 28,831,023,360,000,000 | 800 | 5 | 1,458.79777625 | −26.20223 | 0.236867 | 27,248,073,150 |

The first, fourth and fifth rows are separate sensitivity runs with the same pair and the indicated N and k.
The single root accepted 43 steps (25.556–204.447 s) and cut 42 trials. In its private endpoints the three
sign changes fall in 1,022.17–1,073.27, 2,120.90–2,146.46 and 3,168.62–3,270.82 s. The finest samples bracket
them at 1,060–1,065, 2,130–2,135 and 3,190–3,195 s. The signed and absolute sums of leaf residuals are
−5.6724 × 10²¹ and 1.0984 × 10²² J, versus 1.5481 × 10²⁵ J summed allowances. The root allowance is
3.5076 × 10²³ J. Full-interval linear and angular discrepancies are 1.5774 × 10⁹ kg·m/s and 2.3234 × 10¹⁹ kg·m²/s.

The 4,000 s root misses the finest relative position by 11.26 m despite center agreement to 2 × 10⁻⁶ m.
The last refinement changes that relative position by 0.02586 m and pressure by 1,664 Pa. This distinguishes
the timing of deformation from center transport. No uniform long-time error guarantee follows from balance alone.
Calling only `checkPressureBodies` in a temporary test entry point took 0.26 → 0.37 s wall, 0.01 → 0.17 s CPU and
3,309,568 → 4,014,080 peak resident bytes before and after the two additional paths. Separate instrumented
single-root and 10 plus 5 s reference processes took 0.23 and 1.07 s wall, with 3,915,776 and 3,850,240 peak bytes.

## Limit of the cost estimate

On this mesh all owners participate in every S05 call, including 19,900 distinct mutual pairs per evaluation.
A cost estimate must include initialization, N synchronizations and the actual local and coupled evaluations,
including failed trials. Even holding only the mixed, single-root control cost of 0.001326 CPU s per publication
fixed at that N gives roughly 61,000 CPU years. Repeating the mixed 100 s windows at constant cost would take
about 325, 445 and 913 million CPU years on the shared host or 322, 439 and 890 million in the reserved slot.
These illustrations assume constant cost, full activity and uninterrupted validity. They do not predict the
active fraction, synchronization cost or stability of later laws. The 200-volume cost profiles cover the first 100 s,
with the [Day Time control](#day-time) spanning 200 s from a separate boundary and earlier replay evidence to 600 s.
The two-body case covers 4,000 s on a different inventory. No measured path reaches 4.568 billion years.
Merely requesting fewer publications cannot bypass the acoustic limit, the pressure and work checks
or the cost of coupled forces.
