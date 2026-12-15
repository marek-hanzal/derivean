# Mechanical intervals in one planet run

## Boundaries and units

[PlanetModel](../@engine/src/planet-run/fn/PlanetModel.cpp) starts from the
[S08 publication](seeded-graph.md) on the selected grid. Initialization and
[restoration](../@engine/src/planet-restoration/fn/PlanetRestoration.cpp)
call [evaluateMotion](../@simulation/src/planet-motion/fn/EvaluateMotion.cpp)
on one immutable view. They recover S04, S05 and acceleration without a
duration, successor revision, impulse or work.

In [Deep Time](intervals.md#deep-time-and-day-time) the run chooses `N` once.
One root advances the fraction of the scenario from `k/N` to `(k+1)/N`.
For total duration `T` in seconds, the root begins at `kT/N` and lasts `T/N`.
Its internal boundaries are dimensionless positions in [0, 1]. A child
beginning at `a` with width `w` therefore begins at `(k+a)T/N` and lasts
`wT/N` seconds for the laws. A request for several roots repeats this process.
Entering Day Time retains acceleration, clears the previous interval work
and keeps the revision. Day Time supplies its own exact root duration.
Both modes use the same [fixed S02 plan](../@simulation/src/motion-graph/fn/MotionGraph.hpp)
and a private S03 store for each positive root.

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
3. The law receives each positive duration rounded once to binary64 seconds.
   It returns a balanced endpoint or a [failure](../@simulation/src/planet-motion/schema/MotionError.hpp)
   with the affected owner if known, local time, cause and any admissible
   shorter duration. [MotionBoundary](../@simulation/src/motion-graph/fn/MotionBoundary.cpp)
   divides the exact binary64 offset by the exact occurrence duration to
   express the requested cut in local coordinates. S03 selects the earliest
   request in the group and [splits the interval](../@engine/src/calculation-execution/fn/RefineInterval.hpp).
   It evaluates the first child before the remainder. A motion cut is a
   proposal from an immutable start. If this child also fails, a shorter
   proposal replaces that cut within the original pair of children. Each
   accepted endpoint supplies a new state for evaluating the whole remainder,
   including any contact. A cut from another node, a timed input or the end
   of the supplied interval still bounds the calculation. The epoch never
   enters floating-point subtraction.
   An unrepresentable S02 position, invalid duration or cut outside the
   open interval rejects the root.
4. [The integral](../@simulation/src/motion-graph/fn/RecordMotion.cpp)
   checks contiguity and coverage. For each owner it adds pressure and gravity
   work in J, assigned impulses and the S05 load impulse in kg·m/s in time order
   using [compensated sums](credits.md#geometry-and-numerical-methods).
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

[S03 admission](../@simulation/src/motion-graph/fn/AdmitMotionCut.cpp)
reserves one accepted step for each pending sibling. A new cut needs two
more slots. Replacing a provisional cut reuses its reserved sibling slot.
On the same immutable stage admission reads the [local stability limit](../@simulation/src/planet-motion-stage/fn/StepResolution.cpp)
for a work estimate. The current duration must fit within the remaining
number of steps at that limit. An early impact or a safety margin on the
first proposed offset cannot impose that offset on later siblings.
This conservative estimate may reject an interval that would fit if the
limit grew during expansion or rebound. A tighter limit later can still
exhaust the budget. The [production defaults](../@simulation/src/planet-motion/schema/MotionLimits.hpp)
allow 4,096 accepted parts per root. [Planet execution](../@engine/src/planet-run/fn/PlanetModel.cpp)
allows 4,095 subdivision requests, including replacements. Admission
allows 24 cuts at an unchanged start. Production leaves
`maximumSubstepSeconds` unbounded. Only numerical controls impose a finite
ceiling. A [rejected trial](planet-run.md#failed-motion-trials) earns no elapsed time.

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
Nor can halving resolve arbitrarily small work. At `bc537d63` the unmixed
200-owner binding energy had binary64 spacing 3.60288 × 10¹⁶ J. Both 1 s
and 0.5 s from rest exceeded the [gravity-work budget](motion-reference.md#first-step-and-numerical-resolution)
even for the nearest representable energy change.

[Pending cuts](../@simulation/src/motion-graph/schema/MotionCuts.hpp)
retain unsupported material trials until accepted motion covers the
corresponding attempted intervals, even when a proposed cut changes.
A spatial repair replaces the input mesh and invalidates the associated
stage, retry count and trial diagnostics. S04 is evaluated again on the
new partition. Cancellation and technical failure stop execution directly.
If the root fails, the terminal failure and the last still relevant S04
trial are reported separately. An unsuccessful predictor contributes no
elapsed time, impulse or work to the published run.
In the [two-owner control](../@simulation/test/motion-balance/MotionDomainTests.cpp)
both S03 and direct integration retain the failed S04 trial at 0.5 ns
when the shorter drift reaches the coordinate resolution of another owner.

## Isolated controls

The [standalone motion call](../@simulation/src/planet-motion/fn/AdvanceMotion.cpp)
takes one settled region, the material provider and a private revision.
For a positive duration the supplied binary64 value defines the entire
root exactly. A rounded value of `T/N` can therefore define a different
root if the original fraction has no exact binary64 representation.
The call has no graph lease, spatial repair, publication or clock to advance.
It uses the same proposal, admission, [exact split](../@simulation/src/interval-execution/fn/SplitInterval.hpp),
pending material diagnostics and work integral as S03. Each child maps to
the original root. A single-trial caller can inspect the proposed offset
even if its budget prevents subdivision. Independent analytical and
[prescribed mesh controls](motion-sphere.md#independent-observations)
choose their own reference intervals.

For example, the first root at `N = 14415511680000000` lasts 10 s.
A test ceiling of 3/10 of that root asks for cuts at 3/10, 6/10 and 9/10
of the root. Relative to the successive remaining intervals these are
3/10, 3/7 and 3/4. The laws see 3, 3, 3 and 1 s. The three rejected
proposals contribute no work. This short control measures scheduling
and replay only. It does not establish geological run cost or stability.
The [gas control](../@simulation/test/motion-reference-layers/ClockRounding.cpp)
also checks exact coverage when a binary64 tenth rounds up. At `6e6c753c`,
accumulating rounded times could exhaust ten steps after seven accepted
tenths of 2⁻¹⁰ s.

The [two-owner contact control](../@simulation/test/motion-reference-layers/BoostContact.cpp)
checks two consecutive 1 μs intervals with 722.9661813922139 kg per owner.
Keeping boundaries from failed proposals at `0a2ba801` gave 16 and 19
accepted steps. At 128 m/s common drift in X and Y, the second contact
contributed only 5.77 × 10⁻⁹ N·s in X against 1.025 N·s at rest.
Replacing superseded cuts restores the 20 and 22 accepted parts of the
isolated control at `00beb612`, with 63 and 83 rejected attempts.
On macOS arm64 the total X impulses at rest and in the moving frame were
0.3010839839215 and 0.3010839839190 N·s, within the control's
4.21 × 10⁻⁸ N·s rounding bound. This tests frame consistency on the
given trajectories. It does not validate the contact law independently.

## Historical projection before 3D relaxation

All numbers and extrapolations in this section use `980a9e2e`, before S07
relaxed the three-dimensional mesh. For the later [3D start](motion-start.md#occupied-values-after-3d-equilibrium)
see [radii, accelerations and costs](motion-startproof.md#spatial-relaxation-at-fixed-composition-and-entropy).
Run two release CPU processes on macOS arm64, each with two participants,
seed 42, four shells, amplitude 0.01, `N = 14415511680000000` and refinement
0 or 1. Time initialization and six successive Deep Time advances retaining
the previous snapshot. Use a steady clock and user plus system `getrusage`
differences. Process peaks are cumulative. S09e peaks count retained material
and index bytes for that sample.

| Volumes | Physical seconds | Substeps | Wall s | CPU s | Process peak bytes | S09e bytes | Maximum mean speed (m/s) | Maximum corner displacement (m) |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | Start | 0 | 1.769 | 1.087 | 4,308,992 | — | 0 | — |
| 200 | 0–10 | 1 | 1.694 | 0.876 | 5,603,328 | 189,664 | 1.989 | 33.389 |
| 200 | 50–60 | 1 | 2.232 | 1.259 | 6,471,680 | 214,752 | 11.368 | 353.091 |
| 800 | Start | 0 | 8.137 | 5.397 | 6,897,664 | — | 0 | — |
| 800 | 0–10 | 1 | 5.739 | 4.719 | 8,912,896 | 757,936 | 2.783 | 29.854 |
| 800 | 50–60 | 1 | 23.219 | 7.296 | 11,681,792 | 856,096 | 16.360 | 325.287 |

Both initial [volume-equivalent radii](surface-height.md) were 6,307,097.577 m.
The largest initial owner-mean accelerations were 0.198891 and 0.278264 m/s².
Mean speed uses momentum magnitude divided by mass. Corner 3 of owner 82 or
658 moved farthest in both windows, including interior corners. All twelve
samples passed without cuts or spatial repairs. Peak absolute energy
residuals were 4.45 × 10⁻⁷ and 3.49 × 10⁻⁷ of the exchange. This short run
cannot establish long-term stability or isolate the effect of composition.

Mean wall times of 2.243 and 10.680 s times `N` correspond to 1.02 and
4.88 billion Julian years. This historical cost illustration assumes fixed
resolution, load and step cost without later rejection, graphics or storage.

On 200 volumes the first 10 s split into four equal steps changed the
maximum corner displacement from 33.3894 to 33.3686 m. The greatest
position difference between matching corners was 0.074613 m. Across
owners, differences in mean velocity and pressure reached 0.00793638 m/s
and 134,422 Pa. This measures sensitivity to the timestep only.

At `N = 1441551168000000` both 100 s roots passed in seven steps each.
Maximum pressure after 200 s was 152.5431 GPa. For `N = 1` and `N = 8`,
the initial 16.3571 s limit at point 50 rejected both oversized requests.
Archive, cancellation, pause and Day Time controls passed on that inventory.

## Historical controls with the initial planet at c6c27ce5

All measurements below use the original S07/S08 at `c6c27ce5`, with
initial mixing algorithm 1, total mass 0.85 × 5.97217 × 10²⁴ kg, Fe mass
fraction 0.30 and potential temperature 2,400 K. They record the earlier
initial condition only. The S10 stage at `225d3b6f` supplied the first
200-volume comparison, `4ee89772` the reuse comparison and 800-volume
check, and `3be8556f` the mode and subdivision controls.

### Initial column check

Run `evaluateStage` directly on `initial.sample->matter`. Relative to
the S08 initialization columns, take the maximum absolute relative difference
in pressure and absolute relative change in S05 binding energy.

| Seed | Volumes | Pressure | Binding energy | Initial duration limit (s) |
| ---: | ---: | ---: | ---: | ---: |
| 42 | 200 | 3.4861 × 10⁻¹⁴ | 7.39259 × 10⁻⁹ | 16.9691 |
| 43 | 200 | 4.04121 × 10⁻¹⁴ | 7.39259 × 10⁻⁹ | 16.9604 |
| 42 | 800 | 3.54161 × 10⁻¹⁴ | 3.51195 × 10⁻⁸ | 11.2943 |

### Measurements

Release CPU checks used macOS arm64, seed 42, four shells, 200 tetrahedra,
default S08 mixing and two participants unless specified.

* Six 10 s samples at `ecb37430` each took one step, reaching revision 7
  in 8.54 s including initialization, using 7,569,408 peak resident bytes.
  The maximum corner displacement in the fifth interval was 6,883.62 m.
* In one process, round-trip v2 at steps 0, 4 and 6. The restored snapshots
  retained acceleration and cleared work. At step 4, restore with one
  participant and compute another 10 s. Normalizing the run identity gave
  identical bytes to uninterrupted step 5. See the [separate-process
  control](../@engine/test/planet-restart/verify.py).
* On the original snapshot, set `motionLimits.maximumSubstepSeconds = 3`
  and give `executeSample` one evaluation per call. Cancel after one private
  acceptance. The archive retained revision 1 at 0 s byte for byte.
  Retrying from the same store took 27 pauses and four steps of 3, 3, 3
  and 1 s to publish revision 2 at 10 s. With the archive checks, this
  took 25.65 s and 8,634,368 peak resident bytes.
* The [final boundary control](../@engine/test/planet-restart/FinalIntervalControl.hpp)
  placed the moving step-1 state at the end of Deep Time as an independent
  test input. After entering Day Time, an oversized request failed without
  changing the archive. A new 10 s request with one participant reached
  144,155,116,800,000,010 s. After normalizing clock and revision, its
  archived physical state matched the second Deep Time step byte for byte.
* For 100 s at `N = 1441551168000000`, give S03 one evaluation per call.
  Release the private stage at each pause in one comparison driver. Both
  runs took seven steps of 4.83032–16.1206 s, six cuts and no spatial repair.
  The archive, work, impulses, acceleration and balance matched byte for byte.
  Energy residual divided by exchange was −1.31318 × 10⁻⁵. Both retained
  196,832 peak S09e bytes. Time execution from the prepared snapshot
  through publication. Measure the complete process with `/usr/bin/time -l`.

| Use of the last stage | Seconds for 100 s | Peak process bytes |
| --- | ---: | ---: |
| Recompute after each pause | 12.565 | 7,962,624 |
| Retain within this attempt | 6.473 | 7,651,328 |

At point 35, the initial limit was 16.969068565787868 s. Requests
with `N = 1` and `N = 8` exceeded 4,096 steps at that rate. Both
failed on the first assessment in 0.42 and 0.50 s after initialization.

Setting `motionLimits.maximumSubstepSeconds` to 2.5 instead of 10
changed the maximum displacement over the first 10 s from 799.531 to
798.693 m, with 0.841828 m maximum position difference.

With 800 volumes and one surface refinement the initial limit at point
122 was 11.2943 s. The first 10 s passed in one step without repair,
with maximum relative error 2.13182 × 10⁻⁵ and maximum displacement
758.062 m. Initialization took 7.76 s and the sample 6.81 s. The process
used 11,911,168 peak resident bytes.

### Rejected material trials

For seed 42 on 200 volumes, the isolated 100 s control committed once.
In a separate direct integration a trial at 110.842439 s queried point 3
with 1.1883210513340912 × 10²¹ kg of Fe, 2.777573089290909 × 10²¹ kg
of Mg₂SiO₄, a volume of 6.254761551164114 × 10¹⁷ m³ and internal energy
3.0499630805429234 × 10²⁸ J. S04 found no state within its 170 GPa
domain. This records a failed trial. It establishes neither a measured
pressure above the limit nor the exact instant at which a physical solution
would reach it. Different subdivisions visit different trial states.

In the `e1a9bf02` PlanetModel run the second 100 s root exhausted its
subdivision budget near 110.74255120998644 s. The last trial of
2.14657 × 10⁻¹⁶ s failed the pressure-work check. The terminal message
also retained point 3's earlier S04 failure at 6.25474018011688576 × 10¹⁷ m³
and 3.049950689074402 × 10²⁸ J. After rejection the complete v2 archive
still matched revision 2 at exactly 100 s byte for byte.
