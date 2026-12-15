# Time resolution of the moving planet

**N is the only time division chosen at the start of Deep Time.** Its [main boundaries](intervals.md#deep-time-and-day-time) are k/N.
From k/N to (k + 1)/N, S03 subdivides a dimensionless [0, 1] exactly. A successful +5 visits every intervening root.
For a child [a, b], [the physical context](../@simulation/src/sample-time/fn/PhysicalInterval.cpp) gives start (k + a)T/N and duration
h = (b − a)T/N, where T = 144,155,116,800,000,000 s. The trial receives h rounded once to binary64 seconds.
The durations in the Deep Time controls below follow from N and these internal fractions. The evolving forces, geometry and accuracy
requirements determine any need for finer resolution. Day Time supplies its root duration to this same mapping and calculation.

## Four ways to advance

All four must advance the [same inviscid mixture](motion-law.md#what-the-approximation-covers) with shared moving vertices, gravity and possible
frictionless contact. Require identical input ordering, repeatable arithmetic and
[independent balances](motion-precision.md#decisions-before-publication).

| Method | Validity, stability and events at risk | Energy and momenta | Reproducibility and cost |
| --- | --- | --- | --- |
| [Explicit midpoint load and mean velocity](motion-law.md#one-private-substep) | Smooth motion with a resolved acoustic period and deformation. Check the swept path for contact. A large step can hide a turn. | Pair internal work with the pressure impulse. Check gravity work against binding, angular impulse about the force geometry, contact and combined balances. | Ordered steps and deterministic force solves already exercised in [replay](motion-replay.md). Moving matter generally requires two more solves per trial after its start. Retries repeat work. |
| Implicit midpoint | A linear oscillator remains bounded at any positive h. Its phase can miss a reversal or the first impact. A converged endpoint alone gives no path enclosure. | A quadratic oscillator conserves energy. The moving mixture still needs a compatible internal and gravity work integral and paired forces with the same arms for torque. | Requires reproducible nonlinear solves, stopping rules and branch choice. Each residual evaluation couples pressure, gravity and active constraints. No measured iteration count. |
| Quasistatic viscous flow | Requires a physical stress balance with negligible inertia and resolved changes of forcing. A stationary solve removes acoustic motion and impact dynamics. | Dropping acceleration removes the momentum evolution. Would need bounds on discarded kinetic energy and impulses, with measured stresses and their heating. | A reproducible constrained solve for velocity and pressure plus heat transport. No such physical closure in this system. |
| Different step sizes in different regions | Local refinement can benefit linear waves with sparse coupling and a small fast region. Stability still depends on the coupled spectrum. A held boundary can miss an incoming pulse and its return. | A conserved discrete wave energy leaves interface work, both momenta and changing gravitational binding to prove for this system. | Requires a fixed ordering for exchanges and corrections. Savings depend on the fast fraction, the cost of the coupled field and synchronization. |

[Hernandez and Bertschinger, equations 37–40](credits.md#time-integration) give a direct phase check. For one mode with angular frequency ω in rad/s
let z = hω. In coordinates (ωx, v) the implicit midpoint matrix rotates by an angle of magnitude 2 atan(z/2), since its cosine and sine are (1 −
z²/4)/(1 + z²/4) and z/(1 + z²/4). Their squared sum is one. After one real period z = 2π, a particle starting at maximum displacement returns there.
One implicit step gives −0.8160 times that displacement at exactly the same energy. This is a counterexample to using stability and energy alone to
choose h. It assigns no frequency to the planet.

[Heister, Kronbichler and Bangerth, §3, equation 1](credits.md#time-integration) solve stationary incompressible Stokes flow with viscous stress and
evolving temperature for mantle convection. At length L (m), density ρ (kg/m³), speed U (m/s) and forcing time τ (s), inertial terms scale as ρU/τ and
ρU²/L, viscous resistance as ηU/L² (N/m³), with dynamic viscosity η in Pa·s. Both ρL²/(ητ) and ρUL/η would have to be small for this reduction, and an
initial transient would still need accounting. S10 has no viscous stress. Setting velocity to zero at initialization places no restriction on the
first acceleration.

[Diaz and Grote, Algorithm 3.1 and Proposition 3.4](credits.md#time-integration) split an unforced linear wave equation with a symmetric stiffness
matrix and cheap mass scaling. For the effective matrix Aₚ of their local updates, the energy test concerns Aₚ and I − h²Aₚ/4, both of which must be
positive semidefinite. Aₚ depends on h. Here even a single moving vertex changes the geometry of all incident volumes. The
[consistent inertia solve](motion-law.md#pressure-and-body-forces) couples their loads across the connected mesh.
[Newtonian gravity](motion-gravity.md) couples disjoint bodies as well. Freezing the coarse loads would need a separate error and exchange bound for
these dependencies.

## One duration

Retain the explicit method with [S03 subdivision](motion-run.md#boundaries-and-units) for the verified short intervals. The
[matched runs](motion-time-reference.md#trajectory-and-balances) measure sensitivity to N and a reversal at a shared vertex. No alternative above
justifies skipping unresolved motion or adding damping. [AdvanceMotionStage](../@simulation/src/planet-motion-stage/fn/AdvanceMotionStage.cpp)
receives the settled stage, revision, positive seconds, material provider, cancellation and fixed limits. The caller supplies matter with all
effective changes settled and cuts at any new timed input. A success carries the checked endpoint, owner work and impulses, balance and local error. A
failure reports its reason, owner when known and local offset. Retry from the same start only if a shorter duration is proposed. A rejected trial earns no
time, impulse or work. Contact owns the path, support and paired reaction. S03 owns cuts, retries, accumulation and publication. A repair
invalidates the starting stage. Keep spatial repair, inadequate representation, material validity and technical failure distinct under the
[one-attempt contract](architecture.md#required-interface-for-one-attempt).

For each tetrahedron define H = √(Σᵢ |∇Nᵢ|²) in m⁻¹, c the [S04 speed](motion-state.md#acoustic-restriction) in m/s and Dᵥ, Dₐ the largest pairwise
corner differences of velocity and acceleration in m/s and m/s². [StepResolution](../@simulation/src/planet-motion-stage/fn/StepResolution.cpp)
requires

    h ≤ 1 / max(3 c H, 10 Dᵥ H, √(5 Dₐ H)).

Take the minimum across owners. A zero rate contributes no restriction. [Production](../@simulation/src/planet-motion/schema/MotionLimits.hpp) sets no
additional cap in seconds. The velocity and acceleration terms each allow 0.1/H of relative displacement for the estimated motion. For the acoustic
part at fixed geometry the linearized compression energy is m c² (Σᵢ ∇Nᵢ · dᵢ)²/2 for displacements dᵢ in m.
Assume uniform density within each tetrahedron of mass m. Densities can differ between tetrahedra.
The [element mass matrix](motion-law.md#material-coordinates-and-inertia) then has diagonal m/10, off-diagonal m/20 and minimum eigenvalue m/20.
Summing the element bounds gives ω² ≤ 20 max(c H)².
The explicit drift, kick and drift for one oscillator have determinant 1 and trace 2 − (hω)². The acoustic restriction keeps hω ≤ √20/3 below 2. This
derives a sufficient linear step restriction at fixed coefficients. It gives neither the actual fastest mode nor a stability proof for changing steps,
prestress, gravity, contact or phase transitions.

Check the limit again at the predictor and endpoint. Apply [local error and geometry checks](motion-law.md#duration-and-error) to the actual motion,
including the acceleration impulse, the change in acceleration along the step and the pressure work. A 0.001 limit on the local indicators cannot
bound the accumulated error over many roots. Resolve the [swept support](motion-law.md#events-and-rejection) during the trial. A hit can require an
earlier boundary even when both endpoint gaps are positive. Use the same constrained velocities in displacement and work. Include the impulse at
impact once. Check the drift, instantaneous exchange and composition separately, then the whole root. The endpoint-mean work identity follows
[Dobrev, Kolev and Rieben, §7.1](credits.md#planetary-motion). Their predictor uses a different half-step velocity. Their identity covers pressure
work and kinetic energy. The [binding-energy check](motion-balance.md#energy-and-work) and the pressure and
[turn checks](motion-work.md#turning-points-and-quadrature) remain independent here.

## When can the system stay still?

With zero velocity at **every** corner, zero assembled acceleration there, no unresolved impact and unchanged loads and constraints, a constant state
solves the autonomous equations. Continuing it would also require a determinate physical continuation, invariant material state and no incoming
influence throughout the interval. These are sufficient conditions in exact arithmetic. A small computed residual, a few stationary samples or an
equilibrium of spherical averages cannot certify them. No production shortcut relies on this argument.

For a smooth path let A (m/s²) bound the error in coupled acceleration throughout h. With the same initial conditions, velocity error is at most Ah
and position error Ah²/2. For a held position also include |v₀|h in displacement and |v₀| in velocity. Constant missed acceleration a over n steps of
length h gives errors |a|nh and |a|(nh)²/2. Opposing later contributions can hide an earlier excursion.

For two separated supports with minimum gap g > 0 m, initial relative speed bounded by U and relative acceleration bounded by B throughout the
approach, no pair can close more than Ut + Bt²/2. The first hit cannot precede 2g/(U + √(U² + 2Bg)) s, with no closure if U
and B both remain zero. For deformable material the bounds must cover every possible pair of approaching points. Touching supports can respond
immediately. A gap delays contact only. A change to a gravitational source can already affect the next common force evaluation. No bound on a future B
follows from the current Dₐ alone.

### What a longer step would have to prove

The missing quantity is a bound on the **evolving** force error. The smallest check for a proposed smooth path starts with one fixed mesh and
isentropic branch. Choose a neighbourhood of that path within which material, connectivity and support conditions remain valid. Enclose the maximum
corner acceleration error A there, including pressures and the common gravity field. If Ah²/2 is smaller than the neighbourhood radius, a true
solution starting on that path cannot leave through its position boundary. Require the velocity, pressure and timing uncertainties to fit as well. For
two approaching surfaces include both position errors in the clearance check. Split before the first loss of a bound. Resolve an immediate interaction
jointly.

For example, let F and U bound the force and speed magnitudes at a corner and D and E bound their absolute errors in N and m/s over this
neighbourhood. Expanding the power difference bounds the missed work by h(FE + UD + DE) J and impulse by hD N·s. For angular impulse replace speed and
its error by lever arm and position error. Sum bounds over the affected corners and check each sign interval first. Validate these enclosures by
subdivision on the same fields. No such bound follows from S10's sampled forces. A dissipative alternative would need independent evidence for
relaxation rates and heat production.

## Checks at matched physical times

Use seed 42, [four shells and 200 volumes](planet-reference.md), mixing amplitudes 0, 0.005 and 0.01. The [reference](motion-reference.md) and
[replay](motion-replay.md) use the [S10i](https://github.com/marek-hanzal/derivean/issues/525) macOS arm64 release at `324a1a14`. Through `00beb612`
the only C++ change was a comment in `MotionLimits.hpp`. The [default N](../@engine/src/planet-run/schema/Configuration.hpp) serves short checks.
The standalone reference caps trials to study halving.

For the first drift use the [existing refinement targets](motion-reference.md#first-step-and-numerical-resolution). Against two half steps allow 0.001
at 1 s or 0.01 at 10 s times the respective finer maximum corner displacement, owner mean speed and absolute pressure **change**. Add 10⁻⁸ m, 10⁻¹⁰
m/s and 0.1 Pa for resolution. Check the [local perturbation](motion-reference.md#independent-initial-load) separately against the independent
prediction, gravity quadrature error, drift and refinement. For an interior reversal compare the same component, owner and direction before and after
the turn, the sign order and the brackets in seconds. A velocity error bounded by δv gives a timing error ≤ δv/b if both zeros lie in the
same bracket and the reference acceleration has fixed sign and magnitude ≥ b > 0 there. Without that bound report the sampling interval and any discrepancy. The first-drift
targets give no general error guarantee at a later root.

At mixing 0.01, comparing a 1 s trial with two half steps gave differences of 1.030 × 10⁻⁶ m, 1.646 × 10⁻⁶ m/s and 1.347 Pa. At 10 s the
[three differences](motion-time-reference.md#trajectory-and-balances) reached 0.305%, 0.503% and 0.510%. Neither comparison needed retries. The single
10 s step took 0.757 s CPU and 2.196 s wall. Two halves took 1.546 s CPU and 4.835 s wall. The full reference including independent solves and other seeds
took 117.27 s wall, 85.78 s CPU and 12,025,856 B peak resident memory.

### A limit from the first displacement

From rest without contact reactions the predictor preserves the starting geometry. One step gives v = h a₀ and x − x₀ = h² a₀/2. In two half steps the
second predictor is at x₀ + h² a₀/4. On a smooth isentropic branch let J be the derivative of acceleration with respect to the joint positions, in
s⁻². To first order in displacement the second load changes acceleration by h² J a₀/4. Subtracting the single step from the two half steps gives

    δv ≈ h³ J a₀/8,    δx ≈ h⁴ J a₀/32,    δp_linear ≈ −ρ c² div δx.

The pressure indicator uses fixed mass and [Benjelloun, Table 1 and equation 27](credits.md#equilibrium-of-condensed-mixtures). The work quadrature
and nonlinear volume terms can also contribute at order h⁴. Phase changes and changing support can invalidate the expansion. For mixing 0.01,
multiplying h by ten increased the observed velocity, position and pressure differences by factors 1,000, 10,000 and 9,998. The maximum pressure
difference was at owner 38 in both cases. Scaling its 10 s discrepancy as h⁴ and the maximum pressure change as h² would reach 1% at about 14 s. This
is a local estimate. The [measured 15.788 s trial](motion-replay.md#3d-s07-initialization) at an earlier revision had an 83,698 Pa split difference
against the 65,932 Pa trial limit. The current method rechecks the
[pressure increment](motion-reference.md#estimating-the-pressure-increment-before-acceptance) on every eligible drift.

At (−2,496,000, 1,872,000, 2,340,000) m follow the original owner 100, whose mass is 3.54676 × 10²² kg. At zero mixing its centroid speed from rest
reached 7.667 × 10⁻⁷ m/s and displacement 3.833 × 10⁻⁶ m in 10 s. Two 5 s steps gave 7.669 × 10⁻⁷ m/s and 3.834 × 10⁻⁶ m. The implied acceleration
is below the change of 2.024 × 10⁻⁵ m/s² under independent gravity quadrature refinement. It precludes treating the discrete state as
stationary but supplies no evidence for a real planetary instability. At 0.005 the centroid moved 0.111967 m relative to the control against combined
uncertainty 0.002969 m. At 0.01 the difference was 0.223937 m against 0.003151 m.

To test holding the initial force, read the [committed owner](planet-control.md#motion-at-a-site) at 0, 10 and 20 s under default mixing, with one
accepted drift per root. Use the centroid, separately from the fixed point. From rest, one uncut midpoint prediction over 20 s would double the first
velocity and quadruple the displacement and both work terms. Comparing those vectors and signed works with the actual two steps gives

| Owner 100 | Held load at 20 s | Two 10 s steps | Absolute difference |
| --- | ---: | ---: | ---: |
| Centroid speed (m/s) | 0.0895761 | 0.0885826 | 0.0011510 (vector) |
| Centroid travel (m) | 0.895761 | 0.890789 | 0.0057550 (vector) |
| Pressure work (J) | −8.12511 × 10²³ | −8.10934 × 10²³ | 1.578 × 10²¹ |
| Gravity work (J) | −1.27347 × 10²³ | −1.26064 × 10²³ | 1.282 × 10²¹ |

The velocity difference is 1.30% of the two-step speed. The held load is an analytical comparison outside the accepted trajectory. The work
differences measure the effect of changing the path, independently of any conservation residual.

Shortening has limits. In the unmixed run from rest the [minimum binding residual](motion-reference.md#first-step-and-numerical-resolution) at 1 s was
1.236 × 10¹⁶ J against 1.877 × 10¹⁵ J allowed. Both 1 s and 0.5 s trials failed. A finer calculation there needs a more precise binding difference at
the same work budget.

### A time scale for deformation

For one isolated [regular liquid tetrahedron](motion-reference.md#estimating-the-pressure-increment-before-acceptance), balance 3pV₀ = −Ω₀ at
Cartesian half-width ℓ₀ ≈ 6,180,784 m. A uniform dilation λ at **fixed** mass m has inertia m⟨r²⟩ = 3mℓ₀²/5 by
[Powell and Abel, equation 3.3](credits.md#geometry-and-numerical-methods). The generalized force is 3p(λ)V₀λ² + Ω₀/λ² since binding scales as 1/λ. At
λ = 1, dp/dλ = −3ρc². The force derivative is (12p − 9ρc²)V₀. Thus

    ω² = (15 c² − 20 p/ρ)/ℓ₀².

At [c ≈ 5,528 m/s](motion-layers.md#shifted-s04-faces), [ρ ≈ 4,338 kg/m³ and p ≈ 27.246 GPa](motion-work.md#reproduction-on-a-liquid-element) a small
displacement from rest gives a first turn near π/ω ≈ 1,064 s and a period near 2,129 s. The
[two-body control](motion-time-reference.md#weak-attraction) perturbs the initial mass at constant density and adds tides. Use its refinement to
measure the actual turn times. The small-amplitude calculation sets a time scale only. Agreement in centroid motion alone would miss the effect of N
on the relative corner position.

### Interior events and accumulation

The [layer sweep](../@simulation/test/motion-reference-layers/LayerDynamics.cpp) starts with a 0.5 m gap closing at 4 m/s. Both ends of a prescribed
0.375 s sweep are disjoint. The first hit is at 0.125 s and Z = 0.5 m. Allowing 512 binary64 epsilons in fraction and height gives 4.27 × 10⁻¹⁴ s and
1.14 × 10⁻¹³ m rounded up. The [deforming gas control](motion-layers.md#measuring-a-deformed-gap) checks impact and subsequent separation on a
different physical system.

In [replay](motion-replay.md#3d-s07-initialization) each of six 10 s roots took one step without retry. A fresh process resumed at 50 s and matched
the 60 s fields. The clock transition used the same moving fields in both modes. Six 100 s roots required 9, 9, 10, 10, 11 and 11 accepted steps
lasting 2.65128–15.79029 s. A +5 followed by +1 matched the six single advances bitwise.
[Signed and absolute energy residuals](motion-precision.md#evidence-by-consequence) were −9.257 × 10¹⁹ and 3.491 × 10²⁰ J. Each root passed its own
limit. The replay driver took 286.58 s wall, 196.09 s CPU and 19,038,208 B peak resident memory. The two 600 s histories took 236.59 s combined wall
time including startup and checks.

### Two ways to request the same boundaries

The [MCP records](https://github.com/marek-hanzal/derivean/issues/512#issuecomment-7722237706) use the same `00beb612` macOS arm64 game.
Run the [observer](motion-observation.md) with seed 42, refinement 0, mixing 0.01 and no later inputs. Compare `single` (six +1 commands)
to `jump` (+5 then +1) in separate processes. Pair `game_get_planet_diagnostics` with `game_query` at (−2,496,000, 1,872,000, 2,340,000) m.
Read [local velocity](planet-control.md#motion-at-a-site) at these fixed coordinates in owner 100. The table rounds the values after comparison.

| N | k | Elapsed (s) | Observed on | X (m/s) | Z (m/s) | Pressure (Pa) |
| ---: | ---: | ---: | --- | ---: | ---: | ---: |
| 1,441,551,168,000,000 | 3 | 300 | Single | +0.19075078 | +0.05705798 | 76,573,841,818 |
| 1,441,551,168,000,000 | 4 | 400 | Single | +0.19119180 | −0.06033910 | 76,515,508,632 |
| 1,441,551,168,000,000 | 5 | 500 | Both | +0.00202833 | −0.20827719 | 76,504,221,174 |
| 1,441,551,168,000,000 | 6 | 600 | Both | −0.11936078 | −0.24231053 | 76,541,952,402 |
| 14,415,511,680,000,000 | 5 | 50 | Both, twice | +0.05293963 | +0.17865219 | 76,649,989,358 |
| 14,415,511,680,000,000 | 6 | 60 | Both, twice | +0.06573830 | +0.20442523 | 76,648,168,147 |

At k = 0, 5 and 6 each pair matched exactly in query output, instantaneous diagnostics, latest interval and physical archive digest.
After +5 the cursor reported `revisionsSkipped`. Only 4/N to 5/N was retained. The single-step reads bracket a Z sign change in 300–400 s.
Both routes show its negative continuation and the X sign change in 500–600 s. Neither determines a crossing time within a root.
The observer also restored 4/N in the 100 s case and 5/N in the 10 s cases. The restored boundary had no interval work.
Further advances reproduced site readings and physical archives. Temporary memory use could differ.

For the first 500 s, five +1 commands took 43.951 s wall combined and +5 took 44.203 s.
With the next +1 the totals were 54.497 and 54.827 s, or 0.0908 and 0.0914 wall seconds per physical second.
These timings include polling and the reconnect during +5. They exclude initialization, diagnostic pairs and saves.
Game peaks including startup were 17,530,880 and 18,087,936 B respectively. One pair cannot establish a speed advantage.

The [separate Day Time control](motion-time-reference.md#day-time) checks the same reversal and continuation at this site.
Its copied initial condition supplies no evidence about the intervening planetary history.

## Why fewer boundaries still require short trials

For one requested root let L bound the physical duration of every admissible trial **on that trajectory**, including the rounding from exact widths to
seconds. Each accepted width is at most NL/T, so covering [0, 1] requires at least ceil(T/(NL)) trials. L depends on the mesh, material, motion and
accuracy requirements. Where L stays bounded, work still grows at least linearly with the requested physical span. Over the whole run the count is at
least N, and at least fT/L if this bound holds over a fraction f of the physical history. The first state alone gives no future value for f.

At `00beb612` the [admission check](motion-run.md#resolution-and-rejection) rejects the first request if T/N rounded to binary64 exceeds 4,096 times
the **opening** limit L₀. At mixing 0.01 on this mesh, owner 23 has c = 11,177.30445 m/s, H = 1.79449374 × 10⁻⁶ m⁻¹ and Dᵥ = 0. The acoustic term
sets L₀ = 16.618802125128493 s. Thus the first budget comparison alone allows up to 68,070.6135045263 s, requiring N ≥ 2,117,729,066,603 on this
start. Passing it guarantees neither a completed first root nor any later boundary.

### First boundary on the mixed planet

The [production MCP comparison](https://github.com/marek-hanzal/derivean/issues/528#issuecomment-7722012119) started two runs with identical
instantaneous diagnostics and owner 100 readings.

- N = 1,000,000 requires 144,155,116,800 s (4,568 years) for k = 1. Admission failed on the 4,096-step work budget. Time, k and revision stayed at
  0 s, 0 and 1, with no new interval. At that budget a successful method would need 35,194,120.3125 s per accepted trial on average, over two million
  times L₀. Even if all other work were free, 4,096 drifts of length at most L₀ could cover at most 4.723 × 10⁻⁷ of this root. This is a conditional
  capacity, independent of how long the opening restriction persists.
- N = 1,441,551,168,000,000 requires 100 s for k = 1. The same calculation reached revision 2 once, with nine accepted and eight rejected trials. Both
  requests represented k/N exactly.

A separate macOS arm64 release check with the same production sources used the [recording controller](../@engine/test/planet-run/RecordedModel.hpp)
with four workers. Start seed 42, zero surface refinements, mixing 0.01 and N = 1,000,000. At boundary 0 save
[planet fields](../@engine/test/planet-restart/PlanetEvidence.cpp) and [the motion report](../@engine/test/motion-replay/Replay.cpp) with
`FieldEvidence`. Request +1, wait for failure and repeat the comparison. The same snapshot remained the sole publication. All 110,257 compared bytes
matched. No work or elapsed time was recorded. Start took 2.959 s wall and 6.722 s CPU. The rejection took 0.331 s wall and 0.332 s CPU. Peak resident
memory for the process including the following stiffness check was 8,044,544 B.

A fresh [stage](../@simulation/src/planet-motion-stage/fn/EvaluateStage.cpp) on those retained fields reproduced the
[range of acoustic limits](motion-time-reference.md#admission-and-work). Every element would exceed its limit in a single 100 s trial. To check the
scale independently of the factor 3, displace one assembled vertex j in direction X. The quotient of compression stiffness and inertia is

    Σ m c² (∂ₓNⱼ)² / Σ (m/10) ≤ ω_max²,

summing over incident elements. This follows by expanding the displacement in the frozen compression modes, with positive mass weights. The largest
such quotient over all vertices and axes was at zero-based vertex 5 along X, with numerator 3.62486 × 10¹⁸ kg/s² and denominator 7.14440 × 10²¹ kg.
Thus ω_max ≥ 0.0225248 rad/s. Even this lower bound gives hω_max > 2.252 at 100 s, beyond the explicit stability boundary for that subsystem. This
test establishes neither excitation nor the spectrum of the full evolving planet.

### Cost of the full span

For the whole run charge initialization once, publication and root checks N times, then sum gravity, local mechanics, contact, scheduling and
synchronization over all attempts, including rejections, without double counting. The measured active fraction is 1 on this mesh.
A smaller future fraction could reduce local work. Shared solves and exchanges need separate measurement.

At a hypothetical 1 µs per root even with free physics, N = T/(10 s) and T/(100 s) would take 456.8 and 45.68 Julian years respectively. The second
still averaged ten accepted drifts per root in the 600 s replay. Repeating that mean would require 14,415,511,680,000,000 drifts, the same count as
one drift per root for the first N. The [profile and cost scenarios](motion-time-reference.md#limit-of-the-cost-estimate) include retries and the cost
of coupled forces. The later workload, active fraction, stability and cost of additional V5 laws remain unmeasured. No practical N for geological
generation has been demonstrated.

### A first test of longer integration

On the same mixed start use N = 1,441,551,168,000,000. Try to [bound one coupled path](#what-a-longer-step-would-have-to-prove)
over [0, 1/5] of the first root. This gives 20 s, beyond L₀, with a known [held-load comparison](#a-limit-from-the-first-displacement).
Require the bounds before advancing. Check the path at each matching boundary of the independent 20N run.
At local fraction 1/10 the [first-drift criteria](motion-reference.md#first-step-and-numerical-resolution) give about 0.03377 m,
0.003274 m/s and 26,395 Pa against that finer path. At local fraction 1/5 check the enclosures including reference uncertainty,
constituents, work before cancellation and [all balances](motion-precision.md#decisions-before-publication).
Continue to 1/N and check the [shared vertex reversal and neighbour pressures](motion-time-reference.md#an-interior-reversal).
A missed event, a failed bound or unresolved reference uncertainty rules out that extension. Compare total force evaluations,
wall and CPU time and peak memory with direct integration, including the cost of the proof.

Even success here would only validate this short test. For N = 1,000,000 the first decisive result is complete coverage of [0, 1]
within the work budget, publication at 1/N and repeatable continuation. Count all internal work, including any nested solves.
