# Motion on the occupied tetrahedra

[AdvanceMotion](../@simulation/src/planet-motion/fn/AdvanceMotion.cpp) advances isolated matter and its Newtonian field in the inertial planet XYZ frame.
The unknowns are the three components of velocity at each moving vertex and one internal energy per tetrahedron. Only S01 matter continues to the next
interval. Everything else, including the connectivity, is recoverable from that state. No shell, radius, seed, reference density or S06 acceleration enters
the law.

## What the approximation covers

The pressure part of the inviscid compressible equations uses one temperature, pressure and common motion for the components of each element. The intended
use is a smooth, short acoustic or gravity response in a hot mixture on scales resolved by several tetrahedra. In the planet measurements below, lengths are
of order 10⁶ m and durations of order tens of seconds. Local phase equilibrium and common velocity assume thermal and momentum exchange within an element is
fast on that time scale. The test does not measure those relaxation times.

In a melt this neglects slip and viscous diffusion. In a partially molten or solid element only the volumetric response survives. A shear stress comparable
with the pressure perturbation, separation within the mixture or a diffusion length comparable with the resolved wavelength invalidates that approximation.
There is no elastic shear, fracture, artificial viscosity or shock heating. The results cannot establish crustal support, metal segregation rates, or
validity over geological times. The independent [gas check](motion-sphere.md) tests the dynamics separately from S04 material evidence.

## Material coordinates and inertia

[MotionVelocities](../@simulation/src/planet-motion-field/fn/MotionVelocities.cpp) reads velocity as momentum density divided by density. For constant
density ρ in kg/m³, affine momentum density gives exactly a linear velocity in m/s. Use barycentric functions Nᵢ with ΣNᵢ = 1. At a fixed material
coordinate, x = ΣNᵢ xᵢ and v = ΣNᵢ vᵢ. The volume V in m³ is the absolute edge determinant divided by six. ∇Nᵢ is the inward vector of the opposite face
divided by 6V when its magnitude is twice the triangle area. See [Shewchuk §2.4 and Powell and Abel equations 3.2–3.3](credits.md#planetary-motion).

[ConnectMotion](../@simulation/src/planet-motion-mesh/fn/ConnectMotion.cpp) joins three coincident vertices only across a whole common triangle with
matching velocity traces. The coordinate comparison is exact. Each velocity component allows the sum of the owners' recovery errors. For an owner this is ε
(4 max |vᵢ| + 32 max |vᵢ − v₀| D³/(6V)), with D the box diagonal in m and ε = 2⁻⁵². The first term covers rounding of bulk momentum and division by mass.
The second budgets two edge differences, cross products, normalization, dot products and centering with the inverse determinant sensitivity of the affine
map. Each edge is bounded by D and the face cross product by D². This is a conditioning estimate for representable tetrahedra. It cannot resolve a
discontinuity smaller than the recovery error. Testing axes independently keeps common motion in X out of the resolution in Z. The first owner in storage
order supplies the common trace.

Each conforming vertex has one velocity, including its tangential components. Disconnected bodies keep separate vertices even in one index cell. Common
faces with distinct velocities use the [contact law](motion-contact.md). Mesh refinement must split the full set of tetrahedra incident on a bisected edge.
A vertex inserted there subsequently moves with its own mass and forces.

For constant density and mass m in kg, integrate NᵢNⱼ against mass. By the tetrahedral moment formula the result is m(1 + δᵢⱼ)/20. The same consistent
matrix M gives kinetic energy vᵀ M v / 2 and angular momentum Σ Mᵢⱼ xᵢ × vⱼ about the origin. Replacing it by the diagonal of row sums changes both
quantities under rotation. [StoreMotion](../@simulation/src/planet-motion-field/fn/StoreMotion.cpp) writes the integral and derivatives of momentum density
into S01. At each corner the new density of momentum is the original local mass density times V₀/V₁ times its new velocity. The affine slopes of advected
extensive densities transform by the inverse transpose deformation and V₀/V₁. Element totals retain component identity and kilograms. The pressure work
changes the energy integral.

The force-free transfer reads and writes the actual fields at fixed time, geometry and revision. A ratio of two affine fields can be nonlinear. Corner
samples suffice to write that same momentum density back at fixed geometry when all four densities are positive. The [production material
provider](motion-state.md) rejects spatial gradients of composition or internal energy because one S04 recovery cannot certify such an element. A massless
corner cannot supply a velocity. These limits prevent silently replacing an unsupported profile by its average. See [the layer checks](motion-layers.md).

## Pressure and body forces

Use the moving weak momentum and internal work pair of [Dobrev, Kolev and Rieben, equations 3.6–3.17 and §§4.6–5.2](credits.md#planetary-motion) with
continuous linear velocity and constant element pressure. Integrating a vertex shape over its triangular face gives A/3 in m². On each face of element e,
the outward unit normal is n. Use the same trace p̂ = (pₑ + p_neighbor)/2 in Pa on both sides and p̂ = 0 on a free surface. Add (pₑ − p̂) A n / 3 in N at
each of its three vertices. The sum over one element is −Σ p̂ A n because Σ A n = 0. The two tractions on an interior face are opposite and do equal and
opposite work at each shared vertex. In the assembled system they cancel exactly in real arithmetic. The same system therefore follows from the volume load
pₑ V ∇Nᵢ = pₑ ∂V/∂xᵢ. This identity fixes the sign and the pressure used for local internal work. The common pressure is a decomposition of a continuous
finite element load. Its arithmetic mean has no role as a shock or slip model.

The second load is the S05 integral ∫ ρ Nᵢ g dV in N at each vertex. The sum gives the force on the material volume, and taking moments with xᵢ gives its
torque. [MotionForces](../@simulation/src/planet-motion-force/fn/MotionForces.cpp) solves M a = F for each of the two assembled loads, using the same mesh
and masses. Buoyancy is already present through the mass and pressure field. The reported contributions to acceleration in m/s² are the owner means Σ aᵢ/4
after this solve. Multiplying each by m gives the corresponding rate of change of owner momentum. A raw S05 volume force divided by m generally differs from
that projected acceleration. At a shared vertex the difference between the element's mass times acceleration and its own applied load is the constraint
reaction. Those reactions sum to zero at that vertex and have zero net power and torque. Independent element translation would violate compatibility.
Sharing the full velocity can also make this low-order mesh too stiff near incompressibility and sensitive to internal diagonals.

[SolveInertia](../@simulation/src/planet-motion-force/fn/SolveInertia.cpp) uses the diagonal D of mass row sums only as a preconditioner. Each element
contributes m/4 per vertex to D. The normalized element eigenvalues are 1/5 and 1, so assembly preserves the bounds on the Rayleigh quotient. Starting from
a = δ = 0, iterate

    r = (√5 − 1)/(√5 + 1)
    δ ← r² δ + (1 + r)² D⁻¹ (F − M a)
    a ← a + δ

For a mode λ of D⁻¹M the error recurrence has characteristic roots with product r² and sum 1 + r² − (1+r)²λ in [−2r, 2r]. The normalized sine recurrence
|sin((k+1)θ)/sin θ| ≤ k+1, including its endpoint limit, bounds the error factor by (1+k(1+r)) rᵏ. After 48 iterations this is below 6 × 10⁻¹⁹. Each
assembled row must still pass a residual check of 512ε times its absolute load and neighbor acceleration contributions. This reserves rounding room for the
48 matrix applications and cancellation during assembly. A failure rejects the trial. The polynomial uses no reduction over unrelated components.

## One private substep

[TrialMotion](../@simulation/src/planet-motion-step/fn/TrialMotion.cpp) uses an explicit midpoint force and a compatible velocity average for work. The
endpoint velocity average follows [Dobrev et al. §7.1](credits.md#planetary-motion). The following stage positions and predictor specify the variant used
here. For duration h in s, before any impact at the endpoint, compute

    x* = x₀ + h v₀ / 2
    U* = U₀ − p₀ (V* − V₀)
    a* = M⁻¹ (Fₚ* + Fg*)
    v₁ = v₀ + h a*
    v̄ = (v₀ + v₁)/2
    x₁ = x₀ + h v̄
    Wₚ = −h Σ p* V* ∇Nᵢ* · (v̄ᵢ − v̄₀)
    Wg = h Σ Fgᵢ* · v̄ᵢ
    U₁ = U₀ + Wₚ

In the work sums the index zero on the average velocity denotes the first vertex. Subtracting a common velocity uses Σ∇Nᵢ = 0. Pure translation does no
pressure work. Compression gives positive Wₚ in J. The local volume increment in Wₚ is the first variation of the determinant at x* applied to the actual
displacement. It differs from V₁ − V₀ by order h³ for smooth motion. The end volume always comes from the actual four corners. S04 and
[S05](motion-gravity.md) are evaluated for the start, predicted middle and end. If the predictor leaves all positions identical, its thermodynamic and
gravity inputs are unchanged. S03 can retain an evaluated stage for exactly the same immutable input.

With constant M, the kinetic increment is h v̄ᵀ M a*. It equals Σ(Wg − Wₚ) up to solve and storage errors. By symmetry of M the angular increment is the
moment of the impulse about x₀ + h v₀/2, exactly the force geometry. Pressure is invariant under rigid rotations. For self-gravity the same displacement
transports ρ dV, so the first variation of binding energy is −Σ Fgᵢ · δxᵢ. The factor ½ in the pair energy cancels the two appearances of a moving mass. See
[Mullen, Hanawa and Gammie, equations 1–11 and 57–59](credits.md#isolated-gravitational-field). Their fixed-grid flux identity motivates the common mass
displacement. Here the remainder ΣWg + ΔΦ is measured directly against the two S05 energies. No numerical damping or heat correction is applied. Drift in
total energy, including loss through field storage, stays in the [balance residual](motion-balance.md).

### Duration and error

Let H = (Σ |∇Nᵢ|²)¹ᐟ² in m⁻¹ and c the material provider's sound speed in m/s. For the acoustic part linearized at fixed shape, displacement d gives
compression energy m c² (Σ ∇Nᵢ·dᵢ)²/2. Cauchy–Schwarz and M ≥ m I/20 bound the acoustic frequency by √20 c H. A linear oscillator in the drift, kick, drift
scheme has stability boundary hω = 2. Selecting h c H ≤ 1/3 gives hω ≤ 1.491 for this part. This estimate does not bound geometric pressure stiffness, phase
transitions or self-gravity. Additional limits and independent energy checks remain necessary.

[StepResolution](../@simulation/src/planet-motion-stage/fn/StepResolution.cpp) also requires h H max |vᵢ−vⱼ| ≤ 0.1 and h² H max |aᵢ−aⱼ| ≤ 0.2. These budget
one tenth of the local inverse-gradient length each for relative velocity and accelerated displacement. Apply the limits at all three stages. The actual
predictor and final chord both require |ΔV|/V ≤ 1/8 and Σ |Δxᵢ − Δx₀| |∇Nᵢ| < 1/2. The latter bounds the norm of the change in the deformation gradient. It
excludes a singular intermediate tetrahedron even when both endpoint volumes are positive. These safety factors are numerical choices tested by halving h.

The default accuracy limit is 10⁻³ on the maximum over owners and vertices of

- h |a* − (a₀ + a₁)/2| divided by max(c, max |vᵢ−vⱼ|, 1/(hH)),
- h² H |a₁ − a₀|/12 from the missing first derivative of acceleration in displacement,
- |V₁ − V₀ − Σ V* ∇Nᵢ* · Δxᵢ| / V₀.

These estimate temporal discrepancies within the resolved mesh. Spatial pressure and gravity errors require their own comparisons. The [balance
checks](motion-balance.md) are independent acceptance conditions, including the scale of actual energy exchange.

### Events and rejection

The predictor and accepted chord both use [continuous contact](motion-contact.md). A fractional hit requests a shorter attempt. The original fraction alone
is insufficient because the mean velocity depends on h. For the implicated pair,
[RefineContactTime](../@simulation/src/planet-motion-event/fn/RefineContactTime.cpp) recomputes the middle load at the proposed cut, freezes that mean
velocity for one search and brackets the last safe representable duration by linear sweeps. Each endpoint uses the same rounded coordinate operation as the
drift. The search returns an exact end hit or stops at adjacent binary64 times. Up to 80 probes and 12 updates bound the work. Failure to settle the
estimate requests a shorter trial. The local estimate never authorizes an impulse or a move. The new trial checks all owners and all forces again. An
unresolved initial sweep can request a smaller physical interval. A zero-time acceleration conflict has no positive root to bracket.

For a closed sliding patch with zero normal speed, the admissible gap and the compressive normal reaction are nonnegative and complementary ([Sinou, Chiello
and Charroyer §2.1, equation 1](credits.md#moving-contact)). At zero gap and gap rate use [Baraff §3](credits.md#moving-contact). For smooth motion the leading gap term is h² times
its second derivative divided by two. Include the normal reaction at the acceleration stage, both in the reported pressure acceleration and in the
trajectory used for pressure work. Slip changes which material coordinates overlap. The midpoint acceleration must also satisfy the original contact
patch because the accepted chord starts there. The second projection enforces that constraint. Separate tests of energy and angular momentum bound the
discrepancy between the two force geometries. An inward normal velocity requires an impact.

At an incoming closed contact or a certified unresolved normal gap, apply an elastic impulse before continuing. For the latter the complete predictor must
witness the event for every pair at the earliest time. An endpoint hit changes its outgoing velocity. No pressure work accrues during a zero-duration impulse. Its
momentum contribution is included in the contact and pressure impulse column. Check each impulse, smooth drift and combined change separately. The bound of
four impact events per tetrahedron per attempt limits simultaneous-contact iteration. Failure leaves the original revision intact.

[AdvanceMotionStage](../@simulation/src/planet-motion-stage/fn/AdvanceMotionStage.cpp) tries a single interval from one immutable evaluation. A proposed cut
is measured in seconds from its beginning. An unsupported state carries the owner and trial time, h/2 for material recovery at the predictor or h at the
endpoint. The actual limit may lie between the last admissible state and that sample. Shortening can repair a poor estimate. Exhausted retries preserve the
unresolved material diagnosis. No pressure is clipped. A step too small to represent the energy exchange can fail even with perfectly regular geometry. Zero
duration only derives instantaneous readings and keeps the original matter pointer.

The direct driver keeps an exact rational remainder and rounds each accepted duration once. It partitions the remaining duration under the current physical bound, allowing 5% headroom when subdividing, with a default ceiling of 4096
substeps and 24 retry cuts per attempt. S03 owns its own budget and clock and calls the single-attempt interface. The full candidate must cover its interval
and pass a cumulative balance before publication. No time passes on refusal.

## Checks and reproduction

### Small analytic cases

Use two mirror tetrahedra with a common triangular face at (0,0,0), (1,0,0), (0,1,0) m and tips at (0,0,±1) m. Set both masses to 1 kg, pressure to 6 Pa,
and supply zero body load directly to the force assembly. Reflection fixes the normal acceleration of the three shared vertices to zero. The normal load at
a tip is ±1 N. Its diagonal mass entry is 0.1 kg, giving ±10 m/s² and an owner mean of ±2.5 m/s². The other three accelerations are (−20,−20,0), (20,0,0),
(0,20,0) m/s². At rest an impulse over 0.01 s gains 0.0045 J of kinetic energy per owner and loses the same internal energy. Direct calls to `motionForces`
and `pressureKick` reproduced those means within 10⁻¹⁴ m/s² and work within 10⁻¹⁶ J. The corresponding 2 rad/s rotation about Z on the upper tetrahedron has
momentum (−0.5,0.5,0) kg·m/s and the two nonzero momentum-density derivatives −12 and +12 kg/(m³·s). The transfer reproduced both derivatives and the ±2 m/s
corner velocities exactly.

At `9b9f5be6`, a 10⁻¹¹ m/s separating velocity in Z yielded eight nodes for common translations of 0, 1 and 1000 m/s in X. At `e18f9eee` the last
translation had spuriously joined the two faces, giving five nodes. The [layer reference](motion-layers.md) exercises the whole transfer, including a
refined mesh, tangential motion, rotation, impact and reopening. For the accelerating 5/6 contact, multiplying the original duration by the hit fraction
once left a new interval about 2.4 × 10⁻¹⁶ s long. Rounding storage of the pressure work alone exceeded the exchange allowance. With event refinement and
relative contact resolution at `638babdf`, the interval of 1/4096 s finished in six substeps with a residual of −8.64 × 10⁻¹⁵ J. The minimum separation grew
from about 130.34 μm to 256.75 μm in the following 1/8192 s.

For an exact endpoint check place the same triangular faces at Z = 1025 m and 1025 + 2⁻¹⁴ m with tips at 1024 and 1026 m. Use 65536 kg and 65536 J on each
side, velocities ±2 m/s in Z, and a test material provider with zero pressure. At `638babdf` the full 2⁻¹⁶ s reached impact in one attempt with −98304 N·s
on the lower body in Z and total residual −1.33 × 10⁻¹⁰ J. The same small geometry based at 1 m with 1 kg and 1 J per side failed the exchange test. The
step could not resolve the weak gravitational work at those speeds. This illustrates the lower arithmetic limit on a substep.

### Planet measurement at `980a9e2e`

Build the release simulation library and run a local CPU driver. Prepare four shells with `initialPlanet::prepare({}, 4)`, then call
`initialEquilibrium::solve({}, 4, 0, 0)`. Use all 200 tetrahedra, 49 shared nodes, no margin and a fixed partition in space. Make the S01 view of the
projected inventory. Check `recoverMotionMaterial` and `verifyEquilibrium` with a relative limit of 1/3. Keep the unmixed control unchanged. For each seeded
run use S08 `inventories`, `propose`, `exchange` and `verify` to replace the iron and silicate masses and internal energy of each owner. Evaluate the
initial stage and call `advanceMotion` successively on the returned inventory with default limits, incrementing the requested revision. Use zero-based
indices throughout. The [game uses the same law through S03](motion-run.md) with its own time and space controls.

For an independent check of force assembly, perturb each vertex coordinate by ±100 m and form centered differences of the absolute determinant divided by
six. Volume is linear in one coordinate at fixed orientation. Multiply these derivatives by the owner's pressure. Assemble a second mass matrix by
quadrature with four equal weights, permuting the distinct entry in ((5+3√5)/20, (5−√5)/20, (5−√5)/20, (5−√5)/20). The resulting second moments are 1/10 and
1/20. Solve the 49-node system by elimination with 55-digit decimal arithmetic. The pressure calculation is independent of the face assembly. The second
solve uses the supplied S05 corner loads. See [the field comparison](motion-gravity.md).

At zero time the maximum discrepancies over all four runs were 2.98 × 10⁻¹⁵ m/s² for the mean pressure acceleration, 2.95 × 10⁻¹⁵ m/s² for the mean gravity
acceleration and 9.97 × 10⁻¹⁵ m/s² for the combined corner acceleration. For seed 42 and amplitude 0.01 take owner 44 at (1415328.8614, −1105640.7061, 0) m.
The projected pressure and gravity accelerations in m/s² are (2.45249070, −1.87519095, 0.01740145) and (−2.42813827, 1.84348224, −0.01107052). At rest the
midpoint equals the start. Multiplication by mass and 10 s predicts an impulse of (9.66871951 × 10²⁰, −1.25894102 × 10²¹, 2.51359098 × 10²⁰) kg·m/s. The
stored bulk motion agreed within 2.64 × 10⁻¹⁴ relative. Projecting out the radial component at the initial centroid gave a tangential acceleration magnitude
of 0.0118324 m/s². The tangential vector from the first velocity increment differed by 9.62 × 10⁻¹⁶ m/s².

Each of five 10 s calls used one substep without retries. The table gives initial maximum corner acceleration and differences from the control **at the same
sites** after 50 s. The times cover setup, verification, an extra initial evaluation and the five calls. Measurements use `/usr/bin/time -l` on a shared
macOS arm64 host.

| Seed | Amplitude | Peak initial m/s² | Owner 131 vertex 0 difference (m) | Owner 44 velocity difference (m/s) | Wall / user (s) | Resident bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Unmixed | 0 | 0.649197 | 0 | 0 | 19.76 / 6.71 | 5799936 |
| 42 | 0.005 | 0.658484 | 36.581 | 0.71469 | 15.14 / 6.81 | 5799936 |
| 42 | 0.01 | 0.667787 | 73.363 | 1.41415 | 24.68 / 6.79 | 5980160 |
| 43 | 0.01 | 0.649031 | 73.856 | 1.41293 | 12.89 / 6.70 | 5865472 |

The control itself moved by up to 799.07 m. The two full-amplitude runs were up to 168.54 m apart at owner 79 vertex 0. For seed 42 the largest motion was
821.63 m. To check the time partition, restart that run for 10 × 5 s and 20 × 2.5 s. All calls used one substep. The maximum difference between successive
partitions fell from 1.07435 to 0.26756 m in position, from 0.02256 to 0.00561 m/s in bulk velocity and from 1.273 × 10⁻⁵ to 3.182 × 10⁻⁶ in pressure
relative to the coarser run. The peak absolute energy residual divided by exchange was below 4.45 × 10⁻⁷, 1.12 × 10⁻⁷ and 2.8 × 10⁻⁸ respectively. This is
consistent with second-order convergence in time on the same spatial discretization. The control response remains large compared with the seeded
perturbation. Space convergence is a separate question.

Two consecutive 100 s requests on seed 42 each took seven substeps, with no retries. The maximum relative time error indicators were 3.86 × 10⁻⁶ and 4.87 ×
10⁻⁶. A single 100 s attempt from rest exceeded the acoustic limit of 16.3571 s at owner 50 and requested 15.5393 s. A requested 10⁹ s exceeded the direct
substep budget there. At 10⁻⁸ s, the first trial could not represent the energy transfer. The sum of absolute pressure work errors was 5.48010 × 10⁸ J
against 5.48010 × 10⁵ J allowed. The zero-duration read kept the original view and a subsequent 10 s call succeeded.

For seed 42 at amplitude 0.01 the first 10 s initially at rest took 3.63 s wall, and the fifth 4.14 s wall. The unchanged midpoint saved one field
evaluation at rest. A direct moving step generally evaluates the start, middle and end fields. At a constant 6.79 user seconds per 50 s of evolution, the
4.568 × 10⁹ year horizon would require about 6.2 × 10⁸ CPU years. This extrapolation includes repeated driver setup. It excludes changing resolution,
material limits and future changes of regime.

### Historical comparison with the earlier initialization

At `588e5bbf`, the earlier control used `hydrostatic::solveRadial` followed by `buildHydrostaticGeometry(layers, 0, 0)` with uniform shell states. The
independent derivative check gave equal radial pressure loads of 4.28636 × 10²² N on the innermost shell to roundoff, tangential fraction below 9 × 10⁻¹⁵.
Radial gravity loads ranged from −1.10110 × 10²³ to −2.23176 × 10²² N. The support of a vertex depends on the tetrahedra incident on it. At 100 s owner 196
corner 3 had moved 71983.29 m without mixing and 71997.81 m with seed 42. The seeded second interval reached the S04 pressure limit near 110.84 s on owner
3. At `9b9f5be6` the seeded maximum motion after 5 × 10 s was 19464.65 m. These are historical measurements of the former initialization.

[Reinhardt and Stadel §2, figure 2](credits.md#motion-controls) motivate the unmixed control. Their granite particle calculation supplies no tolerance for
this mixture. [Grosheintz-Laval and Käppeli §§2.1.2–2.1.3](credits.md#motion-controls) require equilibrium entropy reconstruction and a known potential.
S08 changes composition and the potential changes with motion. Subtracting S06 forces would cancel part of the computed response.
