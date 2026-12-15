# Motion on the occupied tetrahedra

[AdvanceMotion](../@simulation/src/planet-motion/fn/AdvanceMotion.cpp) advances isolated matter and its Newtonian field in the planet XYZ frame.
The unknowns are three velocity components per vertex and one internal energy per tetrahedron. S01 matter alone determines continuation, including
connectivity. No shell, radius, seed, reference density or S06 acceleration enters the law.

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
With no shared nodes the same row sum gives zero pressure and the S05 mean acceleration before contact. Evaluating it directly avoids cancellation
of large internal loads. Tying the full velocity can make the mesh too stiff near incompressibility and sensitive to internal diagonals.

[SolveInertia](../@simulation/src/planet-motion-force/fn/SolveInertia.cpp) uses the diagonal D of mass row sums only as a preconditioner. Each element
contributes m/4 per vertex to D. The normalized element eigenvalues are 1/5 and 1, so assembly preserves the bounds on the Rayleigh quotient. Apply
[Polyak’s two-step iteration, equation 9 and Theorem 9(3)](credits.md#planetary-motion) from a = δ = 0.

    r = (√5 − 1)/(√5 + 1)
    δ ← r² δ + (1 + r)² D⁻¹ (F − M a)
    a ← a + δ

For a mode λ of D⁻¹M the error recurrence has characteristic roots with product r² and sum 1 + r² − (1+r)²λ in [−2r, 2r]. The normalized sine recurrence
|sin((k+1)θ)/sin θ| ≤ k+1, including its endpoint limit, bounds the error factor by (1+k(1+r)) rᵏ. After 48 iterations this is below 6 × 10⁻¹⁹. Each
assembled row must still pass a residual check of 512ε times its absolute load and neighbor acceleration contributions. This reserves rounding room for the
48 matrix applications and cancellation during assembly. A failure rejects the trial. The polynomial uses no reduction over unrelated components.

## One private substep

[TrialMotion](../@simulation/src/planet-motion-step/fn/TrialMotion.cpp) pairs the explicit midpoint force with the endpoint velocity average for work
([Dobrev et al. §7.1](credits.md#planetary-motion)). In a smooth interval of duration h in s without contact reactions,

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

Without contact reactions, h v̄ᵀ M a* equals Σ(Wg − Wₚ) up to solve and storage errors. By symmetry of M the angular increment is the moment of the
impulse about x₀ + h v₀/2, exactly the force geometry. Pressure is invariant under rigid rotations. For self-gravity the same displacement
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
- the per-element [pressure work](motion-work.md) error, including the sign of heating, storage resolution, reversals and pressure quadrature.

These estimate temporal discrepancies within the resolved mesh. Spatial pressure and gravity errors require their own comparisons. The [balance
checks](motion-balance.md) are independent acceptance conditions, including the scale of actual energy exchange.

### Events and rejection

The predictor and final chord both use [continuous contact](motion-contact.md). The hit fraction alone cannot determine a cut because velocity depends on h.
[RefineContactTime](../@simulation/src/planet-motion-event/fn/RefineContactTime.cpp) recomputes the midpoint and drift at each proposed duration. Freeze this
drift to bracket the last safe binary64 time for the implicated pair using the same rounded coordinate operations. The first four probes can use hit
fractions to accelerate bracketing. Thereafter a strict endpoint overlap ([Eberly §4, Listing 2](credits.md#geometry-and-numerical-methods)) proves an
earlier encounter by continuity, reducing the upper bound. Even disjoint endpoints require a full sweep. Each new trial rechecks all pairs and loads.
Stop at an exact end hit or adjacent durations. After 80 probes or 12 updates without convergence request a shorter trial. For gap d and constant
approach acceleration a from rest the frozen speed a h / 2 gives t = 2d/(a h). Use √(ht) for a late first estimate or h√s for a displacement fraction s
when the linear cut loses the hit. Interpolate between opposite residuals t − h. A zero-time conflict has no positive root.

At a closed sliding patch the gap and compressive normal reaction are nonnegative and complementary ([Sinou, Chiello and Charroyer §2.1, equation 1
and Baraff §3, equations 1–4](credits.md#moving-contact)). At zero normal speed the first possible gap term is h² times the normal acceleration divided
by two. Slip can reduce the overlap at the midpoint. The drift must respect the initial contact patch too. Both the trial and event search use
[PredictMiddle](../@simulation/src/planet-motion-step/fn/PredictMiddle.cpp) to constrain private predictor rates and the finite drift even from rest.
The initial momentum stays unchanged. After all vertex velocities are available, [PressureKick](../@simulation/src/planet-motion-step/fn/PressureKick.cpp)
applies the [sliding reaction](motion-contact-reaction.md) before either work sum. Use the actual drift velocity u in place of v̄ in x₁ and both work sums.
For impulse I = M(v₁ − v₀), the angular change is Σ(x₀ + hu/2) × I + h Σ(u − v̄) × Mv̄. This follows by expanding the two endpoint moments.
It includes the shift of the free loads from x* to the chord midpoint. Kinetic change is v̄ᵀI. Check both balances on the stored state.

An incoming closed pair or certified unresolved normal gap receives an elastic impulse. For the latter the predictor must witness every simultaneous
hit. An endpoint hit changes its outgoing velocity. The impulse enters the pressure column and performs no internal work. Check each impulse, smooth
drift and combined change separately. The bound of four impact events per tetrahedron per attempt limits iteration. Failure keeps the original revision.

[AdvanceMotionStage](../@simulation/src/planet-motion-stage/fn/AdvanceMotionStage.cpp) tries a single interval from one immutable evaluation. A proposed
cut is measured in seconds from its beginning. Unsupported material carries the owner and trial time, h/2 at the predictor or h at the endpoint.
A shorter attempt can repair an estimate. A failed search preserves technical errors. No pressure is clipped. At zero duration the matter is unchanged.

The direct driver keeps an exact rational remainder, reserving 5% of the physical bound when subdividing. Defaults allow 4096 substeps and 24 retries.
S03 owns its own budget and clock. Publication requires full interval coverage and a cumulative balance. No time passes on refusal.

## Checks and reproduction

### Small analytic cases

Use two mirror tetrahedra with a common triangular face at (0,0,0), (1,0,0), (0,1,0) m and tips at (0,0,±1) m. Use 1 kg and 1.5 J of gas (6 Pa) per side
and supply zero body load directly to the force assembly. Reflection fixes the normal acceleration of the three shared vertices to zero. The normal load at
a tip is ±1 N. Its diagonal mass entry is 0.1 kg, giving ±10 m/s² and an owner mean of ±2.5 m/s². The other three accelerations are (−20,−20,0), (20,0,0),
(0,20,0) m/s². At rest an impulse over 0.01 s gains 0.0045 J of kinetic energy per owner and loses the same internal energy. At `6b6ccc93`, `motionForces`
and `pressureKick` reproduced those means within 10⁻¹⁴ m/s² and work within 10⁻¹⁶ J. The corresponding 2 rad/s rotation about Z on the upper tetrahedron has
momentum (−0.5,0.5,0) kg·m/s and the two nonzero momentum-density derivatives −12 and +12 kg/(m³·s). The transfer reproduced both derivatives and the ±2 m/s
corner velocities exactly.

For the [resting partial face and vertex](../@simulation/test/motion-reference-layers/SlidingContact.cpp), use 1 J of reference gas per owner.
With zero gravity, free vertical accelerations at the origin are ±40/3 m/s². For each owner M⁻¹ = 20 I − 4 11ᵀ in kg⁻¹. Equating normal accelerations
at the three contact sites gives 8R + S = 20/3 and 2R + 19S = 20/3 for the forces R at the origin and S at each outer site in N. The lower reaction
is −(R + 2S) = −4/3 N. For just the origin it is −(80/3)/32 = −5/6 N. At `eea04714` the initial loads from `constrainMotionAcceleration` differed
by 5.02 × 10⁻¹⁴ and 1.11 × 10⁻¹⁶ N respectively. Zero initial closing acceleration alone does not ensure a clear drift as the lower face tilts.

Separate the resting mirror pair by 2⁻¹⁸, 2⁻²⁰, 2⁻²², 2⁻²⁶ and 2⁻³⁰ m in Z with 1 J of reference gas each. Try 1/1024 s with gravity. At `6b6ccc93`
the cut agreed with √(2d/a) within one binary64 spacing in either order, using the initial normal acceleration difference at the two original origins.
For [layers](motion-layers.md) 5/6, a single cut by the hit fraction left about 2.4 × 10⁻¹⁶ s until contact, too short to store the pressure work.
At `638babdf` event refinement and relative contact resolution completed 1/4096 s in six substeps with residual −8.64 × 10⁻¹⁵ J. The minimum gap
grew from 130.34 μm to 256.75 μm in the next 1/8192 s. At the same revision, set the faces at Z = 1025 m and 1025 + 2⁻¹⁴ m with tips at 1024 and
1026 m, 65536 kg and 65536 J per side, inward speeds 2 m/s and zero test pressure. One 2⁻¹⁶ s trial gave −98304 N·s on the lower body and total
residual −1.33 × 10⁻¹⁰ J. Repeating at Z = 1 m with 1 kg and 1 J per side failed because the step could not resolve the weak gravitational work.

For a timing check, use the mirror pair with faces at Z = 1.5 m ± [2 m/s × h + 10p × 1 m² × h²/(6 m)], tips 1 m farther out, inward speed 2 m/s, h = 1 μs,
p = 27.246 GPa, m = 722.96618139221391 kg, U = 2127681698.9937918 J per side and iron mass fraction 0.3 in forsterite. Call `advanceMotion` twice for h.
Repeating `9fbdd3f8` with the `b71004e5` overlap check reduced complete pair sweeps in refinement from 4,142 to 1,415. On a shared arm64 host the
instrumented runs used 14.26 and 2.70 CPU s, peak memory 3.51 and 3.42 MB. All 188 trial outcomes, impact order, 42 accepted states and balances matched
bitwise. The eight layer checks also gave identical traces over 416 trials, including the sliding angular discrepancy on that historical input.

### First motion and the resolution of short intervals

In a release CPU driver call `initialPlanet::prepare({}, 4)` and `initialEquilibrium::solve({}, 4, 0, 0)`. Use the 200 S01 tetrahedra, 49 nodes,
zero margin and a fixed partition. Check `recoverMotionMaterial` and `verifyEquilibrium` with relative limit 1/3. Keep the unmixed control unchanged.
For seeded runs apply S08 `inventories`, `propose`, `exchange` and `verify`. Evaluate the initial stage, then call `advanceMotion` successively on the
returned inventory with default limits, incrementing the revision. Indices start at zero. [S03 runs the same law](motion-run.md).

For an independent check of force assembly, perturb each vertex coordinate by ±100 m and form centered differences of the absolute determinant divided by
six. Volume is linear in one coordinate at fixed orientation. Multiply these derivatives by the owner's pressure. Assemble a second mass matrix by
quadrature with four equal weights, permuting the distinct entry in ((5+3√5)/20, (5−√5)/20, (5−√5)/20, (5−√5)/20). The resulting second moments are 1/10 and
1/20. Solve the 49-node system by elimination with 55-digit decimal arithmetic. The pressure calculation is independent of the face assembly. The second
solve uses the supplied S05 corner loads. See [the field comparison](motion-gravity.md).

At `29f61e19` S07 solves for the three-dimensional starting geometry. Treat each stored binary64 as its exact value for the decimal check.
With the unmixed control and seed 42 at amplitude 0.01, the maximum errors were 3.14 × 10⁻¹⁵ m/s² for mean pressure acceleration, 1.99 × 10⁻¹⁵ m/s²
for mean gravitational acceleration and 6.65 × 10⁻¹⁵ m/s² for total corner acceleration. The largest initial accelerations were 3.25 × 10⁻⁶ and
0.0676642 m/s² respectively. At owner 44, centered at (1454183.878, −1083789.335, 15206.251) m, the seeded pressure and gravity accelerations were
(2.51531608, −1.81482243, 0.02299757) and (−2.48374270, 1.81686430, −0.03177679) m/s². At rest the midpoint equals the start. Multiplying their sum
by mass and 10 s predicts an impulse of (1.25356741 × 10²¹, 8.10691185 × 10¹⁹, −3.48563915 × 10²⁰) kg·m/s. The stored bulk velocity gave a relative
error of 1.28 × 10⁻¹⁴. Removing the radial component at the original centroid gave 0.0223854 m/s² of tangential acceleration against 9.68 × 10⁻⁸ m/s²
in the control. The seeded tangential vector from the first increment differed from its prediction by 3.63 × 10⁻¹⁶ m/s².

The seed 42 trial took one 10 s step. Owner 131 vertex 0 moved 3.38321 m. The energy residual divided by exchange was −3.57 × 10⁻⁸. That step took
1.06 s wall on a shared macOS arm64 host. Setup, verification, an extra initial evaluation and the step together took 12.09 s wall, 8.12 s user
and 6914048 peak resident bytes (`/usr/bin/time -l`). From that same moving endpoint, `advanceMotionStage` accepted independent intervals of 1/128,
1/256, 1/512 and 1/1024 s with maximum displacements of 5.2883, 2.6436, 1.3217 and 0.6608 mm. Peak absolute energy residual over exchange was 2.39 × 10⁻⁶.

Starting at rest tests a different limit. Position change starts at h² a / 2. For each of the same initial states, form the rounded endpoints for
1/128 s and halve twice. Recompute the determinants in decimal and sum |Wₚ + p* ΔV| over owners before dividing by Σ|Wₚ|. For seed 42 the fractions
were 0.000232, 0.001026 and 0.004106. At 1/128 s the maximum displacement was 2.065 μm and 34 volumes exceeded 0.001 locally. The control's predicted
maximum was just 9.92 × 10⁻¹¹ m. Summing |ΔU − Wₚ| for the stored energies in that control gave 86.5%, 98.7% and 100% of Σ|Wₚ|. Shortening a trial
can therefore worsen resolution. All six trials were refused on this revision. A rejected trial supplies no physical endpoint.

At `43315978` direct determinant increments and a bound on the rounding of endpoint coordinates resolved the first two seeded intervals from rest.
At 1/512 s gravity work failed by 9.03 × 10¹⁵ J against 2.71 × 10¹⁴ J allowed. The unmixed 1/128 s trial refused owner 6 at the coordinate limit.
Both initial states advanced 10 s without cuts. From that seeded endpoint, reverse every corner velocity through `storeMotion` and compare against
unmodified velocities. At both 1/128 and 1/256 s the counts of compressing and expanding owners swapped from 91 and 109 to 109 and 91. Work and
stored energy changes always opposed the volume change. Flipping just the sign of owner 33's pressure work failed the estimator in all four cases.

### Historical measurements before the three-dimensional solve

At `980a9e2e` five successive 10 s calls per run used one substep each. On the 200-owner partition the control moved by up to 799.07 m. Owner
131 vertex 0 differed from the control by 36.581 m for seed 42 at amplitude 0.005, 73.363 m at 0.01 and 73.856 m for seed 43 at 0.01.
For seed 42 at 0.01 restart for 10 × 5 s and 20 × 2.5 s. The maximum difference between successive partitions fell from 1.07435 to 0.26756 m in
position, from 0.02256 to 0.00561 m/s in bulk velocity and from 1.273 × 10⁻⁵ to 3.182 × 10⁻⁶ in relative pressure. This suggests second-order
convergence in time on that mesh. Two consecutive 100 s requests took seven substeps each. A request for 10⁹ s exceeded the direct substep budget.
With 6.79 user seconds per 50 s including setup, a 4.568 × 10⁹ year horizon would require about 6.2 × 10⁸ CPU years at unchanged resolution and cost.

At `588e5bbf`, the earlier control used `hydrostatic::solveRadial` followed by `buildHydrostaticGeometry(layers, 0, 0)` with uniform shell states. The
independent derivative check gave equal radial pressure loads of 4.28636 × 10²² N on the innermost shell to roundoff, tangential fraction below 9 × 10⁻¹⁵.
Radial gravity loads ranged from −1.10110 × 10²³ to −2.23176 × 10²² N. The support of a vertex depends on the tetrahedra incident on it. At 100 s owner 196
corner 3 had moved 71983.29 m without mixing and 71997.81 m with seed 42. The seeded second interval reached the S04 pressure limit near 110.84 s on owner
3. At `9b9f5be6` the seeded maximum motion after 5 × 10 s was 19464.65 m. These are historical measurements of the former initialization.

[Reinhardt and Stadel §2, figure 2](credits.md#motion-controls) motivate the unmixed control. Their granite particle calculation supplies no tolerance for
this mixture. [Grosheintz-Laval and Käppeli §§2.1.2–2.1.3](credits.md#motion-controls) require equilibrium entropy reconstruction and a known potential.
S08 changes composition and the potential changes with motion. Subtracting S06 forces would cancel part of the computed response.
