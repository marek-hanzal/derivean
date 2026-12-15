# Mechanical transfer and separation of two layers

The [layer checks](../@simulation/test/motion-reference-layers/MotionLayers.cpp) run first in the standalone `simulation-motion-reference` target. From the repository root on macOS, build and run it with

```sh
mise -C @simulation run configure
(
  cd @simulation
  XMAKE_CONFIGDIR="$PWD/../.out/simulation/xmake" xmake build --yes -j2 simulation-motion-reference
)
.out/simulation/simulation-motion-reference
```

The target continues with the sphere checks. These are deterministic local inputs in metres, kilograms and seconds. No seed, display, run controls or planetary clock enter the fixture.

## A round trip at one physical instant

Start from [S01's separated layers](../@simulation/test/matter/ControlVolumes.hpp) at revision 474. Both occupy the same 1 m index cell. Each square slab has a 1 m² base, thickness 0.25 m, mass 750 kg (600 and 150 kg by component) and six tetrahedra. Heights are [0, 0.25] and [0.75, 1] m. The two internal energies are 2 and 3 MJ. Use the fixed system centre (0.5, 0.5, 0.5) m for moments. The gap is 0.5 m and the centroid separation is 0.75 m.

[Transfer](../@simulation/src/planet-motion-field/fn/StoreMotion.cpp) reads the mechanical corner velocities and writes the conserved fields on the original corners with no work. Require a new field allocation at the same revision, identical component entries and internal joules per owner, and identical positions. [Mechanical connectivity](../@simulation/src/planet-motion-mesh/fn/ConnectMotion.cpp) must recover two separate connected layers with the prescribed velocities at every corner. Repeat after [refining](material-refinement.md) all six lower tetrahedra along the common body diagonal. The lower layer has twelve owners and the upper still has six.

[Independent integration](../@simulation/test/motion-reference-layers/LayerTotals.cpp) reads stored S01 traces before and after transfer. Let `m` be one tetrahedron's mass, `rᵢ` a corner relative to the system centre, and `vᵢ` the local velocity. With uniform total density the mean barycentric products are 1/10 on the diagonal and 1/20 elsewhere, by [Powell and Abel, Eq. 3.3](credits.md#geometry-and-numerical-methods). Thus

- `P = m Σvᵢ / 4` in kg·m/s.
- `L = m ((Σrᵢ) × (Σvᵢ) + Σ(rᵢ × vᵢ)) / 20` in kg·m²/s.
- `K = m (|Σvᵢ|² + Σ|vᵢ|²) / 40` in J.

[The rigid-body references](credits.md#geometry-and-numerical-methods) are Peraire and Widnall, Eq. 2 and the following velocity relation, and Peacock and Hadjiconstantinou, p. 6. The square gives `Izz = 750 (1² + 1²) / 12 = 125 kg·m²` per layer. At 4 rad/s the combined spin is 1,000 kg·m²/s and its energy is 2,000 J. The common translation (3, −4, 1) m/s adds 19,500 J. For translated rotation, the component densities also have opposite X slopes ±120 kg/m⁴ and the energy density has a Y slope of 600 J/m⁴. These slopes pass through the original means at the slab centre. Check each trace separately. The total density remains 3,000 kg/m³. Varying total density would require a different kinetic integral.

| Lower and upper initial motion | Gap rate (m/s) | Pair kinetic energy (J) | Pair angular momentum (kg·m²/s) |
| --- | ---: | ---: | --- |
| −2 and +2 m/s along Z | 4 | 3,000 | (0, 0, 0) |
| +2 and −2 m/s along Z | −4 | 3,000 | (0, 0, 0) |
| −2 and +2 m/s along X | 0 | 3,000 | (0, 1,125, 0) |
| +2 and −2 m/s along X | 0 | 3,000 | (0, −1,125, 0) |
| Common translation | 0 | 19,500 | (0, 0, 0) |
| Rotation | 0 | 2,000 | (0, 0, 1,000) |
| Translation and rotation | 0 | 21,500 | (0, 0, 1,000) |

The two opposite drifts each carry 1,500 kg·m/s. Their tangential moment is the signed product of that magnitude and the 0.75 m lever arm. The [S10 inputs](https://github.com/marek-hanzal/derivean/issues/474) and [S09i comparison](spatial-interaction.md#downstream-contracts) give all seven checks. On macOS arm64 with Apple Clang 21, the 14 transfer cases gave zero measured maximum corner speed error, zero kinetic error and zero owner heating, including the refined cases.

## Contact and free surfaces

[The contact controls](../@simulation/test/motion-reference-layers/LayerDynamics.cpp) present linear trajectories directly to `firstMotionContact`. At 4 m/s closure, the first touch is 0.125 s after the start, one third of a 0.375 s sweep. At its end the layers have exchanged places and are again disjoint. A 0.0625 s sweep falls short. Initially touching layers moving apart must remain free. [A second sweep](../@simulation/test/motion-reference-layers/TriangularContact.cpp) moves the face with vertices (0, 0, 1), (1, 0, 1), (0, 1, 1) m down by 4 m towards its match at Z = 0. Expect fraction 1/4, centroid (1/3, 1/3, 0) m and normal +Z from below. Finally hold the edge from (0, 0, 0) to (0, 1, 0) m fixed and lower the third vertex of the upper face from (1, 0, 0.25) to (1, 0, 0) m. Ending halfway gives no new contact. Closing exactly at the endpoint gives the same centroid and normal as the second sweep. Exercise this geometric path both within and between connected components.

For the time-dependent check, call `advanceMotion` with [the sphere's test gas](../@simulation/test/motion-reference/ReferenceGas.cpp). Use `p = (γ − 1) U/V` and `c² = γp/ρ` at γ = 5/3, following [Mullen, Hanawa and Gammie, §4 and §4.2 following Eq. 87](credits.md#isolated-gravitational-field). Divide the initial energies by 1,024 to give acoustic speeds of about 1.70 and 2.08 m/s, comparable to each 2 m/s approach speed. Swap the upper component masses to detect layer exchange. This is a mechanical check of a synthetic compressible fluid. It supplies no calibration or validation of condensed material, shock structure or a coefficient of restitution.

With the 0.5 m gap, advance 1/1,024 s. Pressure can drive expansion, but its net impulse over each complete layer must vanish. Only gravity can change its total momentum. The [isolated Newtonian kernel](gravity.md#point-query) contributes `G Δz / r³` per mass product. With vertical separation above 0.49 m and distance below 2 m, the vertical impulse towards the other layer lies between `G 750² Δt × 0.49/8` and `G 750² Δt / 0.49²` in N·s with lengths in metres. This coarse bound checks direction and magnitude independently of the S05 integration. [CODATA](credits.md#physical-constants-and-blackbody-color) supplies the central value of G for both.

Run two impact sequences. Start the first in exact contact with incoming velocities and advance twice by 1/8,192 s. Start the second with a 1/1,024 m gap. Advance 1/8,192 s, then 1/4,096 s, then 1/8,192 s, always from the preceding result. Check the approach before impact, reopening and continued separation. The wide sweeps isolate collision detection from the dynamics. The shorter runs check integrated response.

One more check isolates an impact in a moving frame. Place the same triangular faces at Z = 1 and 1 + 2⁻⁵² m, the two opposite vertices at (0, 0, 0) and (0, 0, 2) m, with 1 kg and 1 J internal energy per tetrahedron. Start with velocities +2 and −2 m/s along Z. The linear time to close one binary64 spacing is 2⁻⁵⁴ s. Repeat the 1/8,192 s advance after adding −4 or +4 m/s to both bodies. In the frame moving at this common velocity, all final corner positions and velocities and both internal energies must agree. Require repulsive, opposite impulses. A limit based on either body's absolute displacement would depend on the chosen frame.

## Simultaneous impacts and tangential slip

[Endpoint contacts](../@simulation/test/motion-reference-layers/EndpointContacts.cpp) use right tetrahedra with unit legs, 1 kg and 1 J each. Take two pairs at X = 2 and 12 m. Each pair closes along Z at 4 m/s. Place the facing corners at Y = 1 m and Z = 1.5 m ± `(2 h + 20 h²/3)` in SI units, with `h = 1/8192 s`. The two terms account for initial velocity and free expansion. From [Dobrev, Kolev and Rieben, Eqs. 3.6–3.9](credits.md#planetary-motion), the pressure load is `p V ∇Nᵢ`. For the corner at the right angle, `p V = 2/3 J` and the gradient component along the closing direction has magnitude 1 m⁻¹. Since the four loads sum to zero, the [consistent mass matrix](credits.md#planetary-motion) acts as `m/20` on this mode. The inward pressure acceleration is 40/3 m/s². This sets the input to the midpoint drift. Check the actual endpoint coincidence with gravity enabled.

Check each pair's opening rate and opposing impulses before the next step. Reverse the order of the pairs and compare rates at each site. A second case brings three corners to X = Z = 1.5 m by mirroring the same construction in X and Z. The shared body has two incoming neighbours. All three pairwise contacts must open on acceptance. This fixture has an admissible solution. Both orders must succeed.

After deformation, the Cartesian axes alone can miss separation at a shared vertex. For each pair, start with the X, Z or normalized (−1, 0, 1) axis appropriate to its mirror planes. Let `d` be the smallest signed separation of the six remaining vertices from the plane through the contact and `R` the greatest distance from that contact. Require positive `d` above roundoff. Add a vector of length `d/(2R)` along the relative velocity to the normal. Before normalization each signed projection changes by at most `d/2` by Cauchy–Schwarz. The tilted plane therefore still separates all six vertices strictly. Require positive opening speed above roundoff at the sole shared site along this new unit normal. This also covers tangential departure from a tilted support.

[Sliding contacts](../@simulation/test/motion-reference-layers/SlidingContact.cpp) start on the unit right triangle at Z = 0. Opposite tangential velocities of 2 m/s along X must allow sliding while transmitting equal and opposite compressive impulses. Compare to zero slip for the 1 kg gas over 1/8192 s and the [S04 mixture](motion-state.md) over 1 µs. Repeat both sliding cases with all corners and the index bounds translated by (2, 2, 2) m, preserving the initial velocity and energy. Use the same fixed angular momentum origin at both ends of each interval. Translation preserves the moment since total momentum is zero. The S04 mixture uses 30% iron and 70% forsterite by mass, 27.246 GPa and 3500 K. Each tetrahedron receives the mass for 1/6 m³ and that mass times the recovered specific internal energy. These inputs exercise material recovery during contact. They provide no independent validation of its equation of state. Two gas checks start at rest, one with the upper contact triangle scaled by ½ about the origin and one with its two outer vertices raised by 0.25 m. In both, free expansion initially accelerates the facing corners towards one another. Require a repulsive response even though the initial normal speed is zero. The [Signorini conditions of Sinou, Chiello and Charroyer, §2.1, Eq. 1 and Fig. 1a](credits.md#planetary-motion) require nonpenetration and exclude tensile contact. These checks use the normal condition only. They assume no friction or tangential adhesion. Every accepted endpoint also checks every pair of material interiors directly in S01.

For a partially overlapping sliding pair, translate only the upper gas tetrahedron along X by 0.2, 0.5 and 0.8 m in independent runs. Keep the lower and upper speeds at −2 and +2 m/s and advance 1/4096 s. From the same initial state also advance 1/8192 s, once as a single request and once as two consecutive 1/16384 s requests. Require acceptance and check the balances of each interval. The two time partitions can have different truncation errors. The initial Y angular momentum is 1 kg·m²/s in either case. A separating site carries no normal reaction. The moment integral from the moved corners and their velocity traces must still give the original value. The arithmetic allowance below gives 2.91 × 10⁻¹¹ kg·m²/s.

At the narrowest overlap the upper origin projects onto the lower edge with weights 0.2 and 0.8. The lower and upper free pressure accelerations there approach at 16 m/s² in total. The [P1 inverse mass](credits.md#planetary-motion) for this row is `20 (0.2² + 0.8² + 1) − 8 = 25.6` per kg. The initial pressure reaction excluding gravity is 0.625 N. Its effects at the other two vertices are 15 and 13 m/s², above the 32/3 m/s² free closing acceleration at each. Two vertices therefore start opening while one stays loaded. Add the projected S05 acceleration difference divided by 25.6 per kg before checking the initial pressure reaction. Test the actual impulse direction, balances and continued motion after the support changes.

For both complete mirror faces, also evaluate the normal force at zero time. Symmetry gives zero normal acceleration at the three contact vertices for equal pressures. The opposite vertex has diagonal mass `m/10` and normal load `±p/6` in SI units for these metre-long legs. Its acceleration contributes one quarter of the owner's mean. The pressure part alone is therefore `±5p/12` N, or ±1.66667 N in the gas and ±11.3525 GN at 27.246 GPa. Add 5/2 times the apex S05 load in Z and compare with mass times the reported total normal acceleration. This permits the constraint to include gravitational loading. Use `512 ε` times pressure over 1 m² as the arithmetic budget.

At rest, check the instantaneous force separately from the integrated impulse. The [resting contact equations](motion-contact-reaction.md#resting-pressure) use [Baraff, §3, Eqs. 1–4](credits.md#moving-contact) for the acceleration condition and the deformable P1 inertia for the response. For the two 1 kg gas cases the pressure contributions are [5/6 N at the single vertex and 4/3 N on the partial triangle](motion-contact-reaction.md). Add the S05 contribution before comparing the initial pressure reaction on each owner. For corner loads `Fᵢ` in Z, the free gravitational acceleration at corner i is `(20 Fᵢ − 4 Σ Fⱼ)/m`. At each active site take the interpolated lower acceleration minus the upper one. Multiply by 1/32 kg for the vertex or by the inverse contact matrix's column sums (1/40, 1/20, 1/20) kg for the partial triangle and sum. Use `512 ε × 4 N` for arithmetic and the three converged reaction rows. During the finite step the support can tilt. Check the actual integrated pressure impulse against the owner's momentum change less its gravitational impulse, in N·s.

All accepted cases repeat the S01 integrals for momentum, angular momentum, transported first mass moment and energy, checking every constituent entry and elapsed time. The 16 m arm covers the separated pairs. For the compressed material multiply system mass by the larger of 8 m/s and the maximum initial or final corner speed. Scale the energy rounding bound by the initial kinetic plus internal energy.

## Common rotation during slip

[RotatingContact](../@simulation/test/motion-reference-layers/RotatingContact.cpp) adds the same rotation at 1 rad/s about X to the sliding mirror pair. In SI units the initial velocities are (±2, −z, y). The two triangles can rotate together while sliding along their axis of rotation. The vertical velocities of their three corners are 0, 0 and 1 m/s on each side. Contact imposes no instantaneous velocity jump. Check the stored initial field. For each of the six corners compare the full change in stored position divided by the duration with its own initial velocity. This tests the path independently of the final velocity and does not require the two deformed triangles to coincide exactly.

Start each trial from the same fields. Use 2⁻¹⁹ s for the gas and 1 µs / 256 for the S04 mixture, then halve twice in each case. The latter uses the [fixed S04 mass and energy](../@simulation/test/motion-reference-layers/PressureWork.cpp) of 722.96618139221391 kg and 2127681698.9937918 J per owner.

Two further cases use the same material inputs. Give every corner the common velocity `ω × r` plus an opposite translational slip on each side. With `ω = (1, 0, 1/1024)` rad/s and slip (±2, 0, 0) m/s, the spin about Z changes tangential velocities while preserving the initial vertical tilt rate. Along edge 0–1 the initial difference in Y speed is 1/1024 m/s. The gas at 2⁻²¹ s resolves this difference even allowing both corners to accelerate. Check two consecutive steps, each 2⁻²¹ s for gas or 2⁻²⁸ s for S04. Recompute the expected velocity in all three components from the field entering each step. With `ω = (1, 1, 0)` rad/s and slip ±(2, 2, 0) m/s, the corner velocities are (±2 + z, ±2 − z, y − x) in SI units. The velocity jump is parallel to the rotation axis and has zero normal component. Check this diagonal case at the same duration and at one half and one quarter of it from the initial field.

Repeat the S04 diagonal step of 2⁻²⁸ s with both bodies translated 10 m along X. Apply the translation after evaluating the velocities in local coordinates so the spin axis moves with the pair. Both faces have positive normal pressure and slip parallel to the rotation axis. The initial relative speed of 4√2 m/s gives a slip distance of 21.1 nm over the step on metre-long legs. The overlapping support is still a triangle. Require three vertices from [exact contact geometry](../@world/src/moving-contact/fn/SweptContact.cpp) on the stored end positions, in addition to the displacement and balance checks. On macOS arm64 the step at `dd9bdc81` passed the balances with zero support vertices. At `84836f16` it retained all three.

For continuation, translate both S04 bodies by (1, 1, 1) m after assigning the same diagonal velocities. From revision 474 advance once by 2⁻²⁹ s. Independently restart the same initial state and advance twice by 2⁻³⁰ s. Check the displacement and balances against each interval's own input. On macOS arm64 at `dcbe8ccf` the longer call failed halfway at owner 0 with `unresolved initial contact after normal reaction`. The separate second half failed immediately at revision 475. At `a7a5ce8d` the longer interval passed in two substeps and each half passed in one.

The [diagonal gas trials](motion-balance.md#diagonal-gas-slip) at 2⁻²¹ and 2⁻²² s must each complete twice in succession. At 2⁻²³ s also verify every component of the mean corner velocity in the pressure step before storage. An accepted interval must pass the same displacement and balance checks. A resolution failure must identify the cause and leave the initial revision, material inventory, positions, energies, momenta and velocity traces unchanged. All three diagonal S04 trials must complete.

At 2⁻²³ s on macOS arm64 with Apple Clang 21 and binary64 rounding to nearest, ties to even, both X momenta land on exact ties. The initial kinetic residual exceeded its allowance and the solver requested half the duration. Automatic retries reached the pressure work resolution limit at owner 0 after 2⁻²⁴ + 2⁻³⁵ s. The [measured residual and retry depth](motion-balance.md#diagonal-gas-slip) apply to this platform and input. Windows x64 remains unverified. Any different rejection path requires independent verification on the target platform before accepting it as a regression reference.

For edges of length L = 1 m the free pressure acceleration along Z has two entries ±A per tetrahedron with `A = 20 p L²/(6 m)` and the others zero. With [the P1 mass matrix](credits.md#planetary-motion) the squared mass norm for the pair is `m A²/5`. Initially the tangential slip is parallel to the rotation axis, so the changing normal contributes zero relative normal acceleration. Projecting the free accelerations onto the admissible normal accelerations cannot increase this norm. A diagonal entry of the inverse mass is `16/m`, giving the initial bound `4 A/√5` on any vertical component by Cauchy–Schwarz. The initial reaction is normal to the interface, so each horizontal acceleration component due to pressure is bounded by A. For these short, smooth trials assume an envelope of 2 A, allowing for gravity, load variation and small tilt. Each requested step rotates by less than 2 × 10⁻⁶ rad and has `A h²/L < 2 × 10⁻⁹`. Integration gives a speed allowance of `A h + 512 ε L/h`, including position rounding. This is a local consistency test for these mirror inputs. It does not bound an impact with incoming normal speed.

At `3b637b4d` the corner initially at (0, 1, 0) m moved vertically at a mean 0.333333333408 m/s in the first gas trial. Its stored final speed along Z was 1.00000000002 m/s. The three S04 mean speeds were 0.354872, 0.339892 and 0.335067 m/s. At `acfbf862` on macOS arm64 all six mean speeds at this corner were 1 m/s to twelve significant digits. Both bodies passed the balance checks at each duration.

### Common velocity during spin and tilt

Run the 1 kg, 1 J unit gas pair for one step h = 2⁻²¹ s with initial velocities (U ± 2 − y, x − z, y) in SI units. Use U = 0 and then 100 m/s from identical initial positions. This adds a common translation to the [rotation field](credits.md#geometry-and-numerical-methods) without changing any relative velocity or external force. At all eight corners the added velocity (100, 0, 0) m/s must appear in both the displacement divided by h and the final velocity. Check both balances independently. Use 512 ε times 1 m for the position difference, or 2.3842 × 10⁻⁷ m/s when divided by h. Use 512 ε times 128 m/s for the reconstructed velocity difference, the next power of two above the largest corner speed.

At `38f5ea2f` on macOS arm64 both steps passed the balances and final velocities agreed after removing the common velocity to within 4.45 × 10⁻¹⁶ m/s. The mean Y velocities from stored positions changed by +9.53674 × 10⁻⁵ m/s at the six face corners and −2.86102 × 10⁻⁴ m/s at the two apices. Opposite contributions cancel in each owner's mean. At `e06a2ef8` both transverse components matched exactly. After subtracting the common velocity, the largest mean velocity difference was 1.43 × 10⁻¹⁴ m/s in X, rounded up. All final velocity differences were zero.

### Opening and maintained contact on one step

[SlidingChords](../@simulation/test/motion-reference-layers/SlidingChords.cpp) uses the 1 kg, 1 J gas pair with gravity. In each opening test take one step of h = 2⁻¹² s and add 8 z m/s to the lower body's vertical velocity with coordinates in metres. Before applying the velocities, place the upper apex at (a, a, 1) m and translate the whole upper tetrahedron as follows.

| Initial velocity field | a (m) | Upper translation (m) |
| --- | ---: | --- |
| Combined X and Z rotation | 9/16 | (7/8 − 2⁻¹⁴, 0, 0) |
| Diagonal slip and tilt | 5/8 | (3/8 − 2⁻¹⁴, 3/8 − 2⁻¹⁴, 0) |

Require exactly zero pressure impulse in every component for each owner. To check separation independently, let r be the fraction of the straight step. Take the determinant of the lower face's two edges and the vector from its first corner to an upper vertex. All three vectors are affine in r. Let Sᵢ be the partial sums through degree i of the resulting cubic's coefficients. The determinant equals

`(1−r) S₀ + r (1−r) S₁ + r² (1−r) S₂ + r³ S₃`.

S₀ is zero on the initial face and positive at the upper apex. Require S₁, S₂ and S₃ above 512 ε m³ for all four upper vertices. This covers the products and sums for unit initial edges and displacements below 0.003 m. The lower tetrahedron must preserve orientation. Thus the moving lower face strictly separates both interiors for every 0 < r ≤ 1 and the stored end has a positive gap.

Two other gas pairs retain triangular support. Use the combined rotation at h = 2⁻²¹ s with both faces initially at z = −2⁻²¹ y. The prescribed vertical speed y m/s cancels this slope at the end of the linearized rotation. Require horizontal end edges within 512 ε m and the same velocity and balance checks. For the second pair use the common face (10,10,0), (12,11,0), (10,11,0) m and apices (10,10,±1) m. About the first corner rotate at (2,1,0) rad/s and add opposite speeds ±(s,s/2,0), s = 2 + 2⁻²⁸ m/s. At h = 2⁻²⁰ s the extra X displacement is two binary64 spacings at 10 m and the extra Y displacement is one. Check one accepted step and three support vertices on the stored geometry.

On macOS arm64 at `98a275dc` both openings failed at time zero with an unrepresentable rotating support. At `cbe8982c` both passed, but the horizontal sample gave a nonfinite trajectory and the slip along (2,1,0) failed to represent the support. All four passed at `38f03df3`.

## Drift at asymmetric contacts

Three 1 kg gas pairs isolate the production pressure step. Confirm the predictor has no impact. Evaluate the midpoint and inspect the mean corner velocities that `pressureKick` supplies for the displacement. A later retry can reach the resolution of the pressure work, so this check concerns the resolved trial before acceptance. Use metres, seconds and joules. The upper side takes the positive sign.

| Upper offset in X | Internal energies | Corner velocity | Duration |
| --- | --- | --- | --- |
| 0 | 1, 2 | (±2, −z, y) | 2⁻¹⁹ s |
| 0.2 | 1, 1 | (±2 + z, −z, y − x) | 2⁻¹⁹ s |
| 0.2 | 1, 1 | (±2, ±1, y) | 2⁻²¹ s |

Use global coordinates. Each normal velocity is the same affine function at a common point on both faces. None calls for an instantaneous impact. Compare **all three components** of every mean corner velocity to the initial field.

Use the larger gas pressure in the acceleration scale A above. The squared mass norm of the free pressure acceleration now includes all three components, at most `3 m A²/5`. For normal velocity w and relative tangential velocity u, differentiating the gap twice at the same in-plane point adds `−2 u · ∇w`, at most 8 m/s² in magnitude. A uniform vertical correction of at most 4 m/s² per side gives a feasible reference, orthogonal in the mass metric to each owner's zero-mean free acceleration. Projection onto the admissible accelerations cannot increase the distance to this reference. The inverse mass bound then gives `4 + 4 √(3 A²/5 + 32)` in SI units, below 4 A for these cases. Allow 6 A for finite-step changes and gravity, giving `3 A h + 512 ε × 8 m/s` for the mean velocity. This bound applies only to the initial short pressure step. It does not impose a common face orientation or an exact endpoint position.

### Resolved drift and rounded heights

[SlidingChords](../@simulation/test/motion-reference-layers/SlidingChords.cpp) uses two 1 kg, 1 J unit gas simplices at Z = 10⁶ m with the upper face shifted by 0.25 m in X. At each point use horizontal velocity `(±2 + 2048 x, −(z − 10⁶)/8)` in SI units. The vertical velocity on the face is `g (x − 1/3 − 1/8) + y/8`. At each apex it is ±w. The upper owner takes the positive sign. Require one accepted step in both orders. The [section test](motion-contact-turning.md#choosing-the-section) routes these inputs to [transport of the initial reaction](motion-contact-reaction.md#increments-in-the-work-projection).

| w (m/s) | g (s⁻¹) | h (s) | Predicted first moment error Z (kg m) | Predicted angular momentum error Y (kg m²/s) |
| --- | --- | --- | --- | --- |
| 7/512 | 0.0125 | 2⁻²⁸ | 0 | −1.5180655 × 10⁻⁸ |
| 9/512 | 2⁻¹⁸ | 2⁻²⁸ | 0 | +6.5675620 × 10⁻⁹ |
| 9/512 | 0.0125 | 2⁻²⁸ | 0 | −2.0402755 × 10⁻⁹ |
| 7/512 | 0.0125 | 2⁻³¹ | −2.9103830 × 10⁻¹¹ | −2.1269091 × 10⁻⁸ |

Check X and Y against the input rates within `3 A h + 512 ε L/h`, with A = 40/3 m/s² and L = 1 m. The affine extension is common to both bodies, so the relative speed at a coincident point is 4 m/s. The normal acceleration term from sliding is at most `8 g` in SI units. The extension strain `2048 h` stays below 8 × 10⁻⁶. In Z the spacing is 2⁻³³ m. The nearest rounding boundary is at least 2⁻⁹ m/s away in velocity units over these intervals. Even the product of the largest gradient magnitude (below 0.14 s⁻¹), largest speed (below 2563 m/s) and duration is below 1.4 × 10⁻⁶ m/s. Together with the acceleration contribution this leaves the nearest height unambiguous. Require that height exactly at all eight corners.

For each corner predict the signed Z storage displacement `eᵢ = (round(zᵢ + h vᵢz) − zᵢ − h vᵢz) ẑ` using only the initial data. Its contributions follow from the [P1 moments](motion-balance.md) as `m Σ eᵢ / 4` and `Σ eᵢ × m (vᵢ + Σⱼ vⱼ) / 20` per owner. The table rounds the sums, with magnitudes below 5 × 10⁻²⁶ kg m shown as zero. Using initial rates here omits a product of the height error and the change in speed. In the eight trials on `0e3ce68a` the largest measured speed increment was 7.199 × 10⁻⁸ m/s rounded up. With half a spacing at each corner the product over both owners is below 8.4 × 10⁻¹⁸ kg m²/s. Add these signed predictions to the expected moments. Keep the 16 m arithmetic scale, check total momentum separately and use zero storage contributions in the other controls.

For both inventories in a contact check, sum arms relative to the first initial corner before taking products. On macOS arm64 at `ae777647` the second row measured about 1.536 × 10⁹ kg m²/s around (0.5, 0.5, 0.5) m. One binary64 spacing of 2.384 × 10⁻⁷ kg m²/s exceeded the 9.321 × 10⁻⁹ kg m²/s allowance. A rational sum of each centroid crossed with stored momentum plus the moment of the sampled velocity traces about that centroid gave +6.5675593 × 10⁻⁹ kg m²/s around either origin. Total X momentum was unchanged. For the first row the rational sum gave −1.5180658 × 10⁻⁸ kg m²/s. Omitting the signed height term failed the same 9.321 × 10⁻⁹ kg m²/s check. With that term, all eight steps passed on `0e3ce68a`. The peak horizontal drift error was below 8.95 × 10⁻⁸ m/s. The largest absolute energy residual was below 4.10 × 10⁻¹¹ J.

### Shifted S04 faces

Repeat the two shifted velocity fields with the S04 mass and energy above. Check the actual motion over 20 ns. With `A = 20 p L²/(6 m)`, the free pressure speed increment is `A h = 2.51242734 m/s`. At corresponding corners the two initial horizontal pressure accelerations are identical and the contact force is vertical. The difference of mean horizontal velocities must therefore retain the imposed slip (4, 0) or (4, 2) m/s to first order.

The overlap vertices in XY are (0.2, 0), (1, 0), (0.2, 0.8) m. Each lower and upper pair of barycentric rows, omitting the apex, is respectively [(0.8, 0.2, 0), (1, 0, 0)], [(0, 1, 0), (0.2, 0.8, 0)] and [(0, 0.2, 0.8), (0.2, 0, 0.8)]. Apply the [resting contact condition](motion-contact-reaction.md#resting-pressure) with inverse P1 mass. For rows i and j the dimensionless response is 20 times the sum of the two row dot products minus 8. In units of `m A` the three compressive loads f solve

```
[128   0 −16]       [9]
[  0 128 −16] f  =  [1]
[−16 −16  96]       [1]
```

All loads are positive, `f = (27, 4, 9)/368`. The resulting Z accelerations are `A (6, −4, 1)/23` below and `A (4, −6, −1)/23` above. The difference in mean Z velocity along edge 0–1 on each face is therefore its initial value minus `5 A h/23`, or −1.54618 and −0.54618 m/s in the two cases.

Use 0.001 A h (0.002513 m/s rounded up) as the short-step error budget. The omitted rotation and slip term above is at most 8 m/s² compared with A = 1.2562 × 10⁸ m/s². Gravity is smaller still. The displacement scale `h (4 m/s + 3 A h)` is below 0.24 µm on a 0.8 m patch. The matrix has maximum absolute row sum 144 and minimum diagonal dominance margin 64, so its infinity-norm condition number is at most 2.25. At the initial sound speed of 5528 m/s the isentropic sensitivity `ρ c²/p` is below 5. Even a few parts per million of strain leave ample room for pressure variation and interpolation within the stated budget. This estimate is local to the initial three loaded vertices.

At `c4519a3b` on macOS arm64 both accepted steps gave zero difference in mean Z velocity on edge 0–1. At `dd9bdc81` the differences measured from stored positions were −1.54617998 and −0.546179993 m/s on both bodies. The first pair retained relative horizontal drift (4, 0) m/s and the second (4, 2) m/s within the budget. The maximum measured pressure change was below 17 kPa from 27.246 GPa.

## Measuring a deformed gap

The layer surfaces can tilt or bend. Their height ranges can overlap at different horizontal coordinates while the actual gap is positive. [The independent distance check](../@simulation/test/motion-reference-layers/LayerClearance.cpp) brackets the distance for all 36 cross-layer tetrahedron pairs. The minimum of the lower bounds and the minimum of the upper bounds enclose the gap. It also checks that the two mass centres stay on their original sides.

- For each pair, the largest interval separation on unit axes bounds the distance from below. Use both sets of face normals and the cross products of edge directions, as in [Eberly, §§2 and 4, Eqs. 1–2 and Listing 2](credits.md#geometry-and-numerical-methods).
- Any two occupied points give an upper bound. Test all corner pairs. For skew edges `a + s u` and `b + t v`, set `d = b − a` and `n = u × v`. The perpendicular segment satisfies `d + t v − s u` parallel to `n`. Crossing with each edge and taking the dot product with `n` gives `s = (d × v) · n / |n|²` and `t = (d × u) · n / |n|²`. Use the actual interpolated points only for parameters in [0,1]. An ill-conditioned parameter can lose a candidate, but every accepted pair still lies on the segments within interpolation roundoff.
- For a close vertex facing a triangle or edge, [the S01 exact sphere predicate](matter-sphere.md) tests whether the opposite tetrahedron reaches within one arithmetic allowance of the lower distance bound. A hit supplies that tighter upper bound. This uses [Eberly's point and triangle distance, §§1–2](credits.md#geometry-and-numerical-methods).
- Require a strictly positive lower bound after impact and a subsequent lower bound above the previous upper bound, allowing for rounding on both readings. Loose or inconclusive bounds fail this control.

On macOS arm64 at `dd9bdc81` the initially touching pair opened to 36.3355 µm, then 71.6543 µm. In the 0.5 m gap check the measured pressure impulses on the complete layers had magnitudes 4.58 × 10⁻¹⁶ and 1.41 × 10⁻¹⁵ N·s. The inward gravitational impulse was 3.86684 × 10⁻⁸ N·s per layer and the total energy residual was −1.21 × 10⁻¹³ J.

At `dd9bdc81` the initially separated pair approached to 487.315 µm. The next 1/4,096 s took seven substeps with a total energy residual of +1.11 × 10⁻¹² J. The gap then lay in [130.339, 130.343] µm and after another 1/8,192 s in [256.752, 256.758] µm, rounded outwards. The contact checks passed in both orders. The zero-slip and sliding steps completed for the gas and S04, as did the initially stationary partial face and vertex.

At `38f03df3` the rebound took eight substeps and its total energy residual was −7.10 × 10⁻¹³ J. The next interval gave −3.11 × 10⁻¹³ J. Relative to `dd9bdc81` each measured gap bound changed by less than 10⁻¹² m. These two intervals account for all changes in the 22 printed rows. Running `checkMotionLayers()` alone with the four additional gas cases on this release build took 49.74 s wall time and 47.62 s user CPU, with 15,777,792 bytes peak resident memory.

For the isolated-owner arithmetic change, time only `checkMotionLayers()` using the release objects of the reference target, with no sphere trajectory or build time. The 22 printed measurements were identical at `b4877c31` and `dd9bdc81`. The two runs took 44.12 s and 43.53 s wall time, 41.53 s and 42.78 s user CPU, with 13,025,280 bytes peak resident memory each. The displayed values cover the layers. A separate reading of the shifted S04 pairs showed differences near 2 × 10⁻¹⁶ m/s in relative Y drift, within the derived bound. Single runs on a shared machine do not establish a speed change.

## Error budgets and limits

Use `512 ε` with binary64 ε = 2⁻⁵², or about 1.14 × 10⁻¹³ relative to the uncancelled scale. The fixture has at most 18 tetrahedra, four traces per owner, a few products per trace and two small sums per moment. The 512 factor leaves room for corner reconstruction and summation on these well-conditioned metre-scale tetrahedra. The speed scale is 8 m/s (the largest prescribed speed is √62 m/s), the arm scale is 1 m, and the total impulse scale is 1,500 kg × 8 m/s. Use the sum of absolute owner impulses for pressure cancellation. These are numerical budgets for the stated fixtures.

Every dynamic interval checks the material source of S05, exact owner-by-owner constituent masses, elapsed time, total momentum, angular momentum and centre of mass. Compare the returned energy changes with independent S01 kinetic and internal integrals and the difference of the two S05 potential energies, each counted once. [Mullen et al., Eqs. 3–6, 9 and 11](credits.md#isolated-gravitational-field) give the balance convention. The [layer check](../@simulation/test/motion-reference-layers/LayerDynamics.cpp) allows `512 ε × 8,000 J` for arithmetic (3,000 J kinetic and 4,882.8125 J internal at the start). The [contact check](../@simulation/test/motion-reference-layers/LayerTotals.cpp) uses `512 ε × (U₀ + K₀)` from its opening inventory. For the total residual both add [`layers::relativeEnergyTolerance`](../@simulation/test/motion-reference-layers/LayerChecks.hpp) = 0.001 times `max(|ΔU|, |ΔK|, |ΔW|)` for the interval, with W the S05 potential energy. The [production balance](motion-balance.md#energy-and-work) applies its own `motion::relativeWorkTolerance` to the measured work exchange. S05 supplies the potential values. This check covers their accounting, with force and quadrature accuracy addressed by the [gravity controls](gravity-reference.md).
