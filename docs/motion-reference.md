# The first motion of a hot planet

Run the two release studies separately to measure peak resident bytes. The two-site study covers 200 and 800 volumes on macOS arm64. Windows x64 remains unmeasured.

```sh
xmake f -P @app -m release -y
xmake build -P @app -j2 derivean-motion-reference-tests
xmake build -P @app -j2 derivean-planet-reference-tests
/usr/bin/time -l .out/engine/derivean-motion-reference-tests 200
/usr/bin/time -l .out/engine/derivean-motion-reference-tests 800
/usr/bin/time -l .out/engine/derivean-planet-reference-tests 200 10
.out/engine/derivean-planet-reference-tests 200 100 pair
```

[The first study](../@engine/test/motion-reference/MotionReferenceMain.cpp) chooses the first noncentral interior [S09f probe](planet-reference.md#reference-and-geometry) before looking
at the seeds. At (−2,496,000, 1,872,000, 2,340,000) m the radius is 3,900 km. The oblique ray defines outward **r**, east along **z** × **r** and north along **r** × **east**, all
normalized. Measure the momentum of the entire tetrahedron strictly containing this position at time zero. Follow that material through the step. The representative position is its mass
centroid, which can differ between resolutions. A point speed at the probe would answer a different question.

Use independent four-shell planets with 20 and 80 surface triangles, the [S07 inputs](initial-planet.md), S04 material, no empty margin and two workers including the caller. Initialize
through S07 and S08 at revision 1. Both zero-amplitude seeds must reproduce S07 exactly. Every mixed case must preserve each mass and support, begin at rest and actually change
composition. [Print the predictions](../@engine/test/motion-reference/Predict.cpp) for both seeds at full and half amplitude before calling the motion solver. S08 changes composition
and redistributes internal energy together. These controls cannot isolate a composition derivative at fixed temperature or energy.

## Independent initial load

Use the [Euler momentum equation](credits.md#isolated-gravitational-field) and the [kinematic mass matrix](credits.md#planetary-motion) of Dobrev, Kolev and Rieben, equations 3.6–3.10
and 3.14–3.17. On this connected initial mesh, linear shape functions Nᵢ share a vertex value. Integrating Nᵢ Nⱼ over a uniform tetrahedron T gives local mass entries mₜ (1 + δᵢⱼ) / 20.
The integral of Nᵢ alone gives mₜ / 4. For target B solve M ψ = b by dense elimination with bᵢ = mᵦ / 4 at its four corners and zero elsewhere. Symmetry gives bᵀ M⁻¹ f = ψᵀ f.
[Observation.cpp](../@engine/test/motion-reference/Observation.cpp) assembles the connected mesh at rest and checks residuals within 10⁻¹² of the largest right-hand side.
The 10⁻¹⁰ tolerance on a constant field also accounts for quadrature sums after up to 169 elimination rows.

The pressure load is P = Σₜ pₜ ∮∂T ψ **n** dA. The initial momentum derivative in N is F = P + Σₜ ∫ₜ ρₜ ψ **g** dV.
Integrate −∇p against ψ by parts at zero exterior pressure, then elementwise pₜ against ∇ψ. The face mean averages three ψ values.
The test also prints ∫ᵦ ρ **g** dV. The shared coordinates redistribute the loads, so this integral alone cannot predict B's acceleration.

[DensitySurface.cpp](../@engine/test/motion-reference/DensitySurface.cpp) pairs triangles by their exact Cartesian vertices and checks opposite sides. For each oriented face, Δρ is the
density inside minus the adjacent density or zero exterior. Integrate ∇ᵧ(1/|**y**−**x**|) over the sources to obtain **g** = −G Σ Δρ **n** ∫ dA/|**y**−**x**|. The sign follows from the
attractive volume integral, including when the probe is inside a source. See [Periyandy and Bevis, equations 1–7 and 9–13](credits.md#gravity-of-one-uniform-tetrahedron).

For each edge use unit tangent **t**, offset **q** from probe to edge, h = |**n**·**q**|, w = **n**·(**q**×**t**), s = **q**·**t**, d = √(h²+w²) and R = √(s²+d²). Fan the oriented
triangle from the projected probe. Integrating the signed area factor w u over 0 ≤ u ≤ 1 with kernel 1/√(h²+u²(w²+s²)) leaves w/(R+h). Substitute s = d sinh v and integrate. Subtract
the endpoint values of w asinh(s/d) − 2h atan((w/(d+h)) s/(R+d)) in edge order and sum. Skip zero-width fans. No production S05 evaluation enters this field.

[VolumeRule.hpp](../@engine/test/motion-reference/VolumeRule.hpp) uses [Gauss–Legendre nodes and weights](credits.md#gravity-across-a-prescribed-displacement) from
[Boost.Math](credits.md#spherical-gravity-controls) on three unit intervals. With f = (1−a)(1−b), barycentric coordinates are (a, (1−a)b, fc, f(1−c)), normalized Jacobian 6(1−a)f.
Compare orders 3, 5 and 7 per axis. The final change in projected gravity must contract by at least two and be ≤10⁻⁴ m/s², one tenth of the field reporting unit of [the spherical
study](planet-reference.md). This is a numerical resolution check, with no polynomial exactness claim for the gravity kernel.

A second, conditional calculation applies ψ to the actual initial S05 gravitational corner loads. This changes only the gravity input of the test. Its agreement with the single step
must be within 10⁻¹⁰ m/s in Euclidean norm, an absolute scale of 10⁻¹¹ relative to individual pressure and gravity speeds of order 10 m/s after 1 s. This isolates integration and
momentum transfer near rest where the independent gravity quadrature may have larger absolute error. It cannot validate S05 itself.

## Separating the errors

Use the [pressure-coordinate reference](initial-reference.md), with [Seager et al. equations 1–3](credits.md#hydrostatic-equilibrium), [Ralston equations
4.10–4.11](credits.md#hydrostatic-controls) and [Newton I.XII, LXX–LXXI and LXXIV](credits.md#spherical-gravity-controls). Solve for total mass and p(R) = 0. Between tabulated radii
interpolate enclosed mass in r³. At 512 fixed radii the maximum change from 512 to 1,024 subdivisions is 4.54 × 10⁻⁵ m/s². The reference gives R = 6,330,314.416 m and central pressure
160.080732 GPa. This tests discretization conditional on [S04](motion-state.md), including its phase choices and limits.

Compare the following fields at the fixed point and through the same linear observation of the original masses. Preserve vector signs when combining terms. Following [the equilibrium
and initialization controls](credits.md#motion-controls), difference nearby initial states only in the test. Entropy is no longer uniform after redistribution by S08, and the
gravitational potential changes in time. No equilibrium load is subtracted during evolution. Norms need not add.

- Finer spherical profile to the nominal S07 uniform spherical shells measures radial error.
- Changing the shell radii to those enclosing the actual layer volumes isolates radial expansion or contraction.
- Compare facets to spheres at uniform layer density for shape. Then change each tetrahedron to its own density for redistribution.
- Fine spherical gravity plus actual pressure, both projected, measures the remaining discrepancy. These five contributions sum to the unmixed acceleration.
- Each mixed prediction minus zero isolates the S08 pressure change on that mesh. The fields and mass matrix are identical within each pair.

For a separate inventory diagnostic, difference cumulative mass and internal energy over each fine spherical annulus, divide by its volume and linearly interpolate pressure in radius.
Outside the reference body all three contributions vanish. [Integrate](../@engine/test/motion-reference/Distribution.cpp) over each actual tetrahedron using orders 7 and 15 and report
the last difference. Substituting mean pressure holds mass and geometry fixed. This diagnostic cannot replace S04 or validate the hot mixture.

At (−959,691, −366,569, 0) m, the follow-up probe for the old central compression, V″/V = div **a** at rest by the determinant derivative. Use ∂Nᵢ/∂xⱼ in place of 1/4 in three
observation solves and sum the diagonal. Compare orders 3 and 5 and the observed single kick within 10⁻⁸ s⁻², equivalent to 5 × 10⁻⁹ of initial volume over 1 s at leading order.
[Reverse the internal cuts](../@engine/test/motion-reference/Compression.cpp) by reversing the ray order of each triangular frustum. For this sensitivity pair use common volume-mean
pressure and density per layer in both cases. This keeps every interface, the initial central tetrahedron and the spatial loads fixed while changing the basis. Actual unequal subvolumes
would move density jumps under such a recut. These comparisons never modify the production forces or the committed inventory.

## First step and numerical resolution

[Measure](../@engine/test/motion-reference/CheckEvolution.cpp) an actual 10 s root on all five initial states without spatial adaptation. Also run 1 s on the four mixed states, and a
second 1 s interval starting on the moving seed-42 planet at full strength. Cap each repeat at 0.55 of the shortest observed step and check that every substep is shorter. From rest, the
midpoint position predictor is unchanged. For a single kick from rest of length t expect Δ**p** = **F** t and centroid displacement **F** t²/(2m). Compare the impulse per kilogram with
the independent prediction within t times 10⁻⁴ m/s² plus t times the last gravity quadrature change. Check the recorded impulse sum against momentum to 10⁻¹⁰ m/s per unit mass. Use
absolute vector errors near rest and report total and tangential angles for the mixed cases.

Require a single kick from rest at 1 s and for the unmixed 10 s step. A mixed 10 s root can subdivide. Its accumulated impulse samples evolving forces.
For this case retain the comparison to the initial derivative over 10 s and the same refinement and signal checks. Include the distance between measured displacement
and the conditional constant-load estimate in place of its 10⁻⁸ m roundoff floor whenever larger. The 10⁻¹⁰ m/s conditional equality applies to a single kick.

For each run set e = independent velocity prediction error plus t times the last gravity quadrature change. Sum e and time refinement changes for velocity.
For displacement sum t e / 2, time refinement changes and 10⁻⁸ m per run. Include the larger unseeded norm from 10 and 5 + 5 s in each quantity. Predicted and measured
tangential signals and both centroid separations must exceed these sums. Require both velocity differences to agree with the prediction within 1% of its tangential magnitude.

[Compare](../@engine/test/motion-reference/CompareSubsteps.cpp) maximum velocity, corner and pressure differences relative to maximum speed, displacement and **pressure change**
from the recovered start on the finer path. Add 10⁻¹⁰ m/s, 10⁻⁸ m and [twice 0.05 Pa](mixture.md#numerical-scope). Use 0.001 at 1 s and a separate 1% target on the 10 s root.
A missed target fails the coarse result. At 10 s diagnose a further refinement independently. Require a positive change, the same 1% accuracy and a twofold contraction within 0.1 Pa.

### Estimating the pressure increment before acceptance

For the [S10 step](motion-law.md#one-private-substep), the endpoint position is x + hv + h²aₘ/2. With two half steps it is x + hv + h²(3aₗ + aᵣ)/8.
Here aₘ, aₗ, aᵣ use predictors x + hv/2, x + hv/4 and x + 3hv/4 + h²aₗ/4, respectively. Linearize acceleration with respect to displacement, including isentropic pressure.
Replace aₗ by aₘ only in the last predictor's h² term, changing the endpoint by O(h⁵) for smooth linear response. Then aₗ ≈ (a₀ + aₘ)/2 and aᵣ ≈ (aₘ + a₁)/2.
This gives δx ≈ h²(3a₀ − 4aₘ + a₁)/16 in m. At rest aₘ = a₀. Uniform translation and spatially constant accelerations cancel from the divergence.
At fixed mass δρ = −ρ div δx. [Benjelloun, Table 1](credits.md#equilibrium-of-condensed-mixtures) gives c² = (∂p/∂ρ)ₛ. [PressureChange.cpp](../@simulation/src/planet-motion-stage/fn/PressureChange.cpp)
estimates |δp| by ρ c² |div δx| in Pa, using initial tetrahedral gradients. Within each connected body retry if its maximum exceeds 10 ε max|p₁−p₀| + 0.1 Pa.
With ε = 0.001 this allocates one fewer significant digit to the increment than to work. Skip bodies with changed face neighbours or unilateral acceleration reactions at any stage.
Keep [pressure work and reversal](motion-work.md) checks everywhere. Nonlinear geometry, thermal work, phase changes and changing force directions can limit this estimate.
[PressureResolution.cpp](../@engine/test/motion-reference/PressureResolution.cpp) tests a unit edge responding as x″ = −16x, with bulk modulus 6 MPa. At 0.01 m from rest
over 0.0998 s the split difference is 47.617 Pa. The coarse threshold is 47.908 Pa and the finer one 47.432 Pa. Only the independent rerun checks the requested finer scale.
[PressureBodies.cpp](../@engine/test/motion-reference/PressureBodies.cpp) uses regular tetrahedra at S04's 27.246 GPa and 3500 K. At fixed density, balance 3pV ∝ L³ against
−Ω ∝ L⁵. At +0.25% in L the `8191242e` check skipped refinement at 200 s with a copy 10⁹ m away (2.207% error). With production `dd9bdc81` and test `fc767dc5`,
one body and a gravitating pair took two steps in 200 s. Differences against four steps at +0.01%, +0.1% and +0.25% in L were 0.535%, 0.533% and 0.531%.

[Check](../@engine/test/motion-reference/FirstStep.cpp) the numerical limit for the unmixed 200-volume case. For a single kick from rest the gravitational work W scales as t². Scale the
accepted 10 s work and sum of absolute contributions to the shorter trial. The two stored planetary binding energies have spacing h = 3.60288 × 10¹⁶ J, so the smallest possible residual
is the distance of W to the nearest multiple of h. Allow 128 binary64 epsilons of the absolute sum for scaling and summation. Where the minimum exceeds the 0.001 work budget even with
this margin, require the first trial to fail specifically at gravity work. On `bc537d63` the minima at 1 and 0.5 s are 1.236 × 10¹⁶ and 3.089 × 10¹⁵ J against budgets of 1.877 × 10¹⁵
and 4.692 × 10¹⁴ J. The measured first residuals are −2.367 × 10¹⁶ and +3.089 × 10¹⁵ J. The two admissible unmixed paths cover 10 s. This limit also precludes claiming arbitrary short Day Time coverage.

[Repeat the initial prediction](../@engine/test/motion-reference/DepthResponse.cpp) on the opposite ray. Subtract the primary radial depth from that ray's last occupied
radius. Solve a second dual and integrate it at the same quadrature nodes. The two outward normals have opposite signs but identical tangent planes.
Divide each first impulse by mass and its own duration to compare accelerations. Use the mixed 1 s and unmixed 10 s kicks and their refinements. Require each full and half
contrast to point along the corresponding predicted change within 1% of its tangential magnitude. At both sites check positive full–half dot products in 3D and in the tangent
plane. The norm decrease must exceed the summed errors of both changes, including the unmixed uncertainty twice. This ordering tests the initial loads only.

## Independent inventory

[Conservation.hpp](../@engine/test/motion-reference/Conservation.hpp) uses conserved components, momentum, its affine gradient, the corners and S05 endpoint potential energies. The
energy allowance is independent of the motion report. Require fixed constituent arrays, unchanged owner count and uniform component densities. With offsets **d**ᵢ from the centroid, the
position covariance is Σ **d**ᵢ **d**ᵢᵀ / 20 by [Powell and Abel, equation 3.3](credits.md#geometry-and-numerical-methods). For momentum density **j** set **q**ᵢ = V (∇**j**) **d**ᵢ.
Add Σ|**q**ᵢ|²/(40m) to bulk kinetic energy and Σ **d**ᵢ × **q**ᵢ / 20 to the moment of bulk momentum. This independent quadratic integral uses no production kinetic reduction.

Accumulate ΔU from the individual energy changes and compare |ΔU + ΔK + ΔΩ| with 0.001 times max(Σ|ΔUᵢ|, |ΔK|, |ΔΩ|). Sum these budgets over the full history.

Use the S09 10⁻¹⁰ relative conservation budget on a characteristic gravitational impulse |Ω₀| t/R and its moment |Ω₀| t. The inverse-distance potential gives |Ω₀| as the magnitude of
the gravitational virial. R is the largest corner radius at either endpoint. Limit the center error after subtracting the opening momentum transport to 128 binary64 epsilons times R for
corner storage, centroid formation and compensated reduction of both mass moments. Apply the limits to both independent values and reported residuals. The [graph
study](planet-reference.md#inventory-and-forces) also checks each root and the entire history with the same sums.

## Equilibrated 200-volume result

Require the five Fe mass fractions at the chosen site to differ pairwise by more than 64 binary64 epsilons. This allows for the two-component sum, division and
differencing at the same precision used for the inventory checks. On 200 volumes the unmixed value was 0.3. Seed 42 and 43 changed it by −0.000367670 and
+0.000151276 at 0.01, and −0.000183835 and +0.000075638 at 0.005. This is a numerical resolution check on the prescribed initial exchange.

With `bc537d63`, the chosen owner 100 held 3.54676026 × 10²² kg in 6.57167748 × 10¹⁸ m³ at 76.579510 GPa. Seed 42 at 0.01 raised this to 76.654247 GPa. Over the initial cases S04
recovered 14.640159 to 160.863189 GPa. The highest value in the initial and measured endpoint samples was at owner 14, with 9.137 GPa remaining below the 170 GPa ceiling. This measures
available table range. It gives no validation of high-pressure phase choices.

At the point, the norms of the nominal radial, occupied-volume, facet and density terms were 0.098256, 0.002696, 0.145627 and 0.121094 m/s². Through the momentum observation they were
0.119500, 0.003119, 0.061503 and 0.093825 m/s². The pressure plus continuous spherical gravity term had magnitude 0.102796 m/s². Their vector sum in the unmixed case is below the
gravity quadrature change of 2.024 × 10⁻⁵ m/s². At 10 s the unmixed speed was 7.667 × 10⁻⁷ m/s, shift 3.833 µm and conditional error ≤1.89 × 10⁻¹² m/s.

At the central probe, owner 3 recovered 150.292408 GPa and contained 2.69832 × 10²⁸ J. Integration of the finer sphere over the same corners gave 152.779307 GPa and 2.75411 × 10²⁸ J.
V″/V was −1.14 × 10⁻¹¹ s⁻² against 2.77 × 10⁻¹⁰ s⁻² of quadrature change. Common layer averages on the two cuts gave −8.707 and +5.794 × 10⁻⁶ s⁻².

Seed 42 at 0.01 gave an independent force prediction of (2.70414, 2.70744, 15.39255) × 10¹⁹ N. After 1 s the observed radial, east and north velocities were (+0.00248342, −0.00106942,
+0.00357053) m/s. The error was 7.637 × 10⁻⁶ m/s, tangent angle 0.0002454 rad. Entries give the signal followed by the combined control drift and errors.

| Interval | Contrast | Tangential speed (m/s) | Centroid displacement (m) |
| ---: | --- | ---: | ---: |
| 1 s | 43−42 at 0.01 | 0.009802 / 0.0000572 | 0.009380 / 0.0000319 |
| 1 s | 43−42 at 0.005 | 0.004902 / 0.0000569 | 0.004689 / 0.0000318 |
| 10 s | 43−42 at 0.01 | 0.098025 / 0.001258 | 0.937953 / 0.004542 |
| 10 s | 43−42 at 0.005 | 0.049024 / 0.000905 | 0.468871 / 0.003659 |
| 10 s | 42 half−zero | 0.018692 / 0.000629 | 0.111967 / 0.002969 |
| 10 s | 42 full−half | 0.018580 / 0.000773 | 0.111972 / 0.003328 |

Global velocity discrepancies were 0.37–0.51% after 10 s and below 0.006% after 1 s. The largest energy budget share used was 3.48%. For 50 and 600 s see [S03](planet-reference.md#equilibrated-200-volume-planet).
The run took 88.40 s elapsed, 87.29 s user CPU and 11,419,648 resident bytes. For the first two seed-42 seconds S05 took 0.705 and 1.053 CPU seconds, complete steps
0.781 and 1.092 and refined steps 1.521 and 1.883.

With production `8dbff962` and tests `1d1a12d3`, opposite owner 112 at depth 2,079,872.572 m had 43−42 tangential accelerations 0.005860 and 0.002931 m/s² at 0.01 and 0.005,
against 0.00005624 and 0.00005604 m/s² of error and drift. Unmixed pressure changed by up to 133.988 Pa over 10 s, with a 0.470 Pa refinement difference.
Seed 42 at 0.01 gave 26,450 and 1.347 Pa at 1 s. The two-site study took 75.32 s elapsed, 83.75 s user CPU and 11,075,584 resident bytes.
With `dd9bdc81` and tests `fc767dc5`, five starts, 36 linear cases and six S04 body runs passed in 80.14 s elapsed, 84.73 s user CPU and 11,747,328 resident bytes.

## Equilibrated 800-volume result

On `bc537d63`, owner 403 contained the fixed point. Its 9.98538 × 10²¹ kg occupied 1.83751 × 10¹⁸ m³, with centroid (−2,521,617, 2,266,612, 2,118,188) m.
The nominal spherical solution stayed fixed and the occupied equivalent radius increased by 783.41 m to 6,307,880.99 m. The point contributions in the same order as for
200 volumes were 0.098256, 0.001217, 0.084623 and 0.101075 m/s². Through the momentum observation they were 0.121343, 0.001222, 0.071319 and 0.097566 m/s².
Pressure plus continuous gravity gave 0.071274 m/s². At the central probe, owner 15, the control V″/V was below the quadrature change of 7.23 × 10⁻¹⁰ s⁻².
Common layer averages on the two cuts gave −1.221 and +2.809 × 10⁻⁶ s⁻².

At full amplitude seeds 42 and 43 changed the local Fe fraction by −0.000171627 and −0.000017511. At half strength the changes were −0.000085814 and −0.000008756.
The sign for seed 43 is opposite to the one at 200 volumes. The two owners integrate different regions surrounding the probe.
Initial pressure ranged from 13.03197 to 165.08336 GPa, leaving 4.917 GPa of margin. Seed 42 at 0.01 changed site pressure from 79.58289 to 79.61916 GPa.
The predicted force was (−1.15799, 8.57474, 1.45806) × 10¹⁹ N. After 1 s the observed radial, east and north velocities were (+0.00574107, −0.00617650, −0.00247975) m/s.
The error was 2.626 × 10⁻⁶ m/s against a quadrature change of 7.629 × 10⁻⁶ m/s² over 1 s. The tangent angle was 0.0001617 rad. The north component changes sign across grids.
These observations resolve the prescribed exchange in each discrete body. They do not establish spatial convergence of a continuum velocity.

After 1 s the 43−42 tangential signals at 0.01 and 0.005 were 0.029488 and 0.014747 m/s against 0.00002496 and 0.00002456 m/s of drift plus errors.
Centroid separations were 14.946 and 7.474 mm against 0.02866 and 0.02856 mm. Both paths from the moving full-strength seed-42 state reached 2 s.
The 10 s unmixed speed was 3.636 × 10⁻⁶ m/s with a conditional prediction error of 1.32 × 10⁻¹² m/s and a shift of 18.18 µm. The 50 and 600 s graph studies cover 200 volumes only.

On `bc537d63` both full-amplitude 10 s roots split into two 5 s kicks, checked against four of 2.5 s. The unmixed and half-amplitude cases used 10 s and 5 + 5 s.
The 43−42 tangential speeds predicted at 10 s were 0.294878 and 0.147467 m/s against 0.001183 and 0.000618 m/s of drift plus errors. The largest endpoint pressure was 165.08361 GPa.
The single-site process took 631.61 s elapsed, 730.88 s user CPU and 34,062,336 resident bytes. For seed 42 the first and second seconds took 4.050 and 6.043 CPU seconds,
with separate S05 measurements of 3.993 and 5.830 CPU seconds for the same inputs. The fields and index used 304,304 bytes.

With production `8dbff962` and tests `1d1a12d3`, opposite owner 451 at depth 2,352,708.992 m gave 43−42 tangential accelerations 0.016347 and 0.008181 m/s² against 0.00002168 and 0.00002127 m/s².
Unmixed pressure differences reached 2.441 Pa against 275.787 Pa of change. Seed 43 at 0.005 **missed the 1% pressure target** at 10 s. The 10 versus 5 + 5 s discrepancy was
64,483 Pa over 5,877,545 Pa (1.097%) at owner 212. The 5 versus 2.5 s comparison at the same endpoint gave 15,653 Pa over 5,861,892 Pa (0.267%). The two-site run with this
extra refinement (`c32bd313`) took 550.59 s elapsed, 701.47 s user CPU and 32,129,024 resident bytes. Only the finer pair qualified. Test `f3f180de` rejects the coarse result.
Owner 299 permitted 10.8838 s and the largest [local indicator](motion-work.md) was 0.00019083 at 224, below 0.001. At 212 the pressure quadrature indicator was 0.00002136
relative to 139.061 GPa. The linearized estimate above yielded 64,504 Pa at 212. At rest without mixing it gave 0.471 Pa on 200 and 2.441 Pa on 800 volumes.

With `8191242e` all five starts passed in 540.08 s elapsed, 692.15 s user CPU and 29,474,816 resident bytes. At 10 s the half-strength 43−42 tangential signal of
0.147467 m/s exceeded 0.000696 m/s of drift plus errors. On both `8191242e` and `f19b686b`, seed 43 at 0.005 rejected the 10 s trial and took two 5 s steps.
Their pressure discrepancy against four 2.5 s steps was 15,652.82 Pa over 5,861,891.97 Pa (0.267%). The single-case repeat on `f19b686b` with one worker
took 81.24 s elapsed, 80.66 s user CPU and 20,824,064 resident bytes including initialization.

## Two 3,200-volume starts

At `f19b686b` follow [S07 continuation](initial-equilibrium.md) from the unmixed `a507b894` four-shell solve. Recompute projection, require all 3,200 masses bitwise equal,
restore corners and internal energy, recover isentropes and verify S07. Apply seed 42 and run 10 s with one worker. At 0.01, three steps with one retry moved corner 3 of
owner 706 by 4.440527 m. S04 spanned 13.259–162.181 GPa. Independent energy residual was −6.99 × 10¹⁷ J against 8.26 × 10²² J, with unchanged component masses.
Including restoration, this took 124.42 s elapsed, 122.75 s user CPU and 34,160,640 resident bytes. At zero mixing the first 5 s trial failed pressure work at owner 715.
The stored ΔV was −64.702 m³ at a resolution of 104.190 m³. Repeating with `594bea0f` step resolution gave the same failure. No two-site or refinement claim follows for this grid.

## Earlier initial inventories

Before vertex equilibration [study `1184f7f7`](planet-reference.md#four-shell-redistribution-before-vertex-equilibration) gave unmixed speeds 0.13664 and 0.07330 m/s after 1 s.
Before redistribution `d555cf50` over `d9fb4ded` plus the S07 header and `33d8f6b0` over `317d6d0a` used 3.6170366698 × 10²² kg at owner 100 of 200. Radius error was
−34,735.5 m and angular offsets −340,547.8 and −100,003.4 m on this ray, with local radial field error 0.12144 m/s² on both grids.

| Initial volumes | Owner | Point shape error m/s² | Unmixed acceleration m/s² | 43−42 speed at 0.01 / 0.005 m/s | Change on halving step m/s |
|---|---|---|---|---|---|
| 200 | 100 | 0.10883 | 1.633 | 0.016996 / 0.008497 | 4.39 × 10⁻⁷ / 2.19 × 10⁻⁷ |
| 800 | 403 | 0.01793 | 0.941 | 0.026713 / 0.013357 | 5.51 × 10⁻⁷ / 2.76 × 10⁻⁷ |

At 200, owner 3 held 3.96589 × 10²¹ kg and 2.66835 × 10²⁸ J versus 3.99841 × 10²¹ kg and 2.77109 × 10²⁸ J integrated over those exact corners. Pressure was 148.540 versus 153.159 GPa.
The pressure part of V″/V changed from −3.322 to +5.260 × 10⁻⁶ s⁻² when substituting the fine sphere's means. With production pressure, reversing the cuts changed total V″/V from −8.413
to +6.117 × 10⁻⁶ s⁻². The gravity term changed by only −0.0124 × 10⁻⁶ s⁻². At 800 the same point was in owner 15 with −1.898 × 10⁻⁶ s⁻² while owner 30 reached −8.977 × 10⁻⁶ s⁻². Mixing
seed 42 changed owner 3 at 200 to −8.423 × 10⁻⁶ s⁻². The fastest corners were on the surface at 15.99 and 15.16 m/s after 1 s.

An early seed-42 run at `588e5bbf` with different subdivision reached the 170 GPa S04 limit at 110.842439 s. At `33d8f6b0` run `200 100 zero` and `200 100 42` separately.
The final column calls the motion solver directly from the accepted 100 s sample without S03 adaptation.

| Mixing | Owner 3 V/V₀ at 100 s | Pressure GPa | S03 exhausted subdivision at s | Direct S04 failure at s |
|---|---|---|---|---|
| Zero | 0.96804843 | 167.012 | 110.870999 | 110.869092 |
| Seed 42 | 0.96803848 | 167.049 | 110.742551 | 110.740646 |

S03 retained the failed S04 trial at owner 3 and exhausted subdivision in pressure work near a step of 10⁻¹⁶ s. Only 100 s were published. The direct step found no material solution
up to 170 GPa. Shorter roots cannot restore pressure support. Rejection times identify numerical trials and cannot date an exact continuum crossing.
