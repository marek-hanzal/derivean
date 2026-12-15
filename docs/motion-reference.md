# The first motion of a hot planet

From the repository root, build the two separate CPU studies in release mode. Run one resolution per process to measure its peak resident bytes on macOS.
The equilibrated short study covers 200 and 800 volumes on macOS arm64. The 3,200-volume case and Windows x64 are unmeasured here.

```sh
xmake f -P @app -m release -y
xmake build -P @app -j2 derivean-motion-reference-tests
xmake build -P @app -j2 derivean-planet-reference-tests
for count in 200 800
do
    /usr/bin/time -l .out/engine/derivean-motion-reference-tests "$count"
done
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
[Observation.cpp](../@engine/test/motion-reference/Observation.cpp) constructs its own vertices and matrix. It checks the residual against 10⁻¹² of the largest right-hand side and
integration of a constant field within 10⁻¹⁰. These allow for binary64 roundoff in up to 169 elimination rows followed by sums over the volume rules. This probe assumes joined,
conforming, linear elements at rest. It makes no claim about separate touching bodies.

The initial derivative of B's momentum in newtons is

```text
P = Σ_T p_T ∮_∂T ψ n dA
F = P + Σ_T ∫_T ρ_T ψ g dV
```

The positive pressure sign follows by integrating −∇p against ψ by parts with zero exterior pressure, then integrating the elementwise constant pₜ against ∇ψ. The face mean is the
average of three ψ values. The test also prints the direct integral of ρ **g** over B. The moving coordinate basis redistributes the loads across connected elements. A raw gravitational
integral or an interface impulse alone cannot predict B's acceleration.

[DensitySurface.cpp](../@engine/test/motion-reference/DensitySurface.cpp) pairs triangles by their exact Cartesian vertices and checks opposite sides. For each oriented face, Δρ is the
density inside minus the adjacent density or zero exterior. Integrate ∇ᵧ(1/|**y**−**x**|) over the sources to obtain **g** = −G Σ Δρ **n** ∫ dA/|**y**−**x**|. The sign follows from the
attractive volume integral, including when the probe is inside a source. See [Periyandy and Bevis, equations 1–7 and 9–13](credits.md#gravity-of-one-uniform-tetrahedron).

For each edge use unit tangent **t**, offset **q** from probe to edge, h = |**n**·**q**|, w = **n**·(**q**×**t**), s = **q**·**t**, d = √(h²+w²) and R = √(s²+d²). Fan the oriented
triangle from the projected probe. Integrating the signed area factor w u over 0 ≤ u ≤ 1 with kernel 1/√(h²+u²(w²+s²)) leaves w/(R+h). Substitute s = d sinh v and integrate. Subtract
the endpoint values of

```text
w asinh(s/d) − 2h atan((w/(d+h)) s/(R+d))
```

in edge order and sum. Skip zero-width fans. No production S05 field evaluation enters this prediction.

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
- Spherical shells to the actual facets at uniform layer density measures angular shape.
- Uniform layers to each tetrahedron's own density measures redistribution.
- Projected fine spherical gravity plus the actual projected pressure measures
  the remaining pressure and representation discrepancy. Together these
  five contributions give the unmixed initial acceleration.
- Each mixed prediction minus zero isolates the S08 pressure change on that
  mesh. The fields and mass matrix are identical within each pair.

For a separate inventory diagnostic, difference cumulative mass and internal energy over each fine spherical annulus, divide by its volume and linearly interpolate pressure in radius.
Outside the reference body all three contributions vanish. [Integrate](../@engine/test/motion-reference/Distribution.cpp) over each actual tetrahedron using orders 7 and 15 and report
the last difference. Replacing pressure by that volume mean in the diagnostic holds mass and geometry fixed. It supplies neither an admissible replacement state nor an independent
experiment on hot Fe and Mg₂SiO₄.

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

For each pair require the velocity differences on both steps to agree with the predicted difference within 1% of its tangential magnitude. For each run let e be the norm of the
independent prediction error plus t times the last quadrature change. For speed sum each e and each time refinement change in m/s. For displacement sum t e / 2, the measured time
refinement change in m and 10⁻⁸ m per run for differencing stored coordinates of order 10⁷ m twice. Add the larger observed unmixed norm from 10 s and 5 + 5 s in each quantity, even for
the short mixed comparisons. Require the predicted and both measured tangential signals and both centroid separations to exceed the corresponding sums. This measures resolution of the
discrete contrast. The shared geometry, material law and linear velocity space can introduce larger systematic errors.

[Compare](../@engine/test/motion-reference/CompareSubsteps.cpp) maximum velocity, corner and pressure differences relative to maximum speed, displacement and **pressure change**
from the recovered start on the finer path. Add 10⁻¹⁰ m/s, 10⁻⁸ m and [twice 0.05 Pa](mixture.md#numerical-scope) for the two pressure recoveries. Use 0.001 at 1 s and a separate
1% target on the 10 s root. Production [balance and step limits](motion-balance.md) remain in force. Their local error estimate differs from this endpoint comparison.

[Check](../@engine/test/motion-reference/FirstStep.cpp) the numerical limit for the unmixed 200-volume case. For a single kick from rest the gravitational work W scales as t². Scale the
accepted 10 s work and sum of absolute contributions to the shorter trial. The two stored planetary binding energies have spacing h = 3.60288 × 10¹⁶ J, so the smallest possible residual
is the distance of W to the nearest multiple of h. Allow 128 binary64 epsilons of the absolute sum for scaling and summation. Where the minimum exceeds the 0.001 work budget even with
this margin, require the first trial to fail specifically at gravity work. On `bc537d63` the minima at 1 and 0.5 s are 1.236 × 10¹⁶ and 3.089 × 10¹⁵ J against budgets of 1.877 × 10¹⁵
and 4.692 × 10¹⁴ J. The measured first residuals are −2.367 × 10¹⁶ and +3.089 × 10¹⁵ J. The two admissible unmixed paths cover 10 s. No 1 s rest trajectory enters the comparison.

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

Accumulate ΔU from the individual energy changes and compare |ΔU + ΔK + ΔΩ| with 0.001 times max(Σ|ΔUᵢ|, |ΔK|, |ΔΩ|). This applies the step accuracy budget to changes resolved in the
actual endpoints. Sum these budgets when checking a full history. No fraction of the resting internal or binding energy is allowed to hide a small exchange. A separate diagnostic prints
the change after rounding planet totals.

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
independent gravity quadrature change of 2.024 × 10⁻⁵ m/s². At 10 s the measured unmixed speed was 7.667 × 10⁻⁷ m/s and centroid shift 3.833 µm. The conditional prediction agreed within
1.89 × 10⁻¹² m/s.

At the central probe, owner 3 recovered 150.292408 GPa and contained 2.69832 × 10²⁸ J. Integration of the finer sphere over the same corners gave 152.779307 GPa and 2.75411 × 10²⁸ J.
The predicted V″/V of −1.14 × 10⁻¹¹ s⁻² was smaller than the quadrature change of 2.77 × 10⁻¹⁰ s⁻². With common layer averages on both cuts the two values were −8.707 and +5.794 × 10⁻⁶
s⁻². Diagonals still matter when substituting layer averages.

Seed 42 at 0.01 gave an independent force prediction of (2.70414, 2.70744, 15.39255) × 10¹⁹ N. After 1 s the observed radial, east and north velocities were (+0.00248342, −0.00106942,
+0.00357053) m/s. The prediction missed by 7.637 × 10⁻⁶ m/s, with tangential angle 0.0002454 rad. Each entry below gives the signal followed by the unseeded drift and individual error
contributions combined.

| Interval | Contrast | Tangential speed (m/s) | Centroid displacement (m) |
| ---: | --- | ---: | ---: |
| 1 s | 43−42 at 0.01 | 0.009802 / 0.0000572 | 0.009380 / 0.0000319 |
| 1 s | 43−42 at 0.005 | 0.004902 / 0.0000569 | 0.004689 / 0.0000318 |
| 10 s | 43−42 at 0.01 | 0.098025 / 0.001258 | 0.937953 / 0.004542 |
| 10 s | 43−42 at 0.005 | 0.049024 / 0.000905 | 0.468871 / 0.003659 |
| 10 s | 42 half−zero | 0.018692 / 0.000629 | 0.111967 / 0.002969 |
| 10 s | 42 full−half | 0.018580 / 0.000773 | 0.111972 / 0.003328 |

The global velocity discrepancies after 10 s were 0.37–0.51% of maximum speed, above 0.1%. Across the 1 s cases they were below 0.006%. All runs passed the independent balances,
spending at most 3.48% of any energy budget. On a shared macOS arm64 host the study took 88.40 s elapsed, 87.29 s user CPU and 11,419,648 resident bytes. Isolated S05 calls took 0.705
and 1.053 CPU seconds for the first and second seed-42 seconds at full amplitude, compared with 0.781 and 1.092 for complete steps and 1.521 and 1.883 for their refined counterparts.
See [the production graph](planet-reference.md#equilibrated-200-volume-planet) for the corresponding 50 and 600 s diagnostics.

On `8dbff962` the opposite site at depth 2,079,872.572 m was in owner 112. Its 43−42 tangential accelerations were 0.005860 and 0.002931 m/s² at 0.01 and 0.005,
against 0.00005624 and 0.00005604 m/s² of error and drift. Unmixed pressure changed by up to 133.988 Pa over 10 s, with a 0.470 Pa refinement difference.
Seed 42 at 0.01 gave 26,450 and 1.347 Pa at 1 s. The two-site study took 75.32 s elapsed and 11,075,584 resident bytes.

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

Before vertex equilibration, `1184f7f7` over `980a9e2e` gave unmixed speeds at 1 s of 0.13664 and 0.07330 m/s on 200 and 800 volumes. The full-strength 43−42 differences were 0.018167 and 0.030530 m/s.
The two studies used 81.54 and 365.48 s elapsed and 7,929,856 and 17,285,120 resident bytes. See [the paired histories](planet-reference.md#four-shell-redistribution-before-vertex-equilibration).

## Before redistributing the initial inventory

The baseline motion study is `d555cf50` over `d9fb4ded` and the S07 header only. The graph study with separate rejection diagnostics is `33d8f6b0` over `317d6d0a`. Both use the old
inventory. The primary owner 100 on 200 volumes held 3.6170366698 × 10²² kg. At the primary position the four-shell radius error was −34,735.5 m, separate from the angular errors
−340,547.8 and −100,003.4 m along this ray. The 4, 8, 16 and 32 shell reference runs gave maximum field errors 0.32291, 0.13383, 0.03150 and 0.00880 m/s². Radius error was nonmonotone
between 8 and 16 shells. Both angular resolutions gave the same local radial field error of 0.12144 m/s².

| Initial volumes | Owner | Point shape error m/s² | Unmixed acceleration m/s² | 43−42 speed at 0.01 / 0.005 m/s | Change on halving step m/s |
|---|---|---|---|---|---|
| 200 | 100 | 0.10883 | 1.633 | 0.016996 / 0.008497 | 4.39 × 10⁻⁷ / 2.19 × 10⁻⁷ |
| 800 | 403 | 0.01793 | 0.941 | 0.026713 / 0.013357 | 5.51 × 10⁻⁷ / 2.76 × 10⁻⁷ |

At 200, owner 3 held 3.96589 × 10²¹ kg and 2.66835 × 10²⁸ J versus 3.99841 × 10²¹ kg and 2.77109 × 10²⁸ J integrated over those exact corners. Pressure was 148.540 versus 153.159 GPa.
The pressure part of V″/V changed from −3.322 to +5.260 × 10⁻⁶ s⁻² when substituting the fine sphere's means. With production pressure, reversing the cuts changed total V″/V from −8.413
to +6.117 × 10⁻⁶ s⁻². The gravity term changed by only −0.0124 × 10⁻⁶ s⁻². At 800 the same point was in owner 15 with −1.898 × 10⁻⁶ s⁻² while owner 30 reached −8.977 × 10⁻⁶ s⁻². Mixing
seed 42 changed owner 3 at 200 to −8.423 × 10⁻⁶ s⁻². The fastest corners were on the surface at 15.99 and 15.16 m/s after 1 s.

The early seed-42 probe at `588e5bbf` reached the 170 GPa S04 limit at 110.842439 s. It used different subdivisions. To distinguish an earlier out-of-domain trial from the final S03
rejection, run the pre-correction graph at `33d8f6b0` with `200 100 zero` and `200 100 42` separately. The last column starts from the same accepted 100 s sample and calls the motion
solver directly, without S03 adaptation.

| Mixing | Owner 3 V/V₀ at 100 s | Pressure GPa | S03 exhausted subdivision at s | Direct S04 failure at s |
|---|---|---|---|---|
| Zero | 0.96804843 | 167.012 | 110.870999 | 110.869092 |
| Seed 42 | 0.96803848 | 167.049 | 110.742551 | 110.740646 |

In each case S03 retained the failed S04 trial at owner 3. It ultimately exhausted subdivision in the pressure work check with a step of order 10⁻¹⁶ s. Only 100 s were published. The
direct step reported no material solution up to 170 GPa. Shorter roots allow earlier observation but cannot restore the missing pressure support. Rejection times identify numerical
trials and cannot date an exact continuum crossing.
