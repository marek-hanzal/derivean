# The first motion of a hot planet

From the repository root, build the two separate CPU studies in release mode. Run one resolution per process to measure its peak resident bytes on
macOS.

```sh
xmake f -P @app -m release -y
xmake build -P @app -j2 derivean-motion-reference-tests
xmake build -P @app -j2 derivean-planet-reference-tests
for count in 200 800
do
    /usr/bin/time -l .out/engine/derivean-motion-reference-tests "$count"
    /usr/bin/time -l .out/engine/derivean-planet-reference-tests "$count" 10
done
.out/engine/derivean-planet-reference-tests 200 100 pair
```

[The first study](../@engine/test/motion-reference/MotionReferenceMain.cpp) chooses the first noncentral interior [S09f
probe](planet-reference.md#reference-and-geometry) before looking at the seeds. At (−2,496,000, 1,872,000, 2,340,000) m the radius is 3,900 km.
The oblique ray defines outward **r**, east along **z** × **r** and north along **r** × **east**, all normalized. Measure the momentum of the
entire tetrahedron strictly containing this position at time zero. Follow that material through the step. The representative position is its mass
centroid, which can differ between resolutions. A point speed at the probe would answer a different question.

Use independent four-shell planets with 20 and 80 surface triangles, the [S07 inputs](initial-planet.md), S04 material, no empty margin and two
workers including the caller. Initialize through S07 and S08 at revision 1. Both zero-amplitude seeds must reproduce S07 exactly. Every mixed case
must preserve each mass and support, begin at rest and actually change composition. [Print the
predictions](../@engine/test/motion-reference/Predict.cpp) for both seeds at full and half amplitude before calling the motion solver. S08 changes
composition and redistributes internal energy together. These controls cannot isolate a composition derivative at fixed temperature or energy.

## Independent initial load

Use the [Euler momentum equation](credits.md#isolated-gravitational-field) and the [kinematic mass matrix](credits.md#planetary-motion) of Dobrev,
Kolev and Rieben, equations 3.6–3.10 and 3.14–3.17. On this connected initial mesh, linear shape functions Nᵢ share a vertex value. Integrating Nᵢ
Nⱼ over a uniform tetrahedron T gives local mass entries mₜ (1 + δᵢⱼ) / 20. The integral of Nᵢ alone gives mₜ / 4. For target B solve M ψ = b by
dense elimination with bᵢ = mᵦ / 4 at its four corners and zero elsewhere. Symmetry gives bᵀ M⁻¹ f = ψᵀ f.
[Observation.cpp](../@engine/test/motion-reference/Observation.cpp) constructs its own vertices and matrix. It checks the residual against 10⁻¹²
of the largest right-hand side and integration of a constant field within 10⁻¹⁰. These allow for binary64 roundoff in up to 169 elimination rows
followed by sums over the volume rules. This probe assumes joined, conforming, linear elements at rest. It makes no claim about separate touching
bodies.

The initial derivative of B's momentum in newtons is

```text
P = Σ_T p_T ∮_∂T ψ n dA
F = P + Σ_T ∫_T ρ_T ψ g dV
```

The positive pressure sign follows by integrating −∇p against ψ by parts with zero exterior pressure, then integrating the elementwise constant pₜ
against ∇ψ. The face mean is the average of three ψ values. The test also prints the direct integral of ρ **g** over B. The moving coordinate
basis redistributes the loads across connected elements. A raw gravitational integral or an interface impulse alone cannot predict B's
acceleration.

[DensitySurface.cpp](../@engine/test/motion-reference/DensitySurface.cpp) pairs triangles by their exact Cartesian vertices and checks opposite
sides. For each oriented face, Δρ is the density inside minus the adjacent density or zero exterior. Integrate ∇ᵧ(1/|**y**−**x**|) over the
sources to obtain **g** = −G Σ Δρ **n** ∫ dA/|**y**−**x**|. The sign follows from the attractive volume integral, including when the probe is
inside a source. See [Periyandy and Bevis, equations 1–7 and 9–13](credits.md#gravity-of-one-uniform-tetrahedron).

For each edge use unit tangent **t**, offset **q** from probe to edge, h = |**n**·**q**|, w = **n**·(**q**×**t**), s = **q**·**t**, d = √(h²+w²)
and R = √(s²+d²). Fan the oriented triangle from the projected probe. Integrating the signed area factor w u over 0 ≤ u ≤ 1 with kernel
1/√(h²+u²(w²+s²)) leaves w/(R+h). Substitute s = d sinh v and integrate. Subtract the endpoint values of

```text
w asinh(s/d) − 2h atan((w/(d+h)) s/(R+d))
```

in edge order and sum. Skip zero-width fans. No production S05 field evaluation enters this prediction.

[VolumeRule.hpp](../@engine/test/motion-reference/VolumeRule.hpp) uses [Gauss–Legendre nodes and
weights](credits.md#gravity-across-a-prescribed-displacement) from [Boost.Math](credits.md#spherical-gravity-controls) on three unit intervals.
With f = (1−a)(1−b), barycentric coordinates are (a, (1−a)b, fc, f(1−c)), normalized Jacobian 6(1−a)f. Compare orders 3, 5 and 7 per axis. The
final change in projected gravity must contract by at least two and be ≤10⁻⁴ m/s², one tenth of the field reporting unit of [the spherical
study](planet-reference.md). This is a numerical resolution check, with no polynomial exactness claim for the gravity kernel.

A second, conditional calculation applies ψ to the actual initial S05 gravitational corner loads. This changes only the gravity input of the test.
Its agreement with the single step must be within 10⁻¹⁰ m/s in Euclidean norm, an absolute scale of 10⁻¹¹ relative to individual pressure and
gravity speeds of order 10 m/s after 1 s. This isolates integration and momentum transfer near rest where the independent gravity quadrature may
have larger absolute error. It cannot validate S05 itself.

## Separating the errors

Use the [pressure-coordinate reference](initial-reference.md), with [Seager et al. equations 1–3](credits.md#hydrostatic-equilibrium), [Ralston
equations 4.10–4.11](credits.md#hydrostatic-controls) and [Newton I.XII, LXX–LXXI and LXXIV](credits.md#spherical-gravity-controls). Solve for
total mass and p(R) = 0. Between tabulated radii interpolate enclosed mass in r³. At 512 fixed radii the maximum change from 512 to 1,024
subdivisions is 4.54 × 10⁻⁵ m/s². The reference gives R = 6,330,314.416 m and central pressure 160.080732 GPa. This tests discretization
conditional on [S04](motion-state.md), including its phase choices and limits.

Compare the following fields at the fixed point and through the same linear observation of the original masses. Preserve vector signs when
combining terms. Following [the equilibrium and initialization controls](credits.md#motion-controls), difference nearby initial states only in the
test. Entropy is no longer uniform after redistribution by S08, and the gravitational potential changes in time. No equilibrium load is subtracted
during evolution. Norms need not add.

- Finer spherical profile to the nominal S07 uniform spherical shells measures radial error.
- Changing the shell radii to those enclosing the actual layer volumes isolates radial expansion or contraction.
- Spherical shells to the actual facets at uniform layer density measures angular shape.
- Uniform layers to each tetrahedron's own density measures redistribution.
- Projected fine spherical gravity plus the actual projected pressure measures
  the remaining pressure and representation discrepancy. Together these
  five contributions give the unmixed initial acceleration.
- Each mixed prediction minus zero isolates the S08 pressure change on that
  mesh. The fields and mass matrix are identical within each pair.

For a separate inventory diagnostic, difference cumulative mass and internal energy over each fine spherical annulus, divide by its volume and
linearly interpolate pressure in radius. Outside the reference body all three contributions vanish.
[Integrate](../@engine/test/motion-reference/Distribution.cpp) over each actual tetrahedron using orders 7 and 15 and report the last difference.
Replacing pressure by that volume mean in the diagnostic holds mass and geometry fixed. It supplies neither an admissible replacement state nor an
independent experiment on hot Fe and Mg₂SiO₄.

At (−959,691, −366,569, 0) m, the follow-up probe for the old central compression, V″/V = div **a** at rest by the determinant derivative. Use
∂Nᵢ/∂xⱼ in place of 1/4 in three observation solves and sum the diagonal. Compare orders 3 and 5 and the observed single kick within 10⁻⁸ s⁻²,
equivalent to 5 × 10⁻⁹ of initial volume over 1 s at leading order. [Reverse the internal cuts](../@engine/test/motion-reference/Compression.cpp)
by reversing the ray order of each triangular frustum. For this sensitivity pair use common volume-mean pressure and density per layer in both
cases. This keeps every interface, the initial central tetrahedron and the spatial loads fixed while changing the basis. Actual unequal subvolumes
would move density jumps under such a recut. These comparisons never modify the production forces or the committed inventory.

## First step and numerical resolution

[Measure](../@engine/test/motion-reference/CheckEvolution.cpp) an actual one-second interval on the initial support, without spatial adaptation.
Use a second solve with the cap set to 0.55 of the shortest observed step. The measured steps are 1 s versus 0.5 + 0.5 s. From rest, the midpoint
position predictor is unchanged, so the first single kick should give Δ**p** = **F** × 1 s. Compare the observed impulse per kilogram to the
prediction within 10⁻⁴ m/s plus the measured gravity quadrature change over 1 s. Verify the sum of recorded impulses against the momentum within
10⁻¹⁰ m/s per unit mass, allowing for the transported field reduction. Report the full and tangential angles for mixed cases. Use absolute vector
errors at zero amplitude, where a near-zero vector has no reliable direction.

For each pair require changes on both steps to agree with the predicted difference within 1% of its tangential magnitude. This requires at least
100 times the paired discrepancy in the harder component. Additionally compare that tangential signal to the sum over both runs of the absolute
prediction errors, last gravity quadrature changes and time refinement changes. Compare the centroid separation with the sum of each centroid's
time refinement displacement. These observed scales do not bound model error. A resolved difference in this discrete initial value problem can
still be much smaller than the changes due to initial representation.

From the same moving seed-42 state at 1 s compare the next second with the same smaller cap. Check maximum discrepancies in volume velocity,
corner position and pressure against the production 0.001 relative step budget, using maximum speed, displacement and absolute pressure
respectively. Add 10⁻¹⁰ m/s for the impulse reduction and 10⁻⁸ m for differencing two binary64 coordinates of order 10⁷ m twice. Every run retains
the exact component array and checks work, energy, coverage and endpoint identity. The motion solver also checks its own subinterval and total
balance [allowances](motion-balance.md).

## Independent inventory

[Conservation.hpp](../@engine/test/motion-reference/Conservation.hpp) uses conserved components, momentum, its affine gradient, the corners and
S05 endpoint potential energies. The energy allowance is independent of the motion report. Require fixed constituent arrays, unchanged owner count
and uniform component densities. With offsets **d**ᵢ from the centroid, the position covariance is Σ **d**ᵢ **d**ᵢᵀ / 20 by [Powell and Abel,
equation 3.3](credits.md#geometry-and-numerical-methods). For momentum density **j** set **q**ᵢ = V (∇**j**) **d**ᵢ. Add Σ|**q**ᵢ|²/(40m) to bulk
kinetic energy and Σ **d**ᵢ × **q**ᵢ / 20 to the moment of bulk momentum. This independent quadratic integral uses no production kinetic
reduction.

Accumulate ΔU from the individual energy changes and compare |ΔU + ΔK + ΔΩ| with 0.001 times max(Σ|ΔUᵢ|, |ΔK|, |ΔΩ|). This applies the step
accuracy budget to changes resolved in the actual endpoints. Sum these budgets when checking a full history. No fraction of the resting internal
or binding energy is allowed to hide a small exchange. A separate diagnostic prints the change after rounding planet totals.

Use the S09 10⁻¹⁰ relative conservation budget on a characteristic gravitational impulse |Ω₀| t/R and its moment |Ω₀| t. The inverse-distance
potential gives |Ω₀| as the magnitude of the gravitational virial. R is the largest corner radius at either endpoint. Limit the center error after
subtracting the opening momentum transport to 128 binary64 epsilons times R for corner storage, centroid formation and compensated reduction of
both mass moments. Apply the limits to both independent values and reported residuals. The [graph study](planet-reference.md#inventory-and-forces)
also checks each root and the entire history with the same sums.

## Four-shell distribution before vertex equilibration

These intermediate values came from `1184f7f7` over `980a9e2e` with the corrected radial distribution, prior to adjusting 3D vertices. The same
probe was in owners 100 and 403 with masses 3.5467602617 × 10²² and 9.9853822273 × 10²¹ kg. Against the finer spherical reference, maximum field
errors at 4, 8, 16 and 32 shells were 0.337598, 0.126028, 0.031738 and 0.010714 m/s². Local radial field error was 0.098256 m/s² on both
four-shell grids.

| Volumes | Point facet / density (m/s²) | Projected facet / density / radial (m/s²) | Pressure plus continuous gravity (m/s²) | Zero speed at 1 s (m/s) |
| ---: | ---: | ---: | ---: | ---: |
| 200 | 0.111903 / 0.110817 | 0.045035 / 0.086218 / 0.120608 | 0.181914 | 0.13664 |
| 800 | 0.018653 / 0.054774 | 0.006129 / 0.064061 / 0.127451 | 0.061867 | 0.07330 |

For seed 42 at 0.01 the predicted force vectors were (8.75099, −24.6367, 42.3507) × 10²⁰ N and (2.11906, 2.35391, 6.93813) × 10²⁰ N. Measured
radial, east and north velocities were (+0.022513, +0.040765, +0.132382) and (+0.039424, −0.031592, +0.057285) m/s. The prediction errors were
7.54 × 10⁻⁶ and 9.79 × 10⁻⁷ m/s with tangent angles 2.52 × 10⁻⁵ and 9.67 × 10⁻⁶ rad. Gravity quadrature changed by 2.19 × 10⁻⁵ and 7.44 × 10⁻⁶
m/s². After 1 s, the norms of the velocity differences were as follows.

| Volumes | Amplitude | 42−zero (m/s) | 43−zero (m/s) | 43−42 (m/s) |
| ---: | ---: | ---: | ---: | ---: |
| 200 | 0.01 | 0.004626 | 0.019012 | 0.018167 |
| 200 | 0.005 | 0.002307 | 0.009488 | 0.009082 |
| 800 | 0.01 | 0.008643 | 0.026741 | 0.030530 |
| 800 | 0.005 | 0.004310 | 0.013411 | 0.015288 |

At half amplitude the 43−42 tangential signals were 0.005072 and 0.015142 m/s against summed discrepancies of 0.00006122 and 0.00001914 m/s. The
centroid separations of 4.541 and 7.644 mm exceeded the summed time refinement changes of 0.571 and 0.577 µm. This resolves the discrete contrast.
The larger common motion and resolution dependence prevent interpreting the absolute velocities as evidence of physical differentiation.

At 200 the original central owner 3 recovered 151.170 GPa compared with 153.180 GPa in the fine spherical volume average. Its V″/V was +0.696 ×
10⁻⁶ s⁻². With common layer averages on both cuts the two values were −8.466 and +5.948 × 10⁻⁶ s⁻². At 800 the central probe was in owner 15 with
+0.228 × 10⁻⁶ s⁻² and the cut pair gave −1.823 and +3.105 × 10⁻⁶ s⁻². The diagonal dependence persists even with the same layer forces.

For full-strength seed 42 the macOS arm64 release processes on a shared host gave the following elapsed / process CPU seconds. Isolated S05 CPU
times repeat the same start, moving predictor where applicable, and end, checking the same endpoint potentials and forces. They are separate
measurements.

| Volumes | Interval (s) | One step | Two half steps | S05 CPU (s) | Fields and index (bytes) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 0–1 | 1.880 / 0.823 | 3.615 / 1.703 | 0.746 | 76,064 |
| 200 | 1–2 | 2.524 / 1.258 | 4.903 / 2.137 | 1.115 | 76,064 |
| 800 | 0–1 | 5.260 / 4.562 | 8.547 / 8.472 | 3.859 | 303,968 |
| 800 | 1–2 | 12.821 / 7.034 | 12.149 / 11.073 | 5.924 | 303,968 |

At 200 and 800 the largest differences across these two intervals were 6.37 and 7.39 µm/s, 5.99 and 4.35 µm, 10.79 and 9.94 Pa. The complete
studies took 81.54 and 365.48 s with peak resident sizes 7,929,856 and 17,285,120 bytes, including independent prediction in 32.57 and 213.79 s.
At roughly 1.3 and 7.2 CPU seconds per moving 10 s root the initial cost alone extrapolates to order 10⁹ CPU years across N intervals. This
assumes unchanged spatial cost and no additional subdivisions. It gives no evidence that a complete Deep Time run can finish or stay in the
material domain.

## Before redistributing the initial inventory

The baseline motion study is `d555cf50` over `d9fb4ded` and the S07 header only. The graph study with separate rejection diagnostics is `33d8f6b0`
over `317d6d0a`. Both use the old inventory. The primary owner 100 on 200 volumes held 3.6170366698 × 10²² kg. At the primary position the
four-shell radius error was −34,735.5 m, separate from the angular errors −340,547.8 and −100,003.4 m along this ray. The 4, 8, 16 and 32 shell
reference runs gave maximum field errors 0.32291, 0.13383, 0.03150 and 0.00880 m/s². Radius error was nonmonotone between 8 and 16 shells. Both
angular resolutions gave the same local radial field error of 0.12144 m/s².

| Initial volumes | Owner | Point shape error m/s² | Unmixed acceleration m/s² | 43−42 speed at 0.01 / 0.005 m/s | Change on halving step m/s |
|---|---|---|---|---|---|
| 200 | 100 | 0.10883 | 1.633 | 0.016996 / 0.008497 | 4.39 × 10⁻⁷ / 2.19 × 10⁻⁷ |
| 800 | 403 | 0.01793 | 0.941 | 0.026713 / 0.013357 | 5.51 × 10⁻⁷ / 2.76 × 10⁻⁷ |

At 200, owner 3 held 3.96589 × 10²¹ kg and 2.66835 × 10²⁸ J versus 3.99841 × 10²¹ kg and 2.77109 × 10²⁸ J integrated over those exact corners.
Pressure was 148.540 versus 153.159 GPa. The pressure part of V″/V changed from −3.322 to +5.260 × 10⁻⁶ s⁻² when substituting the fine sphere's
means. With production pressure, reversing the cuts changed total V″/V from −8.413 to +6.117 × 10⁻⁶ s⁻². The gravity term changed by only −0.0124
× 10⁻⁶ s⁻². At 800 the same point was in owner 15 with −1.898 × 10⁻⁶ s⁻² while owner 30 reached −8.977 × 10⁻⁶ s⁻². Mixing seed 42 changed owner 3
at 200 to −8.423 × 10⁻⁶ s⁻². The fastest corners were on the surface at 15.99 and 15.16 m/s after 1 s.

The early seed-42 probe at `588e5bbf` reached the 170 GPa S04 limit at 110.842439 s. It used different subdivisions. To distinguish an earlier
out-of-domain trial from the final S03 rejection, run the pre-correction graph at `33d8f6b0` with `200 100 zero` and `200 100 42` separately. The
last column starts from the same accepted 100 s sample and calls the motion solver directly, without S03 adaptation.

| Mixing | Owner 3 V/V₀ at 100 s | Pressure GPa | S03 exhausted subdivision at s | Direct S04 failure at s |
|---|---|---|---|---|
| Zero | 0.96804843 | 167.012 | 110.870999 | 110.869092 |
| Seed 42 | 0.96803848 | 167.049 | 110.742551 | 110.740646 |

In each case S03 retained the failed S04 trial at owner 3. It ultimately exhausted subdivision in the pressure work check with a step of order
10⁻¹⁶ s. Only 100 s were published. The direct step reported no material solution up to 170 GPa. Shorter roots allow earlier observation but
cannot restore the missing pressure support. Rejection times identify numerical trials and cannot date an exact continuum crossing.
