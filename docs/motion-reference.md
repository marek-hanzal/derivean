# The first motion of a hot planet

From the repository root, build the two separate CPU studies in release mode.
Run one resolution per process to measure its peak resident bytes on macOS.

```sh
xmake f -P @app -m release -y
xmake build -P @app -j2 derivean-motion-reference-tests
xmake build -P @app -j2 derivean-planet-reference-tests
for count in 200 800
do
    /usr/bin/time -l .out/engine/derivean-motion-reference-tests "$count"
    /usr/bin/time -l .out/engine/derivean-planet-reference-tests "$count" 10
done
```

[The first study](../@engine/test/motion-reference/MotionReferenceMain.cpp)
chooses the first noncentral interior [S09f probe](planet-reference.md#reference-and-geometry)
before looking at the seeds. At (−2,496,000, 1,872,000, 2,340,000) m the radius
is 3,900 km. The oblique ray defines outward **r**, east along **z** × **r**
and north along **r** × **east**, all normalized. Measure the momentum of
the entire tetrahedron strictly containing this position at time zero. Follow
that material through the step. The representative position is its mass
centroid, which can differ between resolutions. A point speed at the probe
would answer a different question.

Use independent four-shell planets with 20 and 80 surface triangles, the
[S07 inputs](initial-planet.md), S04 material, no empty margin and two workers
including the caller. Initialize through S07 and S08 at revision 1. Both
zero-amplitude seeds must reproduce S07 exactly. Every mixed case must
preserve each mass and support, begin at rest and actually change composition.
[Print the predictions](../@engine/test/motion-reference/Predict.cpp) for both
seeds at full and half amplitude before calling the motion solver. S08 changes
composition and redistributes internal energy together. These controls cannot
isolate a composition derivative at fixed temperature or energy.

## Independent initial load

Use the [Euler momentum equation](credits.md#isolated-gravitational-field)
and the [kinematic mass matrix](credits.md#planetary-motion) of Dobrev,
Kolev and Rieben, equations 3.6–3.10 and 3.14–3.17. On this connected
initial mesh, linear shape functions Nᵢ share a vertex value. Integrating
Nᵢ Nⱼ over a uniform tetrahedron T gives local mass entries
mₜ (1 + δᵢⱼ) / 20. The integral of Nᵢ alone gives mₜ / 4.
For target B solve M ψ = b by dense elimination with bᵢ = mᵦ / 4 at its
four corners and zero elsewhere. Symmetry gives bᵀ M⁻¹ f = ψᵀ f.
[Observation.cpp](../@engine/test/motion-reference/Observation.cpp) constructs
its own vertices and matrix. It checks the residual against 10⁻¹² of the
largest right-hand side and integration of a constant field within 10⁻¹⁰.
These allow for binary64 roundoff in up to 169 elimination rows followed by
sums over the volume rules. This probe assumes joined, conforming, linear
elements at rest. It makes no claim about separate touching bodies.

The initial derivative of B's momentum in newtons is

```text
P = Σ_T p_T ∮_∂T ψ n dA
F = P + Σ_T ∫_T ρ_T ψ g dV
```

The positive pressure sign follows by integrating −∇p against ψ by parts
with zero exterior pressure, then integrating the elementwise constant pₜ
against ∇ψ. The face mean is the average of three ψ values. The test also
prints the direct integral of ρ **g** over B. The moving coordinate basis
redistributes the loads across connected elements. A raw gravitational
integral or an interface impulse alone cannot predict B's acceleration.

[DensitySurface.cpp](../@engine/test/motion-reference/DensitySurface.cpp)
pairs triangles by their exact Cartesian vertices and checks opposite sides.
For each oriented face, Δρ is the density inside minus the adjacent density
or zero exterior. Integrate ∇ᵧ(1/|**y**−**x**|) over the sources to obtain
**g** = −G Σ Δρ **n** ∫ dA/|**y**−**x**|. The sign follows from the
attractive volume integral, including when the probe is inside a source.
See [Periyandy and Bevis, equations 1–7 and 9–13](credits.md#gravity-of-one-uniform-tetrahedron).

For each edge use unit tangent **t**, offset **q** from probe to edge,
h = |**n**·**q**|, w = **n**·(**q**×**t**), s = **q**·**t**,
d = √(h²+w²) and R = √(s²+d²). Fan the oriented triangle from the
projected probe. Integrating the signed area factor w u over 0 ≤ u ≤ 1
with kernel 1/√(h²+u²(w²+s²)) leaves w/(R+h). Substitute s = d sinh v
and integrate. Subtract the endpoint values of

```text
w asinh(s/d) − 2h atan((w/(d+h)) s/(R+d))
```

in edge order and sum. Skip zero-width fans. No production S05 field
evaluation enters the prediction.

[VolumeRule.hpp](../@engine/test/motion-reference/VolumeRule.hpp) uses
[Gauss–Legendre nodes and weights](credits.md#gravity-across-a-prescribed-displacement)
from [Boost.Math](credits.md#spherical-gravity-controls) on three unit
intervals. With f = (1−a)(1−b), barycentric coordinates are
(a, (1−a)b, fc, f(1−c)), normalized Jacobian 6(1−a)f. Compare orders
3, 5 and 7 per axis. The final change in projected gravity must contract
by at least two and be ≤10⁻⁴ m/s², one tenth of the field reporting unit
of [the spherical study](planet-reference.md). This is a numerical
resolution check, with no polynomial exactness claim for the gravity kernel.

## Separating the errors

Use the [pressure-coordinate reference](initial-reference.md), with
[Seager et al. equations 1–3](credits.md#hydrostatic-equilibrium),
[Ralston equations 4.10–4.11](credits.md#hydrostatic-controls) and
[Newton I.XII, LXX–LXXI and LXXIV](credits.md#spherical-gravity-controls).
Solve for total mass and p(R) = 0. Between tabulated radii interpolate
enclosed mass in r³. At 512 fixed radii the maximum change from 512 to
1,024 subdivisions is 4.54 × 10⁻⁵ m/s². The reference gives R = 6,330,314.416 m
and central pressure 160.080732 GPa. This tests discretization conditional
on [S04](motion-state.md), including its phase choices and limits.

Compare the following fields at the fixed point and through the same
linear observation of the original masses. Preserve vector signs when
combining terms. Norms need not add.

- Finer spherical profile to equal-volume uniform spherical shells measures radial error.
- Spherical shells to the actual facets at uniform layer density measures angular shape.
- Uniform layers to each tetrahedron's own density measures redistribution.
- Projected fine spherical gravity plus the actual projected pressure measures
  the remaining pressure and representation discrepancy. Together these
  four contributions give the unmixed initial acceleration.
- Each mixed prediction minus zero isolates the S08 pressure change on that
  mesh. The fields and mass matrix are identical within each pair.

For a separate inventory diagnostic, difference cumulative mass and
internal energy over each fine spherical annulus, divide by its volume and
linearly interpolate pressure in radius. Outside the reference body all
three contributions vanish. [Integrate](../@engine/test/motion-reference/Distribution.cpp)
over each actual tetrahedron using orders 7 and 15 and report the last
difference. Replacing pressure by that volume mean in the diagnostic holds
mass and geometry fixed. It supplies neither an admissible replacement
state nor an independent experiment on hot Fe and Mg₂SiO₄.

At (−959,691, −366,569, 0) m, the follow-up probe for the old central
compression, V″/V = div **a** at rest by the determinant derivative.
Use ∂Nᵢ/∂xⱼ in place of 1/4 in three observation solves and sum the
diagonal. Compare orders 3 and 5 and the observed single kick within
10⁻⁸ s⁻², equivalent to 5 × 10⁻⁹ of initial volume over 1 s at leading
order. [Reverse the internal cuts](../@engine/test/motion-reference/Compression.cpp)
by reversing the ray order of each triangular frustum. For this sensitivity
pair use common volume-mean pressure and density per layer in both cases.
This keeps every interface, the initial central tetrahedron and the
spatial loads fixed while changing the basis. Actual unequal subvolumes
would move density jumps under such a recut. These comparisons never
modify the production forces or the committed inventory.

## First step and numerical resolution

[Measure](../@engine/test/motion-reference/CheckEvolution.cpp) an actual
one-second interval on the initial support, without spatial adaptation.
Use a second solve with the cap set to 0.55 of the shortest observed
step. The measured steps are 1 s versus 0.5 + 0.5 s. From rest, the
midpoint position predictor is unchanged, so the first single kick should
give Δ**p** = **F** × 1 s. Compare the observed impulse per kilogram to
the prediction within 10⁻⁴ m/s plus the measured gravity quadrature
change over 1 s. Verify the sum of recorded impulses against the momentum
within 10⁻¹⁰ m/s per unit mass, allowing for the transported field reduction.
Report the full angle and the angle between the two tangent vectors.

For each pair require changes on both steps to agree with the predicted
difference within 1% of its tangential magnitude. This requires at least
100 times the paired discrepancy in the harder component. Additionally
compare that tangential signal to the sum over both runs of the absolute
prediction errors, last gravity quadrature changes and time refinement
changes. Compare the centroid separation with the sum of each centroid's
time refinement displacement. These observed scales do not bound model
error. A resolved difference in this discrete initial value problem can
still be much smaller than the changes due to initial representation.

From the same moving seed-42 state at 1 s compare the next second with the
same smaller cap. Check maximum discrepancies in volume velocity, corner
position and pressure against the production 0.001 relative step budget,
using maximum speed, displacement and absolute pressure respectively.
Every run retains the exact component array and checks work, energy,
coverage and endpoint identity. The motion solver also checks its own
subinterval and total balance [allowances](motion-balance.md).

## Before redistributing the initial inventory

The baseline test revision is `cdedf49b` with pre-correction S07.
Use the same commands above. At the primary position the four-shell radius
error was −34,735.5 m, separate from the angular errors −340,547.8 and
−100,003.4 m along this ray. The 4, 8, 16 and 32 shell reference runs
gave maximum field errors 0.32291, 0.13383, 0.03150 and 0.00880 m/s².
Radius error was nonmonotone between 8 and 16 shells. Both angular
resolutions gave the same local radial field error of 0.12144 m/s².

| Initial volumes | Owner | Point shape error m/s² | Unmixed acceleration m/s² | 43−42 speed at 0.01 / 0.005 m/s | Change on halving step m/s |
|---|---|---|---|---|---|
| 200 | 100 | 0.10883 | 1.633 | 0.016996 / 0.008497 | 4.39 × 10⁻⁷ / 2.19 × 10⁻⁷ |
| 800 | 403 | 0.01793 | 0.941 | 0.026713 / 0.013357 | 5.51 × 10⁻⁷ / 2.76 × 10⁻⁷ |

At 200, owner 3 held 3.96589 × 10²¹ kg and 2.66835 × 10²⁸ J versus
3.99841 × 10²¹ kg and 2.77109 × 10²⁸ J integrated over those exact
corners. Pressure was 148.540 versus 153.159 GPa. The pressure part
of V″/V changed from −3.322 to +5.260 × 10⁻⁶ s⁻² when substituting
the fine sphere's means. With production pressure, reversing the cuts
changed total V″/V from −8.413 to +6.117 × 10⁻⁶ s⁻². The gravity term
changed by only −0.0124 × 10⁻⁶ s⁻². At 800 the same point was in owner
15 with −1.898 × 10⁻⁶ s⁻² while owner 30 reached −8.977 × 10⁻⁶ s⁻².
Mixing seed 42 changed owner 3 at 200 to −8.423 × 10⁻⁶ s⁻². The fastest
corners were on the surface at 15.99 and 15.16 m/s after 1 s.

At 100 s on 200 volumes the unmixed owner 3 retained 96.809% of its
initial volume at 166.989 GPa. Seed 42 retained 96.808% at 167.026 GPa.
The subsequent seeded trial reached the S04 pressure domain limit of
170 GPa at 110.842439 s. The separate unmixed command
`derivean-planet-reference-tests 200 100` on this baseline exhausted
subdivision at 110.871 s during a pressure work check. Only the first
100 s were published. Shorter roots allow earlier observation but cannot
restore the missing pressure support.
