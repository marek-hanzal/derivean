# Initial equilibrium on the moving tetrahedra

[The S07 solve](../@simulation/src/initial-equilibrium/fn/Solve.cpp) constructs one dry, nonrotating
inventory at time zero. It takes the [scenario](initial-planet.md) mass, component fractions, reference temperature
and shell count. The [S06 graph](hydrostatic-graph.md) checks the pressure range independently before projection.
The spherical reference assigns the initial component kilograms per tetrahedron. A 3D solve then moves
the shared vertices and recovers internal energy at fixed entropy. Only its occupied fields pass to
[initial mixing](seeded-matter.md) and then to motion. No equilibrium load or acceleration is saved.

## Which pressure enters the work

For the continuous linear velocity basis Nᵥ, ∇Nᵥ is constant inside each tetrahedron.
[The weak pressure force](credits.md#planetary-motion) from Dobrev, Kolev and Rieben, equations 3.14–3.17,
is therefore Σₑ ∂Vₑ/∂**x**ᵥ p̄ₑ, with p̄ₑ = ∫ₑ p dV/Vₑ. The force has units N and its work on a displacement
has units J. A shared pressure trace cancels between neighbors on assembly. Exterior traction is zero.
An occupied tetrahedron next to the free face can have a positive mean pressure.

A single half-mass pressure assigned throughout a shell omits the pressure differences between tetrahedra
at different depths. The [S06 check](hydrostatic-balance.md) separately reconstructs a pressure for face
integration. That reconstruction does not change the stored energy. In the 200-volume control below,
reversing the diagonals inside all frusta preserves the pressure load at each shared vertex to within
3.3 × 10⁻¹⁴ of the largest nodal load. It changes the mass matrix and the distribution of gravitational load
over the basis functions. In central volume 3 the pressure contribution to V″/V changes from −3.3224 × 10⁻⁶
to +1.1219 × 10⁻⁵ s⁻² after the mass solve. The gravitational contribution changes from −5.0901 × 10⁻⁶ to
−5.1025 × 10⁻⁶ s⁻². Both triangulations have the same deficiency in integrated pressure support.

## Distribution of occupied volume with depth

Consider one [S06 shell](hydrostatic-geometry.md) with equivalent spherical radii a and b in m, thickness
d = b − a and C = 4π/3. In each angular sector let t be the sum of barycentric coordinates of the corners
on the outer triangle. The planes t = 0 and t = 1 are the inner and outer faces. Assign the equivalent
radius r = a + d t. This coordinate maps similar polyhedra to equal-volume spheres. It is an approximation
to distance from the center within each facet.

Index the tetrahedra by their number of outer corners. Expanding their determinants and summing over all
faces gives volumes in m³. Integrating slices below t gives cumulative volume fractions Fᵢ.
These follow from the simplex measure in [Powell and Abel, equation 3.3](credits.md#geometry-and-numerical-methods).
With i outer corners the slice has density proportional to t^(i−1) (1−t)^(3−i), from scaling the two
complementary simplices. Normalizing on [0,1] and integrating gives

| Outer corners i | Vᵢ | Fᵢ(t) |
| ---: | --- | --- |
| 1 | C d a² | 1 − (1−t)³ |
| 2 | C d a b | t² (3−2t) |
| 3 | C d b² | t³ |

The central shell has only i = 3. Summing Vᵢ gives C(b³−a³). At every t, Σᵢ Vᵢ Fᵢ(t) = C(r³−a³).
Thus one density per tetrahedron gives an angularly averaged density profile with an exact cumulative
mass for this choice of depth. Angle-dependent gravity remains a property of the actual S05 geometry.

## Spherical reference for the component masses

1. Use [the scenario preparation](../@simulation/src/initial-planet/fn/InitialPlanet.cpp) for the conserved
   component kilograms and the one specific entropy s₀ in J/(kg K) at the condensed reference.
   [S06 initialization](../@simulation/src/hydrostatic/fn/InitializeRadial.cpp) sets the mass boundaries
   qⱼ = (j / shell count)³ and the first trial pressure for each shell. Start all parts at this pressure.
2. At each trial pᵢ in Pa, ask [S04](isentropic.md) for density ρᵢ in kg/m³, specific internal energy uᵢ in
   J/kg and temperature at s₀. Benjelloun [equations 22–27](credits.md#equilibrium-of-condensed-mixtures)
   apply to a fixed composition of immiscible constituents in thermal and mechanical equilibrium.
   Each part represents homogeneous matter at its mean pressure. Averaging the pressure before applying
   the nonlinear material law introduces a radial approximation, especially across a phase boundary.
3. [Work outwards](../@simulation/src/initial-equilibrium-column/fn/Expand.cpp) with prescribed shell mass D.
   Find d > 0 from Σᵢ Dᵢ = D with Dᵢ = ρᵢ Vᵢ. The polynomial in d is strictly increasing with positive
   cubic coefficient Cρ₃. Bisect between zero and twice ∛(D/(Cρ₃)) until the endpoints are adjacent in
   binary64. Check the actual mass residual. Accumulate shell energy Σᵢ Dᵢ uᵢ and volume.
4. [Integrate inwards](../@simulation/src/initial-equilibrium-pressure/fn/Integrate.cpp) from p(R) = 0 Pa.
   With A the enclosed kilograms at a, define m(t) = A + Σᵢ Dᵢ Fᵢ(t). The
   [spherical equations](credits.md#hydrostatic-equilibrium) of Seager et al., §2, equations 1–3,
   give the positive pressure rise element dP = G m dm/(4π r⁴) and
   [binding energy](credits.md#spherical-gravity-controls) dW = −G m dm/r. Use the S05 nominal
   G = 6.67430 × 10⁻¹¹ m³/(kg s²). The CODATA standard uncertainty 0.00015 × 10⁻¹¹ applies to G,
   separately from numerical error. Near the center m scales as r³, so dP/dr tends to zero.
   Swapping the order of the depth and pressure integrals gives the next trial
   pᵢ = p(b) + ∫₀¹ Fᵢ(t) dP. Evaluate these smooth shell integrals at interior nodes of a 20-point
   [Gauss–Legendre rule](credits.md#gravity-across-a-prescribed-displacement) using
   [Boost.Math](credits.md#crossing-slender-volumes).
5. Require each target strictly between its bounding pressures and the relative error of every trial
   against its target at most 10⁻¹². Also require |3Σᵢ pᵢVᵢ + W|/|W| ≤ 10⁻¹² over the whole sphere.
   This is the stationary form of [New, Centrella and Tohline, equation 11](https://arxiv.org/pdf/astro-ph/9911525#page=4).
   It follows here by integrating 4π r³ dp by parts. The same quadrature evaluates both terms,
   so this identity checks bookkeeping and equilibrium at the chosen resolution. It gives no independent
   error bound on quadrature. Repeat for at most 128 sweeps. Reject unsupported material, unresolved
   geometry, or nonconvergence. A converged fixed point does not prove uniqueness.
6. Evaluate S04 at each inner face including the center. For the radial summary find the half-mass
   coordinate by bisection and integrate from there to the outer face for its pressure. Report its
   corresponding temperature. This summary carries shell totals and diagnostics. The
   [projection](../@simulation/src/initial-equilibrium/fn/Project.cpp) uses each tetrahedron's own
   density times actual volume, shell component fractions, and its own specific energy. It checks each
   shell's component kilograms and joules against the integrated totals with the
   [S06 tolerance](hydrostatic-geometry.md#inventory-and-numerical-limits) 2⁻⁴⁰. Scale the signed energy
   check by the sum of absolute contributions. [Recover S04 and verify the projection](../@simulation/src/initial-planet/fn/VerifyEquilibrium.cpp)
   after the 3D solve, before publication.

The radial calculation assumes one total mass, one composition and one entropy throughout. The condition
h + Φ = constant for a smooth isentrope follows from dh = dp/ρ and hydrostatic balance
([Grosheintz-Laval and Käppeli, equation 1.10](credits.md#motion-controls)). A discontinuous projection
onto finite tetrahedra need not satisfy this identity pointwise. After exchange the composition and entropy
can vary. Subsequent motion recomputes pressure and the self-field on the evolving material.

## Static solve on the actual mesh

Before S08, [vary the shared positions](../@simulation/src/initial-equilibrium/fn/Relax.cpp) at fixed
component kilograms and specific entropy s₀ for every tetrahedron. Start from the projection above.
For zero angular momentum and zero external traction, the functional of [Yasutake, Fujisawa and
Yamada, §2.1, equations 11–20](credits.md#planetary-motion) reduces to

    E(x) = Σₑ mₑ uₑ(mₑ/Vₑ(x), s₀) + W(x)
    δE = −Σₑ pₑ δVₑ + δW = −Σᵥ Fᵥ · δxᵥ.

All terms are in joules. The material relation at fixed entropy is du = −p d(1/ρ). Each element has
one occupied state. W is the [S10 potential](motion-gravity.md), including the self term of each
volume. For this discretization the stationary condition is the zero of the **same** nodal loads used
in motion. An energy extremum can be unstable. A small global virial alone can also hide large
accelerations in opposite directions.

1. [Evaluate a trial](../@simulation/src/initial-equilibrium-trial/fn/Evaluate.cpp) by assigning the
   displacement to every copy of the corresponding shared node. Subtract a common translation to
   express positions in the frame of the central vertex. Test its force just like every other vertex.
   All three components of every position, including those on the free boundary, participate.
   Preserve orientation, check positive finite volumes, [invert S04](../@simulation/src/isentropic/fn/RecoverIsentrope.cpp)
   at (component kilograms, V, s₀), build the S01 index and reject any overlap. The S10 acceleration
   is measured after the consistent inertia solve. A synchronous gravity batch preserves S01 reduction order. There
   is no elapsed physical time, kinetic energy, dissipation or externally supplied work.
2. [Form the internal energy Hessian](../@simulation/src/initial-equilibrium-tangent/fn/Tangent.cpp).
   Write bᵢ = ∇Nᵢ and K = ρ(∂p/∂ρ)ₛ in Pa. Since ∂V/∂xᵢ = V bᵢ and
   δbᵢ = −Σⱼ bⱼ (bᵢ · δxⱼ), the element block in N/m is

       Hᵢⱼ = V [(K − p) bᵢ bⱼᵀ + p bⱼ bᵢᵀ].

   At a phase transition K is a search estimate and can vanish on a constant pressure section.
   Initialize the gravitational part B to (4πG ρₘₐₓ / 3) M with the consistent mass matrix M.
   This scale is the derivative of the inward acceleration magnitude inside a uniform sphere at
   the maximum occupied density. Only the search direction uses this approximation.
3. [Solve for a descent displacement](../@simulation/src/initial-equilibrium-linear/fn/Direction.cpp)
   from (H + B) d = F by Cholesky factorization. If the matrix is indefinite, add a positive
   diagonal shift to the search matrix, starting at 1/16 of the initial gravitational row sums
   and multiplying by four on each retry. Reject after 16 attempts. Test a full displacement
   first and halve it for an inadmissible shape, unsupported material or insufficient energy
   decrease. Require ΔE ≤ −10⁻⁴ α F·d at fraction α. This adapts the step reduction of
   [Armijo, Corollary 2](https://msp.org/pjm/1966/16-1/pjm-v16-n1-p01-p.pdf#page=3)
   to a variable search metric. If |ΔE| ≤ 64 binary64 epsilons times |E|, also permit a reduction
   of the maximum physical acceleration. This allowance handles subtraction of nearby large
   totals. It grants no relaxation of the force test. Reject after 24 trials.
4. For the accepted displacement s and change y in the **negative** gravitational force, update
   B alone by the symmetric least-change formula of [Dennis and Schnabel, Theorem 4.2,
   equation 4.3](credits.md#planetary-motion). With r = y − Bs and q = sᵀs,

       B ← B + (r sᵀ + s rᵀ)/q − (sᵀ r) s sᵀ/q².

   Rebuild H at the new state. Reject a zero displacement or unresolved search.
5. Require peak corner acceleration ≤ √τ GM/R² for spherical reference radius R and radial
   iteration tolerance τ = 10⁻¹². For a smooth mode with squared frequency GM/R³, the work scale
   associated with a fractional force error η is proportional to η² GM²/R. This gives a numerical
   target of η = 10⁻⁶. Softer modes require a separate displacement check. This criterion supplies
   no bound on future motion. Reject after 128 updates. Before publication compare each component
   mass at each point exactly to the prescribed value and check totals per occupied shell. Rebuild
   the layout from the actual corners and apply the requested empty margin. Report the spherical
   reference and its own iteration count separately from occupied totals and relaxation iterations.

The line search, matrix shift and iteration limits are numerical choices. They give no theorem of
convergence or uniqueness for this material or mesh. Failure to build the S01 index or evaluate
the forces aborts the solve immediately. Index errors include allocation failures, so retrying
with a smaller displacement could change the planet in response to memory pressure.
No partial planet is published. Each gravity evaluation integrates all pairs of occupied volumes.

### Dense solver capacity

Each shell starts with 12 vertices and 20 triangular faces. Each refinement adds one midpoint
per edge (3/2 times the face count) and quadruples the face count. With N shells at level L,
including the center, the shared vertex count is n = 1 + N(10 × 4ᴸ + 2).
The gravity tangent, pressure plus gravity tangent and Cholesky workspace together need
3(3n)² binary64 values. The [desktop presets](../@engine/src/planet-run/fn/PlanetModel.cpp)
use four shells and n = 49, 169 or 649, so these matrices occupy 0.495, 5.883 or 86.765 MiB.
The factorization costs O(n³). Its workspace preserves the assembled matrix for diagonal retries.

The [solver limit](../@simulation/src/initial-equilibrium-tangent/constant/MaximumTangentNodeCount.hpp)
also covers the radial study below at N = 64, L = 0. Its 769 vertices require 121.82 MiB for the
three arrays. Reject larger meshes before the radial solve and check the actual count before
allocating the tangent. For example, 16 shells at level 3 would require 22,795,458,264 bytes.
This storage budget applies only to the 3D solve. The S06 radial checks use separate storage.

## Reproduction and limits

For the spherical projection alone, at revision `3b6ef743` on macOS arm64 with Apple Clang 21, call
`initialEquilibrium::solve({}, 4, level, 0)` for levels 0, 1 and 2. Assemble S01 in returned order at revision one. Recover S04 from the fields.
Compute the [S10 gravity](motion-gravity.md), connect the conforming motion mesh and evaluate both
pressure and gravity accelerations. For the uniform-shell comparison use `initialPlanet::prepare({}, 4)`,
`hydrostatic::solveRadial` and `hydrostatic::buildHydrostaticGeometry` with that solution's shell
component masses, volumes and energies. Both controls use zero velocities, zero mixing and zero elapsed time.
All comparisons use the same material law, tested separately in [the material checks](initial-evidence.md).

At `3b6ef743` the 21 S07 sweeps gave R = 6,307,097.576799 m, central pressure 157.861746348 GPa,
internal energy 1.842492019 × 10³¹ J, spherical W = −1.686958837 × 10³² J and relative radial virial
error 4.08 × 10⁻¹³. S06 alone gives R = 6,295,578.911306 m and 155.523099761 GPa. Changing the
initial representation changes the predicted volume and energy before any motion or exchange.
Across the three meshes, the largest shell component mass error was 6.54 × 10⁻¹⁶ relative or less.
Recovered pressure and specific entropy differed from their targets by at most 0.00744 Pa and
1.15 × 10⁻¹⁰ J/(kg K). The largest initial occupied pressure was 151.169678612 GPa.
The [silicate extension past 136 GPa](forsterite.md#range-and-purpose) remains an assumption.

For a separate numerical reference use the same S04 inversion, start all pressures at 80 GPa, solve
for b using a bracketed root on [a, 10⁷ m] and integrate in t using ρ(t) = (dm/dt)/(4π r² d).
Use G m ρ d/r² for the weight integrand. At four shells, switching from 24 to 48 Gauss–Legendre
nodes with a 10⁻¹³ relative fixed point threshold changed the pressures by at most 0.000092 Pa.
The 48-node calculation and production pressures differed by at most 0.094 Pa, within the sum of
the two iteration tolerances at the respective pressures. For a spatial sensitivity check change
only shell count at angular level zero. The [independent pressure-coordinate reference](planet-reference.md#starting-measurements)
uses the same S04, with 1,024 subdivisions.

| Shells | Equivalent radius (m) | Central pressure (GPa) |
| ---: | ---: | ---: |
| 4 | 6,307,097.58 | 157.861746 |
| 8 | 6,323,547.31 | 159.445063 |
| 16 | 6,326,316.94 | 159.929161 |
| 32 | 6,328,548.65 | 160.041116 |
| 64 | 6,329,848.75 | 160.070128 |
| Independent reference | 6,330,314.42 | 160.080732 |

For the 3D virial replace W by the actual S10 potential energy including self interactions.
For each owner's tangent plane use its centroid direction. The transverse column is the mass-weighted
root mean square of the **owner mean** tangential accelerations. The force residual is the maximum of
|**a**ₚ + **a**g| / |**a**g| on owners after projection through the mass matrix.

| Volumes | Uniform peak (m/s²) | Projected peak (m/s²) | Projected transverse (m/s²) | Projected force residual | Signed 3D virial / abs(W) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 15.9889 | 0.6492 | 0.07817 | 0.05434 | +0.004242 |
| 800 | 15.1585 | 0.5944 | 0.05273 | 0.03450 | +0.000383 |
| 3,200 | 14.8079 | 0.7687 | 0.04520 | 0.04003 | +0.000037 |

The initial imbalance is smaller but finite. Angular refinement at fixed radial resolution does not
monotonically reduce the worst corner acceleration. The free boundary remains faceted. Neither the
radial virial nor an integrated force bound implies long-term stability.

## Three-dimensional check

To isolate spatial error at the projected positions, assemble the consistent mass matrix M and the
columns ∂Vₑ/∂x of the pressure load matrix B. Hold the masses fixed. With gravitational force f, minimize
(Bp + f)ᵀ M⁻¹ (Bp + f) over unrestricted element pressures. Divide by total mass and take
the square root. A Cholesky solve followed by a singular value decomposition with a relative cutoff
of 10⁻¹² gives ranks 128, 458 and 1,778 for the three meshes. The smallest retained singular value
exceeds 0.003 of the largest. Even this relaxation of S04 leaves 0.03650, 0.04531 and 0.05209 m/s².
This diagnostic explains the need to vary the positions. Its fitted pressures never enter S07.

For the full solve use the same four shells and levels at `a507b894`. Compare each final signed
determinant with its own projected determinant. Sum actual tetrahedron volumes for the equivalent
radius. Measure elapsed seconds for the solve alone with no batch callback on a shared M3 Max.
The number of updates excludes the first force evaluation and rejected trials.

| Volumes | Updates | Seconds | Peak (m/s²) | Radius (km) | V/V₀ min–max | Highest pressure (GPa) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 12 | 6.64 | 3.252 × 10⁻⁶ | 6,309.825 | 0.98315–1.01797 | 160.8166 |
| 800 | 21 | 56.57 | 8.216 × 10⁻⁶ | 6,307.881 | 0.97390–1.03342 | 165.0834 |

At 200 volumes the signed virial ratio was −1.14 × 10⁻⁹. To check motion, start fresh from the same
solve for a 10 s root interval and for six successive 100 s root intervals. Use seed 42 with amplitude 0
and seeds 42 and 43 with amplitude 0.01. Compare positions at matching material corners, then take the maximum.
At 10, 100 and 600 s the unmixed displacements were 0.000163, 0.0113 and 0.272 m. The seeded
differences from that run were 3.38, 263 and 972 m for seed 42 and 5.68, 443 and 1,604 m for seed 43.
At the prescribed site (−2496000, 1872000, 2340000) m, the owner mean initial transverse acceleration
was 5.25 × 10⁻⁸ m/s². Its changes were 0.00373 and 0.00637 m/s², decreasing to 0.00187 and
0.00318 m/s² at half amplitude. This is a sensitivity check on the stated revision.
