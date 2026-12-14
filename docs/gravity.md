# Self-gravity of a material inventory

## Source identity

[`assembleGravityField`](../@simulation/src/gravity/fn/Gravity.hpp) accepts the immutable `MaterialFields` of one [S01 inventory](matter.md#committed-inventory). It retains that very object and computes one mass in kg per tetrahedron with S01’s compensated component sum in key order. All corners remain in the original planet frame in metres. A source occupies its actual volume with uniform density equal to mass divided by volume. Neither a thermodynamic reference density nor a mean over a spatial cell enters this calculation. Empty space contributes no mass.

S01 owns geometry validation, including the exclusion of overlapping interiors at spatial handoff. Supply a validated inventory and keep it immutable throughout its lifetime. Assembly checks column bounds before taking component spans and rejects invalid mass, volume or density. The private constructor prevents callers from pairing a mass vector with unrelated geometry. Building a field takes a linear pass over points and components and retains one additional binary64 value per point. There is no spatial resampling or independent world state.

- A missing source fails. An explicitly empty S01 inventory gives zero potential, zero acceleration, zero energy and an empty force list. A zero acceleration in a nonempty field can coexist with a strictly negative potential.
- Keep the returned `GravityView` for repeated queries. Compare `field->fields` with the exact source handle before pairing readings with other data. Two candidates can share a revision number. Rebuilding the spatial index alone preserves the source handle.
- Bind every candidate to its own sources. Recompute affected outputs before a dependent operation, including at distant positions. Propagate any failed required calculation to [sample rejection](architecture.md#requests-and-publication). A published reader uses the published fields. Previous handles remain readable without mutating the new sample. The evaluation has no time step and works identically on the initial inventory and at either time scale.

The [graph bindings](../@simulation/src/gravity-graph/fn/GravityGraph.hpp) take one region of sources per pass. The probe and mechanics nodes check that the working field retains exactly those sources. Before acceptance, `validateProjection` compares the ordered S01 columns with the projected inventory. A successful [commit](../@simulation/src/matter/fn/CommitMatter.cpp) creates a new inventory object. Assemble the reading again from that handle after publication.

## Point query

The [isolated Newtonian solution](credits.md#isolated-gravitational-field) has ∇²Φ = 4πGρ and Φ → 0 at infinity. For a probe at **x** and a source position **y**, write **d** = **y** − **x**. Let ∫ᵢ denote integration over the occupied volume of source i. Linearity gives

- Φ(**x**) = −G Σᵢ ∫ᵢ ρᵢ / |**d**| dV in J/kg.
- **g**(**x**) = −∇Φ(**x**) = G Σᵢ ∫ᵢ ρᵢ **d** / |**d**|³ dV in m/s².

[CODATA](credits.md#physical-constants-and-blackbody-color) gives G = (6.67430 ± 0.00015) × 10⁻¹¹ m³ kg⁻¹ s⁻². The solver uses the central value. Its standard uncertainty scales all computed values together and does not set a numerical tolerance. This instantaneous Newtonian model assumes weak fields and nonrelativistic motion. It uses no periodic copies, radial profile, external attraction or smoothing length. Thermal state matters only through the input mass distribution.

[`gravityAt`](../@simulation/src/gravity/fn/GravityAt.cpp) accepts a finite position, including points beyond the spatial index. For bounded density the volume element near the probe scales as distance squared times radial thickness. The potential and acceleration integrals therefore converge even on a face, an edge or a vertex. The [single-source calculation](../@simulation/src/gravity/fn/TetrahedronGravity.hpp) handles those limits. See the [tetrahedron method](gravity-kernel.md) for the boundary and distant evaluations. The query visits each source once in point order and accumulates separate [TwoSum](credits.md#geometry-and-numerical-methods) residuals for the potential and the three signed components. This takes linear time and fixed summation storage. It never requests the volume interactions.

Reject unresolved contributions, nonnegative potential from a positive finite source at a finite position, non-finite vectors and unrepresentable totals. The sum does not discard small components or force a near-zero result to zero. A caller can use the magnitude and all three components from one sample. The direction of a zero vector is undefined.

## Mechanical results

[`gravityMechanics`](../@simulation/src/gravity/fn/GravityMechanics.cpp) requests the [volume calculation](../@simulation/src/gravity/fn/IntegrateGravity.hpp) for the retained field. Each result uses the S01 point index and the exact S01 centroid **c**ᵢ. In the [same convention](credits.md#isolated-gravitational-field),

- **F**ᵢ = ∫ᵢ **g** dm in N and the mass-weighted acceleration is **F**ᵢ / mᵢ in m/s². Evaluating **g** at **c**ᵢ generally gives a different answer.
- Apply **F**ᵢ at **c**ᵢ with the couple **τ**ᵢ = ∫ᵢ (**x** − **c**ᵢ) × **g** dm in N·m. The full moment about **o** is Σᵢ ((**c**ᵢ − **o**) × **F**ᵢ + **τ**ᵢ). Equal and opposite pair forces alone cannot establish angular momentum balance.
- U = ½ ∫ Φ dm in J counts each unordered mutual interaction once. Each volume also contributes its own negative ½ ∫ᵢ Φᵢ dm, where Φᵢ is due to that volume alone. Internal pairs exert zero net self force and torque by equal and opposite central attraction. No energy is added to the [thermal inventory](thermodynamics.md).

Check field identity, cardinality, centroids, finite mechanical outputs and energy signs before returning the complete result. The [volume integration contract](gravity-interaction.md) defines refinement, tolerances and rejection. Integration failure has no partial output. This calculation neither applies forces nor updates the geometry, momentum, clock or temperature.

## Independent cube control

Run `mise run test-core --only gravityField` and `.out/simulation/simulation-tests --only gravityField --verbose`. The [control](../@simulation/test/gravity/GravityFieldTests.cpp) fills a cube of side L = 1 m with six tetrahedra of 1,000 kg each. Density is 6,000 kg/m³. The analytical comparison uses the whole rectangular volume. This shape has no approximation error from representing a curved boundary.

In units of L, let A(h) be the integral of 1/√(h² + u² + v²) over the unit square. Integrate first in u to get asinh(1/√(h² + v²)). Integration by parts in v gives A(0) = 2 asinh(1) and A(1) = 2 asinh(1/√2) − π/6. This is a direct derivation from the [isolated volume integral](#point-query).

- At the origin, the cube occupies the positive octant. Integrate the X component along X first. Its value is GρL [A(0) − A(1)]. Permutation symmetry gives the other two components. Translating the cube one side towards negative X reverses only the X component at that fixed corner.
- For the potential integrate div(**y** / |**y**|) = 2 / |**y**|. Each of the three opposite faces contributes A(1) and the near faces have zero flux. A vanishing sphere around the corner has vanishing flux. Thus Φ = −3GρL² A(1)/2. At the center, eight copies scaled by ½ double the potential and the acceleration cancels.
- The absolute comparison scales are GρL² and GρL. Allow 256 binary64 epsilons of each scale for six well-shaped sources, four faces per source, transcendental functions and summation. This is a regression allowance for this geometry, including the zero at the center. It gives no global relative error guarantee near cancellation. Neither this allowance nor an observed residual is a softening length.

For a separate numerical check, split the positive cube by the largest coordinate. On the X region write **y** = t(1,u,v) with Jacobian t² and integrate t from 0 to 1. Adding the three permutations leaves square integrands −3/(2s) for normalized potential and (1 + u + v)/s³ for each normalized acceleration component, where s = √(1 + u² + v²). Composite midpoint integration with 256, 512 and 1,024 intervals per side gave absolute potential errors 5.51 × 10⁻⁷, 1.38 × 10⁻⁷ and 3.44 × 10⁻⁸. Component errors were 1.72 × 10⁻⁶, 4.29 × 10⁻⁷ and 1.07 × 10⁻⁷. The tests compare against the closed form.

A single tetrahedron from the cube tests the distinction between local and mean acceleration. Its point reading at the centroid is nonzero, while the mean self acceleration, force and torque are exactly zero. Its self energy equals the total gravitational energy and leaves the assigned −500 J of internal energy unchanged.

The cancellation control puts a 1 kg source between two reflected 2⁶⁰ kg sources in summation order. In this binary geometry the reflected contributions are exact opposites. The small vector must survive exactly. A separate underflow case makes the second mass the smallest positive binary64 number in kg. An unresolved contribution must fail the whole query with its source index.
