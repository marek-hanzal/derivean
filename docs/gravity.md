# Self-gravity of a material inventory

## Source identity

[`assembleGravityField`](../@simulation/src/gravity/fn/Gravity.hpp) accepts the immutable `MaterialFields` of one [S01 inventory](matter.md#committed-inventory). It retains that very object and computes one mass in kg per tetrahedron with S01’s compensated component sum in key order. All corners remain in the original planet frame in metres. A source occupies its actual volume with uniform density equal to mass divided by volume. Neither a thermodynamic reference density nor a mean over a spatial cell enters this calculation. Empty space contributes no mass.

S01 owns geometry validation, including the exclusion of overlapping interiors at spatial handoff. Supply a validated inventory and keep it immutable throughout its lifetime. Assembly checks column bounds before taking component spans and rejects invalid mass, volume or density. The private constructor prevents callers from pairing a mass vector with unrelated geometry. Building a field takes a linear pass over points and components and retains one additional binary64 value per point. There is no spatial resampling or independent world state.

- A missing source fails. An explicitly empty S01 inventory gives zero potential, zero acceleration, zero energy and an empty force list. A zero acceleration in a nonempty field can coexist with a strictly negative potential.
- Keep the returned `GravityView` for repeated queries. Compare `field->fields` with the exact source handle before pairing readings with other data. Two candidates can share a revision number. Rebuilding the spatial index alone preserves the source handle.
- Bind every candidate to its own sources. Recompute affected outputs before a dependent operation, including at distant positions. Propagate any failed required calculation to [sample rejection](architecture.md#requests-and-publication). A published reader uses the published fields. Previous handles remain readable without mutating the new sample. The evaluation has no time step and works identically on the initial inventory and at either time scale.

## Point query

The [isolated Newtonian solution](credits.md#isolated-gravitational-field) has ∇²Φ = 4πGρ and Φ → 0 at infinity. For a probe at **x** and a source position **y**, write **d** = **y** − **x**. Linearity gives

- Φ(**x**) = −G Σᵢ ∫ᵥᵢ ρᵢ / |**d**| dV in J/kg.
- **g**(**x**) = −∇Φ(**x**) = G Σᵢ ∫ᵥᵢ ρᵢ **d** / |**d**|³ dV in m/s².

[CODATA](credits.md#physical-constants-and-blackbody-color) gives G = (6.67430 ± 0.00015) × 10⁻¹¹ m³ kg⁻¹ s⁻². The solver uses the central value. Its standard uncertainty scales all computed values together and does not set a numerical tolerance. This instantaneous Newtonian model assumes weak fields and nonrelativistic motion. It uses no periodic copies, radial profile, external attraction or smoothing length. Thermal state matters only through the input mass distribution.

[`gravityAt`](../@simulation/src/gravity/fn/GravityAt.cpp) accepts a finite position, including points beyond the spatial index. For bounded density the volume element near the probe scales as distance squared times radial thickness. The potential and acceleration integrals therefore converge even on a face, an edge or a vertex. The [single-source calculation](../@simulation/src/gravity/fn/TetrahedronGravity.hpp) handles those limits. The query visits each source once in point order and accumulates separate [TwoSum](credits.md#geometry-and-numerical-methods) residuals for the potential and the three signed components. This takes linear time and fixed summation storage. It never requests the volume interactions.

Reject unresolved contributions, nonnegative potential from a positive finite source at a finite position, non-finite vectors and unrepresentable totals. The sum does not discard small components or force a near-zero result to zero. A caller can use the magnitude and all three components from one sample. The direction of a zero vector is undefined.

## Mechanical results

[`gravityMechanics`](../@simulation/src/gravity/fn/GravityMechanics.cpp) requests the [volume calculation](../@simulation/src/gravity/fn/IntegrateGravity.hpp) for the retained field. Each result uses the S01 point index and the exact S01 centroid **c**ᵢ. In the [same convention](credits.md#isolated-gravitational-field),

- **F**ᵢ = ∫ᵥᵢ **g** dm in N and the mass-weighted acceleration is **F**ᵢ / mᵢ in m/s². Evaluating **g** at **c**ᵢ generally gives a different answer.
- Apply **F**ᵢ at **c**ᵢ with the couple **τ**ᵢ = ∫ᵥᵢ (**x** − **c**ᵢ) × **g** dm in N·m. The full moment about **o** is Σᵢ ((**c**ᵢ − **o**) × **F**ᵢ + **τ**ᵢ). Equal and opposite pair forces alone cannot establish angular momentum balance.
- U = ½ ∫ Φ dm in J counts each unordered mutual interaction once. Each volume also contributes its own negative ½ ∫ᵥᵢ Φᵢ dm, where Φᵢ is due to that volume alone. Internal pairs exert zero net self force and torque by equal and opposite central attraction. No energy is added to the [thermal inventory](thermodynamics.md).

Check field identity, cardinality, centroids, finite mechanical outputs and energy signs before returning the complete result. Integration failure has no partial output. This calculation neither applies forces nor updates the geometry, momentum, clock or temperature.
