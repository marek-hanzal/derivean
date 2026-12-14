# Gravity on refined material

## Mass density and source identity

S05 takes one constant mass density per occupied tetrahedron from the immutable, validated inventory. It sums the component kilograms and divides by the actual tetrahedron volume in cubic metres. The initial S08 state and exact restrictions of its constant fields satisfy this premise. A density jump is represented by distinct occupied tetrahedra on the two sides. Geometry, vacuum and the mass on either side enter the same Newtonian sum. Pressure, temperature, phase and the act of observing a site supply no additional gravity sources. [Source contract](gravity.md#source-identity)

A [private S09e restriction](material-refinement.md#restriction-and-acceptance) preserves the support and bounds the density change from rounding child integrals. A nonzero component gradient remains a gradient when restricted. S05 rejects such a source both before and after the operation, including the case where two component gradients could cancel in total density. Energy and momentum gradients alone do not change the mass sources. [Assembly](../@simulation/src/gravity/fn/AssembleGravityField.cpp)

Assemble the field from the exact published material-fields handle. A private partition can share the revision number with its parent and retain some owner indices. Point samples and volume resultants from the two handles are measurements of different candidates. The graph checks identity before using the field. Rebuilding the index alone can retain the original inventory handle. [Graph bindings](gravity.md#source-identity)

## Error from restriction

Let `e` be the largest relative change in mass density admitted by S09e in the affected material. Exact partitioning leaves the support fixed. The positive inverse-distance kernel bounds the relative change in the magnitude of the true potential by `e` at each probe. The corresponding change in the acceleration vector has the absolute bound `e G ∫ ρ(y)/|y−x|² dV` over the changed support. A relative bound on the resulting vector may be meaningless near a cancellation. A ball of radius `D` centred on the probe and enclosing the changed support gives a conservative upper bound `4π e G ρmax D`, with `ρmax` an upper density bound on that support. All these estimates concern the represented mass distribution. The point kernel, individual volume integrals and mutual tree carry their own numerical errors. For an energy product, remapping both sides changes it by at most `2e + e²` relative to the inverse-distance integral. [Restriction accounting](material-refinement.md#restriction-and-acceptance) · [Newtonian integral](gravity.md#point-query) · [Mutual tree](gravity-tree.md)

## Point and volume readings

`gravityAt` evaluates the local vector at a position in metres, including in vacuum. A volume result gives `F/m`, the mass-weighted vector average over one entire material tetrahedron. Its magnitude is the magnitude of that average vector. A neighbourhood clipped by a query region generally covers different material from the full owners. The forces of those full owners do not determine its clipped mean. Label the local vector and the owning-volume result separately. [Mechanical results](gravity.md#mechanical-results)

For a separately defined volume-weighted mean over a ball centred at the probe, including vacuum, Newton's shell theorems permit an exact change of the integration kernel. With `d = y − x` and ball radius `R`, integrating over the ball first replaces the point kernel `d/|d|³` with `d/max(R,|d|)³`. For sources outside the ball the kernels agree. The source contribution from inside has a linear kernel, so only its first mass moment about the probe is needed. A point reading equals this vector mean whenever density within the ball is radially symmetric. With density bounded inside by `ρmax`, integrating the magnitude of the kernel difference over the ball gives `3πGρmax R` as an absolute error bound on using the point reading. These identities apply to that ball and to vector averages. [Newton, Book I, §XII, propositions LXX–LXXIV](credits.md#spherical-gravity-controls)

## Reproducing the controls

Run `mise run test-integration --only gravitySpheres` or `.out/simulation/simulation-tests --only gravitySpheres --verbose`. The control bodies are synthetic S01 inventories in the test target. They use the S05 production field and mechanics and the exact S09e world restriction.

### Homogeneous sphere

The [equal-volume sphere fixture](gravity-spheres.md#geometry) represents `10²² kg` at `4000 kg/m³` with 80 tetrahedra. Compare the Newtonian analytical sphere and an independent calculation over the boundary of the stored shape. S09e locally restricts owners 0, 37 and 79. The same six probe coordinates are tested before and after the operation, from the centre to twice the equal-volume radius. The sampled change on macOS arm64 was at most `2.5 × 10⁻¹⁶ m/s²` and `1.2 × 10⁻¹⁰ J/kg`. The allowances `10⁻¹³ m/s²` and `10⁻⁸ J/kg` cover summation and per-source kernel rounding at the same gravitational scale. The surface geometry still differs from a sphere. The acceleration error against the smooth sphere was `2.24 × 10⁻⁴ m/s²` at half radius, `8.41 × 10⁻³ m/s²` at one radius and `2.78 × 10⁻⁵ m/s²` at twice the radius. [Radial checks](../@simulation/test/gravity-spheres/RadialChecks.hpp)

### Density contrast across a face

Use corners `(−2,0,0)`, `(2,0,0)`, `(0,1,0)`, and `(0,0,1)` in metres. The initial density is `6000 kg/m³`. Its longest edge partitions at the origin, preserving the homogeneous control. In a separate input on the same two supports, prescribe `3000 kg/m³` on the negative X side and `9000 kg/m³` on the positive side. Total volume is `2/3 m³` and total mass is `4000 kg` in all four cases. The new distribution moves the mass centroid from `x=0` to `x=0.25 m`. Restrict both halves once more and check that each still contributes its original distribution. The density jump is a prescribed difference between the two controls. The restriction itself merely partitions the support. A separate input with a nonzero affine mass gradient is rejected by S05 before and after restriction. [Fixture and comparisons](../@simulation/test/gravity-spatial/GravityPartitionTests.cpp)

Use the [independent face-potential reference](gravity-spheres.md#stored-shape-reference) for each homogeneous half with its own density. At the interface point `(0,0.25,0.25) m`, the X component changes by `+6.522801203 × 10⁻⁷ m/s²` when the density contrast is imposed. The fixed-mass change persists in vacuum at `(4,2,−1) m` with vector magnitude `1.34 × 10⁻⁹ m/s²`. The reference at four and eight panels per edge differs by at most `7.3 × 10⁻²⁰ m/s²` and `1.4 × 10⁻²⁰ J/kg` over the probes. The point comparison allows `3 × 10⁻¹⁹` in each of those units. There is no changed outer shape in this experiment.

For the force and torque on receiver A with centroid `c`, integrate the source potential on its closed surface with outward normal `n`. The integrands are `−ρA ΦB n` and `−ρA ΦB (x−c)×n`. The latter follows from applying the divergence theorem component-wise. The derivative of the lever arm vanishes in the antisymmetric cross product. Integrate the forward and reverse directions independently. Evaluate [self and mutual energies from the dilation derivative](gravity-spheres.md#stored-shape-reference) at fixed density. With both densities set to `1 kg/m³`, use composite [seven-point Gauss–Legendre quadrature](credits.md#spherical-gravity-controls) with eight and sixteen panels in each target face coordinate and each source edge. The observed changes were below `2.5 × 10⁻¹⁸ N`, `1.5 × 10⁻¹⁸ N·m` and `1.7 × 10⁻¹⁸ J` in the dilation derivative. Multiply by the density product in SI for each ordered term. [Boundary integration](../@simulation/test/gravity-spatial/GravityPartitionReference.cpp)

| Inventory | Binding energy reference (J) | Absolute solver error (J) | Maximum force error per half (N) | Maximum intrinsic torque error per half (N·m) |
| --- | ---: | ---: | ---: | ---: |
| One homogeneous parent | −9.418599235 × 10⁻⁴ | 3.74 × 10⁻¹³ | — | — |
| Two homogeneous children | −9.418599235 × 10⁻⁴ | 4.60 × 10⁻¹¹ | 8.61 × 10⁻⁹ | 1.83 × 10⁻⁹ |
| Two children with contrast | −1.021288190 × 10⁻³ | 3.53 × 10⁻¹¹ | 6.46 × 10⁻⁹ | 1.37 × 10⁻⁹ |
| Four children after restricting the contrast | −1.021288190 × 10⁻³ | 4.44 × 10⁻¹¹ | 5.16 × 10⁻⁹ | 1.17 × 10⁻⁹ |

The residual allowances are `2 × 10⁻¹⁰ J` for total energy, `6 × 10⁻¹¹ J` for each checked self energy, `2 × 10⁻⁸ N` for force and `4 × 10⁻⁹ N·m` for torque on each half. These cover the reference changes and the measured discrepancies of the independent volume integrations. The sum of internal forces on the complete body was exactly zero in all four fixtures. The torque about the shared world origin includes both the centroid couples and the forces with their lever arms. Its largest residual was `6.1 × 10⁻²⁰ N·m`. The net force and torque allowances are `2 × 10⁻¹⁸ N` and `2 × 10⁻¹⁸ N·m`, within small binary64 roundoff multiples of the individual loads and metre-scale arms. The reference checks the law and transfer over the specified finite supports.

## Initial planet diagnostic

On macOS arm64 at `c0c59141`, use the [production S08 initializer](../@engine/src/seeded-planet/fn/InitializePlanet.hpp) with default physical parameters, seed 42, four radial shells, one angular refinement, 16 Deep Time steps and one worker. At `k=0`, [read the occupied owner](../@world/src/matter-query/fn/ReadMatter.hpp) at `(−2496000,1872000,2340000) m`. Restrict only that owner, number 403, with the default S09e metric and tolerances. The private candidate grows from 800 to 803 sources. Independently assemble and integrate S05 over the candidate with the same clocks and positions.

| Probe | Original potential (J/kg) | Original acceleration vector (m/s²) | Magnitude of acceleration change (m/s²) |
| --- | ---: | --- | ---: |
| Occupied `(−2496000,1872000,2340000)` m | −71669845.55750082 | (3.965799230, −2.985463235, −3.720008754) | 9.93 × 10⁻¹⁶ |
| Vacuum `(−4992000,3744000,4680000)` m | −43419303.68693642 | (3.547192825, −2.671257646, −3.327005969) | 6.28 × 10⁻¹⁶ |

Both potentials were identical in binary64. The total binding energy changed by `1.18 × 10²² J` on an original `−1.679044338 × 10³² J`, a relative difference of `7.01 × 10⁻¹¹`. Sum the four child forces and shift their centroid couples to the original centroid. The differences were `6.25 × 10¹⁶ N` and `7.10 × 10²² N·m`. With parent force magnitude `6.50 × 10²² N` and enclosing radius `1.872 × 10⁶ m`, those are `9.63 × 10⁻⁷` of the force and `5.84 × 10⁻⁷` of force times radius. The recomputation uses different integration domains and hierarchical grouping. The S09e remap separately enforces the represented-density and energy budgets. This is a fixed-shape sensitivity measurement on the baseline, without the live refinement policy or a time advance.

In that run S08 took `3.88 s`, one restriction took `0.38 ms` with `177612 bytes` of accounted candidate storage, and the fresh S05 integration took `2.95 s`. These local times include one initial solve, one private restriction and one subsequent mechanics evaluation. They describe a CPU diagnostic on the baseline planet.
