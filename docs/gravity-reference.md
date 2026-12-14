# Independent gravity check on an asymmetric inventory

Run the short integration suite, optional quadrature study and additional self-energy checks from the repository root.

```sh
mise run test-integration --only gravityReference
DERIVEAN_GRAVITY_REFINEMENT=1 .out/simulation/simulation-tests --only gravityReference --verbose
.out/simulation/simulation-tests --only gravityInteraction --verbose
```

[Assembly.hpp](../@simulation/test/gravity-reference/Assembly.hpp) commits three disjoint uniform [S01 tetrahedra](matter.md#committed-inventory). The first has two components. The positions in metres and component masses in kg fully define this isolated, static problem. There is no fitted surface, smoothing, random seed, clock step or density inferred from thermal state. The geometry under test is the stored shape itself.

| Body | Corners in metres | Mass in kg | Centroid in metres |
| --- | --- | ---: | --- |
| 0 | (0,0,0), (0,36,36), (36,0,36), (36,36,0) | 96 000 000 + 32 000 000 | (18,18,18) |
| 1 | (81,0,−9), (126,9,−18), (90,45,9), (99,9,36) | 80 000 000 | (99,15.75,4.5) |
| 2 | (−45,27,54), (−90,36,63), (−63,−9,54), (−54,18,90) | 48 000 000 | (−63,18,65.25) |

The system centre is (28.125,17.296875,22.640625) m. [DirectGravity.cpp](../@simulation/test/gravity-reference/DirectGravity.cpp) reads the immutable corners and component offsets, adds the integer masses and averages the four corners of each piece. It shares the input types, output schemas, elementary vector arithmetic and [central value of G](credits.md#physical-constants-and-blackbody-color) with the solver. The two calculations also share a [mathematical reduction for self energy](#self-energy). The uncertainty of G scales the solutions together. All errors below concern numerical evaluation of [isolated Newtonian gravity](credits.md#isolated-gravitational-field) at that fixed value.

## Independent integrals

For a target at x and source at y let d = y − x. Add −G dm/|d| to Φ and G d dm/|d|³ to g. For two distinct volumes integrate a second time over the receiver using the [extended-body force and torque integrals](credits.md#independent-volume-integration). At every receiver node add g dm to the force and (x − o) × g dm to the torque, once with o at its own centroid and separately with o at the system centre. Accumulate half Φ dm over **ordered** pairs to obtain the mutual energy. The reverse interaction uses different sample sites. This makes net force and torque independent convergence diagnostics. Within each piece, exchanging x and y cancels both the force and the complete moment because the line of action is parallel to d.

[Quadrature.hpp](../@simulation/test/gravity-reference/Quadrature.hpp) uses [Fejér's second rule](credits.md#independent-volume-integration). Parameter n gives n−1 open cosine nodes on [0,1]. For independent unit interval coordinates t, s, r interpolate along an edge at t, then from the third vertex towards that edge at s, then from the fourth vertex towards the face at r. Cross sections scale with s on the triangle and r² in the volume. Hence normalized face and volume weights multiply the interval weights by 2s and 6sr² respectively. Receiver order n and source order n+2 give 6(n−1)³(n+1)³ Newton evaluations across the three bodies, 44 489 250 for n=14.

- Exterior probes use a direct volume sum of order 2n. For an interior or boundary probe split its containing tetrahedron into cones from the probe to each face. Replacing the opposite vertex by the probe gives the cone mass fraction as a signed determinant ratio. Zero-volume cones contribute zero. Boundary determinants are exact for the chosen small dyadic coordinates.
- In a cone the displacement is r times the displacement to a face node. The radial averages for potential and acceleration are ∫₀¹ 3r dr = 3/2 and ∫₀¹ 3 dr = 3. This removes the integrable singularity before evaluating the two remaining coordinates at order 8n. The exterior rule would need further refinement arbitrarily close to a face.

### Self energy

For two independent uniform positions in a volume of mass M, the self energy is −GM² E[1/|d|]/2. Both calculations use [Beck (2025), equation 1.186](credits.md#independent-volume-integration) at degree −1 to reduce this mean to disjoint sets. Each vertex-to-opposite-face mean has weight 0.3 and each opposite-edge mean has weight 0.6. In the equation the prefactor is 12/(5·4·3·2 V). Face area times height is 3V and the two edge lengths times their sine and perpendicular separation give 6V.

- The reference integrates the four point-triangle means and three products of opposite edges directly by Fejér quadrature at order 2n. It uses no production field samples, quadrature rules or sums.
- [Production](gravity-interaction.md#self-energy-of-a-uniform-tetrahedron) splits each parallelogram of edge differences into two triangles. Exact radial integration gives the apex potential as −3GM/2 times the triangle mean. [The solver](../@simulation/src/gravity-interaction/fn/BodyInteraction.cpp) evaluates four original vertex potentials and six auxiliary apex potentials analytically and returns (M/10) Σ Φ.

Agreement tests the numerical integration independently. An error in the shared identity could affect both results. The probe, mutual energy, force and moment integrals above and the mutual-energy rotation check below are independent of this identity.

For a separate closed check, body 0 is regular with edge a = 36√2 m. In Beck's equation 1.198 set p = −1. With u = asin(sin b/√(1+c)), the integral of √(1+c sec² θ) − 1 from 0 to b is H(c,b) = u + √c atanh(√c tan u) − b by direct substitution. Thus

```text
a E[1/|d|] = (36√2 H(1/2,π/4) + 32√(9/2) H(1/8,π/3)) / 5
           = 3.61408974109594
```

[ReferenceChecks.cpp](../@simulation/test/gravity-reference/ReferenceChecks.cpp) uses the [CODATA 2022](credits.md#physical-constants-and-blackbody-color) value independently. The result is −38 812.9900540535 J. The absolute numerical allowance of 2×10⁻⁹ J includes quadrature and binary64 accumulation. This closed check also relies on Beck.

### Checks independent of Beck's identity

The `gravityInteraction` suite supplies three other energy references. The differences below are absolute values for the [measured revision](#measured-accuracy-and-acceptance-budgets).

- [TranslatedPair.cpp](../@simulation/test/gravity-interaction/TranslatedPair.cpp) derives the [separation distribution](gravity-interaction.md#independent-checks) from the difference of two uniform barycentric vectors. Its 14 sign partitions recover the face and edge domains by a separate argument. For the 20 000 kg skew tetrahedron, composite two-point integration with 12 and 24 subdivisions per axis gives −0.03269952489134 and −0.03269952678970 J. Production differs from the finer value by 1.28e−10 J against a 3e−9 J allowance. Three displacements of a 50 000 kg copy also test mutual energy, force and both couples.
- [Six tetrahedra](../@simulation/test/gravity-interaction/GravityInteractionTests.cpp) form a uniform 60 000 kg cube of side 1 m. [Seidov and Skvirsky (2000), equation 32](credits.md#gravity-of-pairs-of-finite-volumes) gives −0.226136147084 J. The difference of 1.00e−8 J is below 2.26e−5 J. This checks self and mutual energies together, so errors in individual terms can cancel.
- The [1 kg wedge](../@simulation/test/gravity-interaction/GravityRangeTests.cpp) occupies 0 ≤ z ≤ 2⁻⁴⁰ y, 0 ≤ y ≤ x ≤ 1 in metre coordinates. Integrating its projected density 6y gives a [planar limit and a bound for finite thickness](gravity-interaction.md#self-energy-checks). Production differs from −1.58925916019727e−10 J by 1.14e−22 J, within 1.15e−21 J. Rotating and tripling the lengths at fixed mass divides the limit and allowance by three. The measured difference is 3.81e−23 J.

Two other checks measure consistency. Bisecting the skew tetrahedron changes its total energy by 3.10e−10 J including the children's mutual term. All 24 vertex orders of a separate 1 000 kg tetrahedron at each of three heights pass against order-512 Fejér values. Those targets share Beck's identity.

## Refinement and sensitivity

The optional sweep uses n = 6, 8, …, 22. These are maximum absolute differences from n=22 at unchanged geometry. Vector errors are Euclidean norms. Direction uses atan2 of the cross-product norm and dot product. All eight probes have nonzero acceleration. The final two columns give the actual residual norms at each level, with zero as the exact reference.

| n | Φ (J/kg) | g (m/s²) | Magnitude error (m/s²) | Angle (rad) | Total energy (J) | Self energy (J) | Force (N) | Couple (N·m) | Moment about system centre (N·m) | Net force (N) | Net torque (N·m) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 2.91e−12 | 2.80e−12 | 1.31e−12 | 6.96e−7 | 2.49e−2 | 1.07e−3 | 3.76e−3 | 1.20e−1 | 8.86e−2 | 1.79e−3 | 1.07e−1 |
| 10 | 3.26e−16 | 1.02e−15 | 5.17e−16 | 2.48e−10 | 6.89e−7 | 4.25e−8 | 9.50e−7 | 6.28e−5 | 1.42e−5 | 1.17e−6 | 1.30e−5 |
| 14 | 1.37e−17 | 6.03e−19 | 3.94e−19 | 4.29e−13 | 1.22e−9 | 4.37e−11 | 4.07e−10 | 6.85e−9 | 4.38e−9 | 4.39e−10 | 5.87e−9 |
| 18 | 1.67e−17 | 4.48e−19 | 2.88e−19 | 6.03e−13 | 8.73e−11 | 1.13e−10 | 5.60e−13 | 6.74e−12 | 2.04e−12 | 4.05e−13 | 5.15e−12 |
| 20 | 1.05e−17 | 4.21e−19 | 1.22e−19 | 1.98e−13 | 1.89e−10 | 2.62e−10 | 8.47e−13 | 1.24e−12 | 5.22e−12 | 7.955e−13 | 4.17e−12 |
| 22 | — | — | — | — | — | — | — | — | — | 6.13e−13 | 5.25e−12 |

The short test uses n=14. The extended test checks all orders 14 through 20 against 22 with absolute budgets 2e−16 J/kg, 5e−18 m/s², 5e−12 rad, 1e−8 J for total and mutual energy, 2e−9 J for self energy, 2e−9 N and 5e−8 N·m. These allow several times the measured spread including nonmonotone rounding at the finest orders. The observed convergence estimates apply only to this fixture.

The far probe at (13500,−9000,4500) m has a signal of only 6.04e−11 m/s². Its changes can fall below the aggregate limits even when they exceed the production comparison budgets. The optional sweep prints and checks the following absolute differences separately for probe 7. The vector column measures the norm of the difference, while the magnitude column measures the absolute difference of the norms.

| Order against 22 | Potential (J/kg) | Vector (m/s²) | Magnitude (m/s²) |
| ---: | ---: | ---: | ---: |
| 14 | 1.48231e−21 | 2.16006e−25 | 0 |
| 16 | 8.47033e−22 | 2.83313e−25 | 1.03398e−25 |
| 18 | 2.11758e−22 | 1.42465e−25 | 1.03398e−25 |
| 20 | 4.44692e−21 | 1.87964e−25 | 2.58494e−26 |

For each row the reference change must stay below 2e−20 J/kg and 2e−24 m/s² for both acceleration measures. These limits allocate one tenth of the [far probe comparison](../@simulation/test/gravity-reference/CheckProbes.hpp) to reference drift. They cover at least four times the measured spread in potential and seven times the spread in acceleration. At order 14 the magnitudes agree in binary64 even though the vectors differ.

As a sign and lever check, rotate only body 1 around its centroid about +Y and commit each perturbed inventory. For an infinitesimal rotation, virtual work gives τᵧ = −dU/dθ since δx = δθ eᵧ × (x − c₁). Rigid rotation preserves self energy. At n=14 the central differences of mutual energy for steps 1/64 and 1/128 rad give −59.33726542 and −59.33944031 N·m. The discrepancy falls fourfold, within 0.004 and 0.001 N·m. Subtract the quadratic term using (4D(h/2) − D(h))/3. The resulting −59.34016528 N·m agrees with the direct −59.34016517 N·m to 1.2e−7 N·m. A 2e−6 N·m allowance covers the remaining fourth-order term and amplification of the measured energy spread by 1/h.

## Can self-gravity spin up the whole assembly?

[GravityReferenceTests.cpp](../@simulation/test/gravity-reference/GravityReferenceTests.cpp) evaluates [gravityAt and gravityMechanics](gravity.md) on the same committed fields. For each reported force F, application point p and couple C, form (p − c) × F + C about the independent system centre c. Sum forces and torques in the planet frame, then compare in the original frame. These [separate balance checks](credits.md#gravity-of-pairs-of-finite-volumes) use the actual inputs for future mechanics.

| Body | Direct force (N) | Direct couple at centroid (N·m) | Direct torque about system centre (N·m) |
| --- | --- | --- | --- |
| 0 | (58.997506, −2.934985, 7.714191) | (4.758547, −1.770490, −0.794989) | (−3.437578, −197.449603, −12.560884) |
| 1 | (−107.247428, 2.683252, 18.829756) | (3.175824, −59.340165, 27.091400) | (22.724407, 551.636262, 51.368495) |
| 2 | (48.249922, 0.251734, −26.543947) | (10.103100, 8.731541, 18.057348) | (−19.286829, −354.186658, −38.807612) |

Each body exchanges angular momentum. Keeping the same forces at their centroids and dropping all three couples leaves a spurious (−18.03690, 52.38829, −44.34999) N·m in production, norm 70.97031 N·m. The reference predicts 70.96603 N·m. The net force is unchanged. Substituting point acceleration for the mean would introduce another error. At the second centroid, multiplying the reference point reading by 80 000 000 kg misses the integrated force by 82.0763 N.

### Frame and index controls

Apply the proper rotation with rows (1,8,4), (8,1,−4), (−4,4,−7) divided by 9 to both geometry and probes. The inverse is the transpose. All corners are integer multiples of 9 m. In separate runs translate by (6 371 000, −3 200 000, 1 800 000) m or reverse body order. Undo each change and require exact vertex recovery, isolating the solver from shape error. The oblique run rebuilds the S01 index with 11 m cells and ±720 m coverage instead of 36 m and ±180 m. The reference count changes from 32 to 400 on the same immutable fields. Reassembling the field preserves the per-body forces, application points, couples and both total vectors component for component.

For the oblique placement the production net force in the original frame was (−6.217, −1.776, 3.109) × 10⁻¹⁵ N and the net moment (−0.398, 1.968, −0.256) × 10⁻¹² N·m. Across all frames and orderings the largest change from the original was 9.30e−14 N in any body's force, 1.80e−13 N·m in any couple and 1.82e−12 J in any self energy. The total energy was identical in binary64.

## Measured accuracy and acceptance budgets

Measurements use revision `d6fdf6cdd4f91b7645e877c328c4310cf36214e6` on macOS arm64 with the n=14 control. The eight probes cover the first two centroids, the face (18,9,27), edge (0,18,18), vertex (0,0,0), gap (54,18,0), exterior (−108,108,−126) and far exterior (13500,−9000,4500) m. The absolute limits apply to all components and the vector norm of the error. The direction limit applies to nonzero probes only.

| Observable | Largest absolute difference | Strict upper limit |
| --- | ---: | ---: |
| Potential, first seven probes | 7.81e−18 J/kg | 5e−16 J/kg |
| Acceleration X, Y, Z | 2.44e−19, 3.88e−19, 4.54e−19 m/s² | 2e−17 m/s² |
| Vector and magnitude, first seven | 6.05e−19 and 4.05e−19 m/s² | 2e−17 m/s² |
| Far potential, vector and magnitude | 0 J/kg, 8.05e−26 and 7.75e−26 m/s² | 2e−19 J/kg and 2e−23 m/s² |
| Angle | 1.88e−13 rad | 2e−11 rad |
| Force and mean acceleration | 2.58e−4 N and 3.10e−12 m/s² | 0.001 N and 0.001 N divided by body mass |
| Couple and torque about c | 0.00673 and 0.00620 N·m | 0.02 and 0.121 N·m |
| Self energy of bodies 0, 1, 2 | 1.53e−10, 5.64e−11, 9.10e−13 J | 1.941, 0.759, 0.309 J rounded up |
| Mutual and total energy | 0.00194674876 and 0.00194674896 J | 0.02 and 3.1 J |
| Net force and torque against zero | 7.18e−15 N and 2.03e−12 N·m | 3e−11 N and 2e−9 N·m |

For the original placement the ten analytic potentials changed the sum of self energies by −0.95406579 J. The mutual energy stayed fixed. The absolute difference in total energy fell from 0.95601254 J to 0.00194675 J, now almost entirely due to mutual interactions. The largest individual self-energy difference is comparable to the 2.62e−10 J spread seen at n=20 against n=22.

| Energy in J | Reference n=14 | Production `f37bb616` | Production `d6fdf6cd` |
| --- | ---: | ---: | ---: |
| Sum of self energies | −60 159.16807383086 | −60 158.21400803729 | −60 159.16807383066 |
| Mutual | −14 156.56403570866 | −14 156.56208895990 | −14 156.56208895990 |
| Total | −74 315.73210953953 | −74 314.77609699720 | −74 315.73016279057 |

- Probe budgets allow several times the measured quadrature spread plus rounding of the independent field. The separate limits for probe 7 retain about twelve significant digits. Its largest measured vector change from order 22 is 2.83313e−25 m/s² at order 16.
- Mechanical budgets are fixture-specific regression targets. Resolve 20 parts per million of a 50 N resultant. Carry the corresponding 1 mN error over a representative internal arm of 20 m and up to 101 m from the system centre. This yields 0.02 N·m for the couple and 0.121 N·m for the full torque. The centroid-only control allows the sum of three couple errors plus 0.001 N·m. Check the centroid to 1e−12 m and mass times the mean acceleration to 1e−12 N for the few arithmetic operations on dyadic centres and forces below 110 N.
- The production 1e−4 change criterion applies only to mutual interactions. The self-energy regression budget remains 50 parts per million of each reference value. The mutual budget resolves about 1.4 parts per million, comparable to 0.001 N over 20 m. Summing these allowances and rounding up gives 3.1 J. These limits are empirical accuracy targets, with no universal quadrature error guarantee.
- Net zero tests are absolute. Roughly 512 binary64 epsilons over 250 N and 17 000 N·m allow for products, reductions and cancellation at these force and arm scales. Differences of two residuals get twice those limits. Comparing equivalent frames permits 1e−10 N per force, 1e−9 N·m per couple and 1e−8 J per energy. These cover several hundred to several thousand epsilons at scales 110 N, 4 000 N·m and 75 000 J, including reordered reductions.

A separate sensitivity run perturbed copies of the public mechanical result before the same checks. Adding +1 and −1 N·m to the Y couples of bodies 0 and 1 left the total at 1.14e−12 N·m, yet failed the individual moment tests. Moving the first application point by +1 m along X and subtracting the corresponding change in orbital moment from its couple also failed. Replacing the mean on body 1 with its centroid sample failed despite unchanged force and torque totals.

With only `gravityReference` selected and one worker, the median of seven short release runs was 0.067 s for 887 checks, with peak process RSS 3.49 MB. Three verbose refinement runs gave identical numerical output, a median of 2.447 s for 950 checks and peak RSS 9.40 MB. These times include the independent integrals and test assertions. They do not measure production throughput.

The fixture supplies no contact pair, extreme aspect ratio, material calibration, time evolution or planet-scale performance evidence. Its reference is for this fixed geometry and separated pairs. The optional tilt changes only the input snapshots for numerical differentiation.
