# Transfers across a refined contact

An S02 law supplies a signed rate for each component, internal energy, resolved kinetic energy and the three momentum coordinates. One proposal names two point indices from the same immutable S09d matter view and the two S02 substeps over which the rate is supplied. The settlement integrates the selected common footprint and the exact time overlap, then applies the same transfer with opposite signs. The executive owns the prepared sample, attempt identity and eventual publication.

When one side uses the whole sample and the other uses thirds, give each fine-side substep its own rates. Use `contact` to pass the same matter view and physical crop used to read the contact.

```cpp
auto root = interval::rootInterval(sampleIdentity);
auto firstThird = interval::intervalPart(root, 0, 3);
// Handle failure from intervalPart before constructing the proposal.
transfer::RefinementFlux flux{
    coarsePoint, finePoint, root, *firstThird,
    {{component, massFlux}}, internalEnergyFlux, kineticEnergyFlux, momentumFlux,
    transfer::RefinementContactSelection{latestMatter, contactSupport}
};
auto replacements = transfer::resolveRefinementFluxes(
    latestMatter, root, preparedSample.physical, std::span(&flux, 1));
```

The sign is first-to-second for each quantity. Reverse both endpoint and interval order and negate all densities to express the same transfer. A pair with no positive-area contact contributes nothing. Equal signed rates on overlapping explicit crops are integrated over their union. Conflicting rates and overlapping proposals with an omitted `contact` reject the batch. Adjacent time ranges may share a boundary. See [interaction transfer](interaction-transfer.md) for spatial partition and provenance.

## Space and time of a transfer

The pair identifies a face intersection on the current tetrahedral partition. Read the faces from the smaller point index so reversing a proposal uses the same patch. Read the footprint inside `contact.region`. An omitted `contact` uses the full footprint of the two points. A coarse face can have several distinct fine neighbours, each with its own area and time partition. Exposed area, gaps and edge or vertex contact have zero occupied-to-occupied flux. This operation supports occupied-to-occupied transfer only. Boundary exchange with an external reservoir belongs to a separate law.

Intersect the physical S03 intervals mapped from the same exact S02 root. For a common patch of area `A` and an overlapping duration `Δt`, an input rate density `f` transfers `f A Δt`. Carry exact seconds and the contact centroid as rationals. Use the correctly rounded binary64 area of each accepted patch or partition piece. This is the space-time balance of Berger and Colella, applied to common patches of the actual tetrahedral geometry. The law provides a constant density on each proposal's patch and interval. A law that resolves varying rates must supply finer patches or intervals.

The signed rate applies continuously on its time intersection. At each point, sum all rates that start or end at the same exact instant, for every component, internal energy, kinetic energy and momentum. Settle the interval up to that boundary using the rates active throughout that slice. Every simultaneous contact and local exchange at the point uses the same starting material. Explicit boundaries between equal rates still need a balance because resolved kinetic energy is nonlinear in momentum. A declaration on a positive-area contact contributes its time boundaries even when every rate is zero. Apply those boundaries to each participating owner with a nonzero transfer or local conversion in the settlement interval. Owners with only zero rates and zero work have no replacements. An empty time intersection or a contact without positive area contributes no boundary. Boundaries in unrelated points require no synchronization.

At every declared boundary, derive the component densities and momentum from the original point and the exact sum of all preceding transfers. Check the component density at all four corners. The rates are constant between boundaries and the spatial field is affine, so these checks enclose the entire time and volume of the update. A future arrival cannot fund an earlier withdrawal. Verify resolved kinetic energy between consecutive boundaries, including boundaries between equal rates. A slice that preserves mass and momentum and carries zero net kinetic energy satisfies this balance directly. Equal and opposite impulses can return the endpoint to rest while each requires energy at its own boundary. A failed slice discards the entire batch.

## State and energy

For integrated amount `Q` arriving at centroid `r`, use the affine update whose corner values are `Q (20 λᵢ(r) − 4)/V`, where `λᵢ` are the receiving or donating tetrahedron's barycentric coordinates and `V` is its volume. The barycentric mass matrix `∫ λᵢ λⱼ dV = V(1 + δᵢⱼ)/20` makes the integral of the update equal to `Q` and its first moment about any origin `o` equal to `(r − o) Q`. This construction uses the monomial integrals in Powell and Abel, Eq. 3.3. Apply it to each component, internal energy and each coordinate of linear momentum. Thus the same `(r − o) × Q_momentum` leaves one point and enters the other. The receiving and donating volumes carry the angular change in their ordinary momentum gradients.

The owning law supplies resolved kinetic energy flux. Evaluate `∫ |momentumDensity|²/(2 density) dV` before and after the local update, including the affine motion. Compute the bulk term from the extensive momentum and mass and bound the residual term using the affine traces. For constant density the residual has an exact quadratic integral. For variable density, use the tetrahedron monomial weights and the fifth divided difference of `x⁴ log(x)/24` at the four vertex densities plus the two repeated vertices of the quadratic weight. The Genocchi–Hermite formula of de Boor, Eq. 52, gives the reciprocal-density integral. Enclose each logarithm with Roy and Olver's DLMF Eq. 4.6.4 and propagate bounds through the differences. Momentum vanishes at vacuum corners. These corners contribute through the continuous limit of the divided differences. The calculation is bounded to 128, 256, 512 and 1,024 bits for the logarithm series and rejects a candidate when its local energy residual cannot be enclosed within budget.

The law can separately supply a spatially uniform local internal-to-kinetic exchange in joules over the settlement interval. Distribute that amount at a constant rate over the same interval. The executive supplies its current S03 interval, and direct callers can use the whole sample by omitting it. When a shorter interval is evaluated, the law supplies its conversion for that interval. Debit one energy and credit the other at the same point. The settlement derives kinetic energy from the resulting mass and momentum and checks the signed flux and supplied exchange against it on each settled slice. Internal energy uses the point's signed reference. The law owns any thermodynamic minimum and the work of gravity. Fixed geometry preserves occupied support and the paired component first moments, while local mass redistribution can still change the gravitational potential. The prescribed work and energy budget must cover that change.

Round the cumulative update once after all declared boundaries pass. Validate the ordinary rounded material inventory and check the cumulative kinetic balance against the stored coefficients. Reject if a local balance exceeds the [spatial accuracy budget](spatial-accuracy.md#accepted-control-budgets). Near a component's zero density, the moment-preserving affine update can be inadmissible, including when a previously absent component would enter through a face. These cases require finer support or a law that supplies a representable update. Every retry starts from the same immutable view and reproduces the same changes. The executive checks the attempt and revision before publishing them.

An explicit boundary inside a settlement batch checks the exact prefix. When S03 advances to its next substep, the law can read the validated binary64 working view produced by the preceding substep. Each such view must meet the local balance budget, and the executive publishes the sample only after all substeps pass. For an inventory of 1 J, two arrivals of `2⁻⁵³ J` in one batch give the representable `1 + 2⁻⁵² J`. With an S03 substep between them, the target `1 + 2⁻⁵³ J` is midway between adjacent binary64 values. The smallest possible error is the entire first transfer, above its `10⁻¹⁰ × 2⁻⁵³ J` budget, so this substep is rejected and the confirmed sample stays intact.

## Cost of explicit time boundaries

On macOS arm64, the direct mixed-resolution and variable-density kinetic controls in `c6878984` took 11.90 ms per group with only the final balance (`f616c2f6`). Checking every declared boundary took 20.18 ms before reusing the tetrahedron volume moments and the previous boundary's kinetic enclosure, and 17.84 ms after. Using exact prefix sums at the boundaries and rounding only the final value took 16.39 ms. Each result is the median of five batches of 128 groups after one warm-up, compiled with Clang `-O3` and linked against the release simulation and world libraries. The group includes fixture construction and the independent reads. It covers the small CPU controls for this change.

## Contact centroid at planetary coordinates

Use the right triangle with in-plane corners `(origin, 0)`, `(origin + 1, 0)`, and `(origin, 1)` in metres. Its area is 0.5 m² and a tangential transfer of 1 kg·m/s along the second coordinate produces a moment of 1/3 kg·m²/s from the first-coordinate arm. Before using the exact centroid, the error is the difference `float(origin + 1/3) − origin − 1/3`, with the first sum and final comparison evaluated as rationals. The observed rounding errors are:

| Origin (m) | Arm error (m) | Relative moment error |
| ---: | ---: | ---: |
| 0 | −1.85037 × 10⁻¹⁷ | −5.55112 × 10⁻¹⁷ |
| 262,144 | −1.94026 × 10⁻¹¹ | −5.82077 × 10⁻¹¹ |
| 524,288 | +3.88051 × 10⁻¹¹ | +1.16415 × 10⁻¹⁰ |
| 6,378,137 | −3.10441 × 10⁻¹⁰ | −9.31323 × 10⁻¹⁰ |

The 262,144 m control lies within the `10⁻¹⁰` relative budget for this arm. The 524,288 m and planet-scale controls exceed it. Subtracting the origin from the retained exact centroid gives exactly `1/3 m` at all four origins before the final field coefficients and independent query results are rounded.
