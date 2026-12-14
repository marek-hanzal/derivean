# Transfers across a refined contact

An S02 law supplies a signed rate for each component, internal energy, resolved kinetic energy and the three momentum coordinates. One proposal names two point indices from the same immutable S09d matter view and the two S02 substeps over which the rate is supplied. The settlement integrates the common face and the exact time overlap, then applies the same transfer with opposite signs. The executive owns the prepared sample, attempt identity and eventual publication.

For example, one side uses the whole sample and the other uses thirds. Submit one proposal per fine-side substep with its own rates.

```cpp
auto root = interval::rootInterval(sampleIdentity);
auto firstThird = interval::intervalPart(root, 0, 3);
// Handle failure from intervalPart before constructing the proposal.
transfer::RefinementFlux flux{
    coarsePoint, finePoint, root, *firstThird,
    {{component, massFlux}}, internalEnergyFlux, kineticEnergyFlux, momentumFlux
};
auto replacements = transfer::resolveRefinementFluxes(
    latestMatter, root, preparedSample.physical, std::span(&flux, 1));
```

The sign is first-to-second for each quantity. Reverse both endpoint and interval order and negate all densities to express the same transfer. A pair with no positive-area contact contributes nothing. Competing proposals for the same contact and overlapping exact time interiors are rejected. Adjacent time ranges may share a boundary.
