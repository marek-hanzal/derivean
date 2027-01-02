#pragma once

namespace derivean::terrain::meso_evolution {

// Continuous per-cell [0, 1] operator-space modulation weights across all 12 physical evolution channels.
// Strictly physical mechanisms (zero named geological entities, zero discrete biome enums).
struct PlanetaryOperatorWeightsSample {
    float hydraulicWeight = 0.0F;
    float talusWeight = 0.0F;
    float glacialWeight = 0.0F;
    float aeolianWeight = 0.0F;

    float coastalWeight = 0.0F;
    float effusiveWeight = 0.0F;
    float solubleDissolutionWeight = 0.0F;
    float massWastingWeight = 0.0F;

    float exfoliationWeight = 0.0F;
    float cryogenicOrMoraineWeight = 0.0F;
    float piedmontFanAndTerraceWeight = 0.0F;
    float structuralDipOrAnchorWeight = 0.0F;

    [[nodiscard]] bool operator==(const PlanetaryOperatorWeightsSample&) const = default;
};

} // namespace derivean::terrain::meso_evolution
