#pragma once

#include <cstdint>

namespace derivean::simulation::columnHydrosphere {

// Authoritative sea-ice phase equilibrium and fusion latent-heat exchange result emitted by evaluateColumnSeaIce.
struct ColumnSeaIceEvaluationResult {
    std::uint32_t iceCoveredColumnCount = 0U;
    double seaIceAreaFraction = 0.0;
    double totalSeaIceMassKilograms = 0.0;
    double maximumSeaIceThicknessMeters = 0.0;
    double fusionLatentEnergyIntoCrustJoules = 0.0;
};

} // namespace derivean::simulation::columnHydrosphere
