#pragma once

#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "crustal-impacts/schema/PreparedObliqueCraterGeometry.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Pre-synthesized, pre-prepared single crater entry hoisted once per surface chunk or clipmap tile, carrying exact
// per-vertex material-space and 1-ring fluence/generation gating metadata for bit-exact parity under strong shear.
struct PreparedRegionalCrater {
    ImpactCraterRecord record{};
    PreparedObliqueCraterGeometry geometry{};
    double burialFillMeters = 0.0;
    core::Vector3Double materialCenterDirection{};
    double pointMaximumMaterialChord = 0.0;
    double maximumMaterialChordSquared = 0.0;
    double craterScaledU = 0.0;
    double craterScaledV = 0.0;
    double inverseDiameterSquared = 0.0;
    double maximumTileSpanSquared = 0.0;
    double bandMaximumTileSpanSquared = 0.0;
    double circularTileRadiusCoefficientSquared = 0.0;
    double arrivalFluence = 0.0;
    double saturationFluence = 0.0;
    std::uint64_t fluenceBinIndex = 0U;
    std::uint32_t surfaceGenerationIdentifier = 0U;
    std::uint32_t bandIndex = 0U;
    std::uint32_t gridResolution = 0U;
    std::uint32_t tileX = 0U;
    std::uint32_t tileY = 0U;
    std::uint8_t tileFaceIndex = 0U;
    bool isGrazingAngle = false;
};

} // namespace derivean::simulation::crustalImpacts
