#pragma once

#include "surface-rock-formations/constant/RockFormationConstants.hpp"

#include <algorithm>

namespace derivean::engine::surfaceRockFormations {

// Deterministic physical activation weights for the three supported 3D dual-contoured rock-formation provinces.
struct RockFormationProvinceWeights {
    double sandstoneRockCityWeight = 0.0;
    double karstTowerWeight = 0.0;
    double seaCliffArchWeight = 0.0;
    double maximumFormationHeightMeters = 0.0;
    double strikeEast = 1.0;
    double strikeNorth = 0.0;
    double beddingDipRadians = 0.0;
    double waterSurfaceElevationMeters = 0.0;

    [[nodiscard]] double dominantWeight() const noexcept {
        return std::max({sandstoneRockCityWeight, karstTowerWeight, seaCliffArchWeight});
    }

    [[nodiscard]] bool hasActiveFormation() const noexcept {
        return dominantWeight() >= rockFormationMinimumActiveProvinceWeight &&
               maximumFormationHeightMeters > rockFormationMinimumActiveHeightMeters;
    }
};

} // namespace derivean::engine::surfaceRockFormations
