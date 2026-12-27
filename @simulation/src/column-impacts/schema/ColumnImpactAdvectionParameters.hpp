#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"

#include <array>
#include <limits>

namespace derivean::simulation::columnImpacts {

// Precomputed per-step atmospheric screening, fluence increments, and band-scaled aeolian abrasion rates.
struct ColumnImpactAdvectionParameters {
    double durationSeconds = 0.0;
    double planetRadiusMeters = 1.0;
    double gravityMetersPerSecondSquared = 9.81;
    double stepFluencePerSquareKilometer = 0.0;
    double aeolianBaseOpticalIncrement = 0.0;
    double unroutedAeolianSeaLevelElevationMeters = -std::numeric_limits<double>::infinity();
    double referenceDenudationReliefScaleMeters = 100.0;
    std::array<double, crustalImpacts::mesoscaleBandCount> stepBandFluencePerSquareKilometer{};
    std::array<double, crustalImpacts::mesoscaleBandCount> bandCharacteristicDiameterMeters{};
    std::array<double, crustalImpacts::mesoscaleBandCount> bandAeolianBaseOpticalIncrement{};
    std::array<double, crustalImpacts::mesoscaleBandCount> bandDenudationReliefScaleMeters{};
    bool hasAnyPlateMotion = false;
};

} // namespace derivean::simulation::columnImpacts
