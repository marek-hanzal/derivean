#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstdint>

namespace derivean::simulation::columnImpacts {

// Per-cell advected surface generation, material origin, fluence, burial, degradation optical depth, and cohort tracks.
struct AdvectedCellImpactState {
    std::uint32_t generationIdentifier = 0U;
    core::Vector3Double materialOrigin{};
    bool originModified = false;
    double fluencePerSquareKilometer = 0.0;
    double burialDepthMeters = 0.0;
    double degradationOpticalDepth = 0.0;
    crustalImpacts::CellImpactHistoryTrack historyTrack{};
    std::array<double, crustalImpacts::mesoscaleBandCount> bandFluencePerSquareKilometer{};
    std::array<double, crustalImpacts::mesoscaleBandCount> bandDegradationOpticalDepth{};
    std::array<crustalImpacts::CellImpactHistoryTrack, crustalImpacts::mesoscaleBandCount> bandHistoryTracks{};
};

} // namespace derivean::simulation::columnImpacts
