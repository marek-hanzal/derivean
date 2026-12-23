#pragma once

#include "column-hydrosphere/schema/ColumnHydrosphereStepSummary.hpp"
#include "column-hydrosphere/schema/DepressionMergeTree.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere::detail {

[[nodiscard]] std::uint32_t findActiveBasinOwner(std::vector<std::uint32_t>& activeOwner,
                                                 std::uint32_t nodeIndex) noexcept;

[[nodiscard]] ColumnHydrosphereStepSummary commitBasinWaterLevelsAndIsostasy(
    planetColumns::PlanetColumns& columns, const DepressionMergeTree& mergeTree,
    std::vector<std::uint32_t>& activeOwner, std::span<const double> nodeEffectiveWaterVolume,
    std::span<const double> basinMinimumElevationMeters, std::span<const double> resolvedRelativeLevelMeters,
    double targetTotalWaterMass, double effectiveLoadFactor, double effectiveVolumeFactor,
    bool applyCoupledWaterLoadIsostasy, core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnHydrosphere::detail
