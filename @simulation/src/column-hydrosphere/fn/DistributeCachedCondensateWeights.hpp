#pragma once

#include "column-climate/fn/StepClimateCacheHelpers.hpp"
#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnHydrosphere::detail {

// Reuses cached normalized precipitation weights to distribute incremental condensate in O(N) when newly boiling
// columns drop out or only a tiny fraction of cells newly cool below boiling, invalidating on large mask expansions.
[[nodiscard]] inline bool tryDistributeCondensateWithCachedWeights(
    std::uint32_t cellCount, std::span<const std::uint8_t> subBoilingMask,
    const columnClimate::StepClimateTransferCache& stepClimateCache, double globalCondensateMassKilograms,
    std::vector<double>& routedColumnWaterMassInOut) noexcept {
    if (!stepClimateCache.hasNormalizedPrecipitationWeights ||
        stepClimateCache.normalizedPrecipitationWeights.size() != cellCount || subBoilingMask.size() != cellCount) {
        return false;
    }
    const bool hasCachedMask = (stepClimateCache.precipitationSubBoilingMask.size() == cellCount);
    if (!hasCachedMask) {
        const auto subBoilingSignature = columnClimate::computeActiveOceanMaskSignatureFromMask(subBoilingMask);
        if (subBoilingSignature.activeCellCount != stepClimateCache.precipitationSubBoilingCellCount ||
            subBoilingSignature.maskHash != stepClimateCache.precipitationSubBoilingMaskHash) {
            return false;
        }
    }
    std::uint32_t newlySubBoilingCellCount = 0U;
    world::CompensatedSum activeWeightSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (subBoilingMask[cellIndex] != 0U) {
            if (hasCachedMask && stepClimateCache.precipitationSubBoilingMask[cellIndex] == 0U) {
                ++newlySubBoilingCellCount;
            }
            const double weight = stepClimateCache.normalizedPrecipitationWeights[cellIndex];
            if (weight > 0.0) {
                world::accumulate(activeWeightSum, weight);
            }
        }
    }
    if (newlySubBoilingCellCount > 0U &&
        (newlySubBoilingCellCount * 20U >
             std::max<std::uint32_t>(stepClimateCache.precipitationSubBoilingCellCount, 1U) ||
         newlySubBoilingCellCount * 50U > cellCount)) {
        return false;
    }
    const double totalActiveWeight = world::combined(activeWeightSum);
    if (!(totalActiveWeight > 0.0) || !std::isfinite(totalActiveWeight)) {
        return false;
    }
    const double inverseActiveWeight = 1.0 / totalActiveWeight;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (subBoilingMask[cellIndex] != 0U) {
            const double weight = stepClimateCache.normalizedPrecipitationWeights[cellIndex];
            if (weight > 0.0) {
                routedColumnWaterMassInOut[cellIndex] += globalCondensateMassKilograms * (weight * inverseActiveWeight);
            }
        }
    }
    return true;
}

} // namespace derivean::simulation::columnHydrosphere::detail
