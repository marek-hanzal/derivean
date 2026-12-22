#include "surface-bolides/fn/InternalBallisticEjectaSpawning.hpp"

#include "surface-bolides/constant/SurfaceBolideConstants.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"

#include <algorithm>
#include <glm/geometric.hpp>
#include <utility>

namespace derivean::engine::surfaceBolides::detail {

std::size_t pruneExcessActiveBallisticEjecta(std::vector<ActiveBallisticEjectaVoxel>& ejectaVoxelsInOut,
                                             std::size_t desiredCount,
                                             std::vector<ActiveBallisticEjectaVoxel>* prunedEjectaOut) {
    if (ejectaVoxelsInOut.size() + desiredCount <= maximumActiveBallisticEjectaVoxels) {
        return 0U;
    }
    const std::size_t excessCount = (ejectaVoxelsInOut.size() + desiredCount) - maximumActiveBallisticEjectaVoxels;
    std::size_t prunedExistingCount = 0U;
    std::size_t writeIndex = 0U;
    for (std::size_t readIndex = 0U; readIndex < ejectaVoxelsInOut.size(); ++readIndex) {
        auto& entry = ejectaVoxelsInOut[readIndex];
        if (prunedExistingCount < excessCount && !entry.pendingLiquidAbsorption) {
            if (prunedEjectaOut != nullptr) {
                prunedEjectaOut->push_back(std::move(entry));
            }
            ++prunedExistingCount;
            continue;
        }
        if (writeIndex != readIndex) {
            ejectaVoxelsInOut[writeIndex] = std::move(entry);
        }
        ++writeIndex;
    }
    ejectaVoxelsInOut.resize(writeIndex);
    return prunedExistingCount;
}

void accumulateExistingScheduledFootprints(
    const std::vector<ActiveBallisticEjectaVoxel>& ejectaVoxels, const surfaceExplorer::SurfaceExplorer& chartAnchor,
    std::unordered_map<std::uint64_t, ScheduledDepositedCellHeight>& heightsOut) {
    for (const auto& existing : ejectaVoxels) {
        if (glm::dot(existing.chartUpUnit, chartAnchor.up) <= 0.999999999 ||
            glm::dot(existing.chartEastUnit, chartAnchor.east) <= 0.999999999) {
            continue;
        }
        const std::uint8_t existingSpan = std::clamp<std::uint8_t>(existing.targetSpanCells, 1U, 4U);
        for (std::uint8_t offsetY = 0U; offsetY < existingSpan; ++offsetY) {
            for (std::uint8_t offsetX = 0U; offsetX < existingSpan; ++offsetX) {
                const float delta =
                    existing.targetCellAddedHeightMeters[static_cast<std::size_t>(offsetY) * existingSpan + offsetX];
                if (delta > 0.0f) {
                    const std::uint64_t key =
                        packDepositedVoxelCoordinateKey(existing.targetBaseCellX + static_cast<std::int32_t>(offsetX),
                                                        existing.targetBaseCellY + static_cast<std::int32_t>(offsetY));
                    heightsOut[key].addedHeightMeters += static_cast<double>(delta);
                }
            }
        }
    }
}

} // namespace derivean::engine::surfaceBolides::detail
