#include "surface-chunk-cache/fn/TrackDynamicWaterChunkBounds.hpp"

#include "surface-relief/schema/SurfaceFlowFluidKind.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;

void accumulateTemplateWaterBounds(const DynamicFlowCellTemplate& cellTemplate, std::uint32_t gridSideCells,
                                   CachedDynamicChunkBase& baseInOut) noexcept {
    if (cellTemplate.oceanSurfaceDecomposition.hasWater) {
        baseInOut.hasAnyOceanWater = true;
    }
    if (cellTemplate.southWestIndex == invalidLocalFlowCellIndex || gridSideCells == 0U) {
        return;
    }
    const std::uint32_t row = cellTemplate.southWestIndex / gridSideCells;
    const std::uint32_t column = cellTemplate.southWestIndex % gridSideCells;
    if (!baseInOut.hasPatchCellBounds) {
        baseInOut.minimumPatchRow = row;
        baseInOut.maximumPatchRow = row;
        baseInOut.minimumPatchColumn = column;
        baseInOut.maximumPatchColumn = column;
        baseInOut.hasPatchCellBounds = true;
    } else {
        baseInOut.minimumPatchRow = std::min(baseInOut.minimumPatchRow, row);
        baseInOut.maximumPatchRow = std::max(baseInOut.maximumPatchRow, row);
        baseInOut.minimumPatchColumn = std::min(baseInOut.minimumPatchColumn, column);
        baseInOut.maximumPatchColumn = std::max(baseInOut.maximumPatchColumn, column);
    }
}

[[nodiscard]] bool chunkFlowBoundsHaveMobileFluid(const LocalSurfaceFlowSnapshot& localFlow,
                                                  const CachedDynamicChunkBase& base) noexcept {
    const std::size_t side = static_cast<std::size_t>(localFlow.gridSideCells);
    if (!base.hasPatchCellBounds || side == 0U || localFlow.mobileDepthMeters.size() < side * side) {
        return true;
    }
    const std::size_t endRow = std::min<std::size_t>(static_cast<std::size_t>(base.maximumPatchRow) + 1U, side - 1U);
    const std::size_t endColumn =
        std::min<std::size_t>(static_cast<std::size_t>(base.maximumPatchColumn) + 1U, side - 1U);
    for (std::size_t row = base.minimumPatchRow; row <= endRow; ++row) {
        const std::size_t rowOffset = row * side;
        for (std::size_t column = base.minimumPatchColumn; column <= endColumn; ++column) {
            if (localFlow.mobileDepthMeters[rowOffset + column] > 0.0f) {
                return true;
            }
        }
    }
    return false;
}

} // namespace

void refreshDynamicChunkBaseWaterBounds(CachedDynamicChunkBase& baseInOut, std::uint32_t gridSideCells) noexcept {
    baseInOut.hasAnyOceanWater = false;
    baseInOut.hasPatchCellBounds = false;
    baseInOut.minimumPatchRow = 0U;
    baseInOut.maximumPatchRow = 0U;
    baseInOut.minimumPatchColumn = 0U;
    baseInOut.maximumPatchColumn = 0U;
    if (baseInOut.isContinuousHeightfield) {
        for (const auto& cellTemplate : baseInOut.continuousHeightfieldTemplates) {
            accumulateTemplateWaterBounds(cellTemplate, gridSideCells, baseInOut);
        }
        return;
    }
    for (const auto& cellTemplate : baseInOut.interiorTemplates) {
        accumulateTemplateWaterBounds(cellTemplate, gridSideCells, baseInOut);
    }
    for (const auto& cellTemplate : baseInOut.cornerTemplates) {
        accumulateTemplateWaterBounds(cellTemplate, gridSideCells, baseInOut);
    }
    for (const auto& borderEntry : baseInOut.borderTemplates) {
        accumulateTemplateWaterBounds(borderEntry.flowTemplate, gridSideCells, baseInOut);
    }
}

void collectStaleDynamicChunkBakeIndices(std::span<const SurfaceChunkCacheKey> activeKeys,
                                         std::span<const CachedDynamicChunkBase* const> activeBases,
                                         SurfaceChunkGeometryMap& dynamicBakedEntries,
                                         const LocalSurfaceFlowSnapshot& localFlow, std::uint64_t frameCounter,
                                         bool hasDynamicBaked, std::uint64_t lastDynamicPatchRevision,
                                         std::vector<std::size_t>& missingIndicesOut,
                                         std::vector<bool>& missingActiveFluidFlagsOut) {
    const bool isWaterPatch = localFlow.fluidKind == SurfaceFlowFluidKind::Water;
    if (!hasDynamicBaked || (!isWaterPatch && lastDynamicPatchRevision != localFlow.patchRevision)) {
        dynamicBakedEntries.clear();
    }
    missingIndicesOut.clear();
    missingActiveFluidFlagsOut.clear();
    missingIndicesOut.reserve(activeBases.size());
    missingActiveFluidFlagsOut.reserve(activeBases.size());
    for (std::size_t index = 0U; index < activeKeys.size(); ++index) {
        auto iterator = dynamicBakedEntries.find(activeKeys[index]);
        if (!isWaterPatch) {
            if (iterator != dynamicBakedEntries.end()) {
                iterator->second.lastUsedFrame = frameCounter;
            } else {
                missingIndicesOut.push_back(index);
                missingActiveFluidFlagsOut.push_back(true);
            }
            continue;
        }
        const CachedDynamicChunkBase& base = *activeBases[index];
        const bool hasActiveWaterNow = base.hasAnyOceanWater || chunkFlowBoundsHaveMobileFluid(localFlow, base);
        if (iterator != dynamicBakedEntries.end() &&
            (iterator->second.bakedPatchRevision == localFlow.patchRevision ||
             (!hasActiveWaterNow && !iterator->second.bakedWithActiveMobileFluid))) {
            iterator->second.lastUsedFrame = frameCounter;
        } else {
            missingIndicesOut.push_back(index);
            missingActiveFluidFlagsOut.push_back(hasActiveWaterNow);
        }
    }
}

} // namespace derivean::render::world
