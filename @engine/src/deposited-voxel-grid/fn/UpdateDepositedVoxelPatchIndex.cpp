#include "deposited-voxel-grid/fn/InternalDepositedVoxelPatchIndex.hpp"

#include "deposited-voxel-grid/fn/DepositedVoxelChartProjection.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::engine::depositedVoxelGrid::detail {
namespace {

void rebuildDepositedVoxelPatchHashTable(DepositedVoxelChartPatch& patch, std::size_t minimumCapacity) {
    std::size_t slotCount = 64U;
    while (slotCount < minimumCapacity * 2U) {
        slotCount <<= 1U;
    }
    patch.cellHashSlots.assign(slotCount, invalidDepositedVoxelColumnIndex);
    const std::size_t slotMask = slotCount - 1U;
    for (std::uint32_t columnIndex = 0U; columnIndex < static_cast<std::uint32_t>(patch.columns.size());
         ++columnIndex) {
        const auto& column = patch.columns[columnIndex];
        std::size_t slotIndex = static_cast<std::size_t>(hashDepositedVoxelCoordinateKey(
                                    packDepositedVoxelCoordinateKey(column.cellX, column.cellY))) &
                                slotMask;
        while (patch.cellHashSlots[slotIndex] != invalidDepositedVoxelColumnIndex) {
            slotIndex = (slotIndex + 1U) & slotMask;
        }
        patch.cellHashSlots[slotIndex] = columnIndex;
    }
}

} // namespace

void insertDepositedVoxelColumn(DepositedVoxelChartPatch& patch, const DepositedVoxelColumn& newColumn) {
    const bool wasEmpty = patch.columns.empty();
    const std::uint32_t newColumnIndex = static_cast<std::uint32_t>(patch.columns.size());
    patch.columns.push_back(newColumn);
    if (wasEmpty) {
        patch.minimumCellX = newColumn.cellX;
        patch.maximumCellX = newColumn.cellX;
        patch.minimumCellY = newColumn.cellY;
        patch.maximumCellY = newColumn.cellY;
    } else {
        patch.minimumCellX = std::min(patch.minimumCellX, newColumn.cellX);
        patch.maximumCellX = std::max(patch.maximumCellX, newColumn.cellX);
        patch.minimumCellY = std::min(patch.minimumCellY, newColumn.cellY);
        patch.maximumCellY = std::max(patch.maximumCellY, newColumn.cellY);
    }
    patch.maximumAddedHeightMeters = std::max(patch.maximumAddedHeightMeters, newColumn.addedHeightMeters);

    if (patch.cellHashSlots.empty() || patch.columns.size() * 2U >= patch.cellHashSlots.size()) {
        rebuildDepositedVoxelPatchHashTable(patch, patch.columns.size());
    } else {
        const std::size_t slotMask = patch.cellHashSlots.size() - 1U;
        std::size_t hashSlot = static_cast<std::size_t>(hashDepositedVoxelCoordinateKey(
                                   packDepositedVoxelCoordinateKey(newColumn.cellX, newColumn.cellY))) &
                               slotMask;
        while (patch.cellHashSlots[hashSlot] != invalidDepositedVoxelColumnIndex) {
            hashSlot = (hashSlot + 1U) & slotMask;
        }
        patch.cellHashSlots[hashSlot] = newColumnIndex;
    }

    const std::uint64_t blockKey = packDepositedVoxelCoordinateKey(computeDepositedVoxelBlockIndex(newColumn.cellX),
                                                                   computeDepositedVoxelBlockIndex(newColumn.cellY));
    if (std::ranges::find(patch.occupiedBlockKeys, blockKey) == patch.occupiedBlockKeys.end()) {
        patch.occupiedBlockKeys.push_back(blockKey);
    }
}

void refreshDepositedVoxelPatchBounds(DepositedVoxelChartPatch& patch) noexcept {
    if (patch.columns.empty()) {
        patch.boundingRadiusMeters = 0.0;
        patch.minimumNormalDot = 1.0;
        patch.maximumAddedHeightMeters = 0.0f;
        return;
    }
    const double centerEast =
        0.5 * static_cast<double>(patch.minimumCellX + patch.maximumCellX + 1) * depositedVoxelCellSizeMeters;
    const double centerSouth =
        0.5 * static_cast<double>(patch.minimumCellY + patch.maximumCellY + 1) * depositedVoxelCellSizeMeters;
    const double halfSpanEast =
        0.5 * static_cast<double>(patch.maximumCellX - patch.minimumCellX + 1) * depositedVoxelCellSizeMeters;
    const double halfSpanSouth =
        0.5 * static_cast<double>(patch.maximumCellY - patch.minimumCellY + 1) * depositedVoxelCellSizeMeters;
    const glm::dvec3 centerUnit =
        computeChartPointUnitDirection(patch.chartEastUnit, patch.chartUpUnit, patch.chartSouthUnit,
                                       {centerEast, centerSouth}, patch.planetRadiusMeters);
    patch.boundingCenterDirection = {centerUnit.x, centerUnit.y, centerUnit.z};
    patch.boundingRadiusMeters = std::hypot(halfSpanEast, halfSpanSouth) + 1.0;
    const double angularExtent = std::min(
        (patch.boundingRadiusMeters * 1.04 + 2.0) / std::max(patch.planetRadiusMeters, 10'000.0), std::numbers::pi);
    patch.minimumNormalDot = std::cos(angularExtent);
}

} // namespace derivean::engine::depositedVoxelGrid::detail
