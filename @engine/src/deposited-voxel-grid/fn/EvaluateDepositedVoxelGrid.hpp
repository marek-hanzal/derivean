#pragma once

#include "ballistic-voxels/fn/EvaluateRadiativeVoxelCooling.hpp"
#include "deposited-voxel-grid/fn/DepositedVoxelChartProjection.hpp"
#include "deposited-voxel-grid/schema/DepositedVoxelChartPatch.hpp"
#include "live-surface-time/constant/LiveSurfaceTimeConstants.hpp"
#include "live-surface-time/schema/ExactLiveSurfaceTimestamp.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::depositedVoxelGrid {

[[nodiscard]] inline double evaluateDepositedVoxelTemperatureKelvin(
    const DepositedVoxelColumn& column, const liveSurfaceTime::ExactLiveSurfaceTimestamp& currentTimestamp) noexcept {
    const double elapsedSeconds = std::max(
        0.0, liveSurfaceTime::liveSurfaceTimestampDifferenceSeconds(currentTimestamp, column.depositionTimestamp));
    return ballisticVoxels::evaluateRadiativelyCooledTemperatureKelvin(
        static_cast<double>(column.depositionTemperatureKelvin), static_cast<double>(column.ambientTemperatureKelvin),
        column.radiativeCoolingRateCoefficient, elapsedSeconds);
}

[[nodiscard]] inline const DepositedVoxelColumn* findDepositedVoxelColumn(const DepositedVoxelChartPatch& patch,
                                                                          std::int32_t cellX,
                                                                          std::int32_t cellY) noexcept {
    const std::size_t slotCount = patch.cellHashSlots.size();
    if (slotCount == 0U || (slotCount & (slotCount - 1U)) != 0U) {
        return nullptr;
    }
    const std::size_t slotMask = slotCount - 1U;
    std::size_t slotIndex =
        static_cast<std::size_t>(hashDepositedVoxelCoordinateKey(packDepositedVoxelCoordinateKey(cellX, cellY))) &
        slotMask;
    for (std::size_t probe = 0U; probe < slotCount; ++probe) {
        const std::uint32_t columnIndex = patch.cellHashSlots[slotIndex];
        if (columnIndex == invalidDepositedVoxelColumnIndex) {
            return nullptr;
        }
        const auto& column = patch.columns[columnIndex];
        if (column.cellX == cellX && column.cellY == cellY) {
            return &column;
        }
        slotIndex = (slotIndex + 1U) & slotMask;
    }
    return nullptr;
}

[[nodiscard]] inline bool chartBoundsOverlapSphericalCap(const surfaceExplorer::SurfaceExplorer& explorer,
                                                         double radiusMeters,
                                                         const core::Vector3Double& centerDirection,
                                                         double boundingRadiusMeters, glm::dvec2 minimumChartMeters,
                                                         glm::dvec2 maximumChartMeters) noexcept {
    if (!(boundingRadiusMeters > 0.0)) {
        return false;
    }
    const glm::dvec3 centerUnit{centerDirection.coordinateX, centerDirection.coordinateY, centerDirection.coordinateZ};
    const double centerUpDot = glm::dot(centerUnit, explorer.up);
    if (centerUpDot <= 0.2) {
        return false;
    }
    const double scale = radiusMeters / centerUpDot;
    const glm::dvec2 centerChart{
        glm::dot(centerUnit, explorer.east) * scale,
        glm::dot(centerUnit, explorer.south) * scale,
    };
    const double closestEast = std::clamp(centerChart.x, minimumChartMeters.x, maximumChartMeters.x);
    const double closestSouth = std::clamp(centerChart.y, minimumChartMeters.y, maximumChartMeters.y);
    const double deltaEast = centerChart.x - closestEast;
    const double deltaSouth = centerChart.y - closestSouth;
    const double paddedRadius = boundingRadiusMeters * 1.08 + 2.0;
    return (deltaEast * deltaEast + deltaSouth * deltaSouth) <= (paddedRadius * paddedRadius);
}

[[nodiscard]] inline bool chartBoundsOverlapDepositedPatch(
    const DepositedVoxelChartPatch& patch, const liveSurfaceTime::ExactLiveSurfaceTimestamp& currentTimestamp,
    const surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, glm::dvec2 minimumChartMeters,
    glm::dvec2 maximumChartMeters, bool incandescentOnly) noexcept {
    if (patch.columns.empty() ||
        !chartBoundsOverlapSphericalCap(explorer, radiusMeters, patch.boundingCenterDirection,
                                        patch.boundingRadiusMeters, minimumChartMeters, maximumChartMeters)) {
        return false;
    }

    const double minimumInvalidationTemperatureKelvin =
        liveSurfaceTime::liveSurfaceVisibleIncandescenceThresholdKelvin -
        liveSurfaceTime::liveSurfaceThermalInvalidationHysteresisKelvin;
    const bool sameChartFrame = glm::dot(patch.chartUpUnit, explorer.up) > 0.999999999 &&
                                glm::dot(patch.chartEastUnit, explorer.east) > 0.999999999;
    if (sameChartFrame) {
        const std::int32_t queryMinimumCellX =
            static_cast<std::int32_t>(std::floor(minimumChartMeters.x * depositedVoxelCellsPerMeter)) - 1;
        const std::int32_t queryMaximumCellX =
            static_cast<std::int32_t>(std::floor(maximumChartMeters.x * depositedVoxelCellsPerMeter)) + 1;
        const std::int32_t queryMinimumCellY =
            static_cast<std::int32_t>(std::floor(minimumChartMeters.y * depositedVoxelCellsPerMeter)) - 1;
        const std::int32_t queryMaximumCellY =
            static_cast<std::int32_t>(std::floor(maximumChartMeters.y * depositedVoxelCellsPerMeter)) + 1;
        if (queryMaximumCellX < patch.minimumCellX || queryMinimumCellX > patch.maximumCellX ||
            queryMaximumCellY < patch.minimumCellY || queryMinimumCellY > patch.maximumCellY) {
            return false;
        }
        if (!incandescentOnly) {
            for (const std::uint64_t blockKey : patch.occupiedBlockKeys) {
                const std::int32_t blockMinimumX =
                    unpackDepositedVoxelCoordinateX(blockKey) * depositedVoxelBlockCellsPerSide;
                const std::int32_t blockMaximumX = blockMinimumX + depositedVoxelBlockCellsPerSide - 1;
                const std::int32_t blockMinimumY =
                    unpackDepositedVoxelCoordinateY(blockKey) * depositedVoxelBlockCellsPerSide;
                const std::int32_t blockMaximumY = blockMinimumY + depositedVoxelBlockCellsPerSide - 1;
                if (blockMaximumX >= queryMinimumCellX && blockMinimumX <= queryMaximumCellX &&
                    blockMaximumY >= queryMinimumCellY && blockMinimumY <= queryMaximumCellY) {
                    return true;
                }
            }
            return false;
        }
        for (const auto& column : patch.columns) {
            if (column.cellX >= queryMinimumCellX && column.cellX <= queryMaximumCellX &&
                column.cellY >= queryMinimumCellY && column.cellY <= queryMaximumCellY &&
                evaluateDepositedVoxelTemperatureKelvin(column, currentTimestamp) >=
                    minimumInvalidationTemperatureKelvin) {
                return true;
            }
        }
        return false;
    }

    if (!incandescentOnly) {
        return true;
    }
    for (const auto& column : patch.columns) {
        if (evaluateDepositedVoxelTemperatureKelvin(column, currentTimestamp) >= minimumInvalidationTemperatureKelvin) {
            return true;
        }
    }
    return false;
}

} // namespace derivean::engine::depositedVoxelGrid
