#pragma once

#include "ballistic-voxels/schema/ActiveBallisticVoxel.hpp"
#include "deposited-voxel-grid/constant/DepositedVoxelGridConstants.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/gtc/quaternion.hpp>
#include <glm/mat3x3.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::depositedVoxelGrid {

// Single authoritative physical deposited volume [m^3] summed across a fragment's 0.25 m target footprint cells.
[[nodiscard]] inline double computeBallisticEjectaCellDepositedVolumeCubicMeters(
    const ballisticVoxels::ActiveBallisticVoxel& voxel) noexcept {
    const std::uint8_t spanCells = std::clamp<std::uint8_t>(voxel.targetSpanCells, 1U, 4U);
    const double cellAreaSquareMeters = depositedVoxelCellSizeMeters * depositedVoxelCellSizeMeters;
    double volumeCubicMeters = 0.0;
    const std::size_t footprintCells = static_cast<std::size_t>(spanCells) * static_cast<std::size_t>(spanCells);
    for (std::size_t cellSlot = 0U; cellSlot < footprintCells; ++cellSlot) {
        volumeCubicMeters +=
            static_cast<double>(std::max(voxel.targetCellAddedHeightMeters[cellSlot], 0.0f)) * cellAreaSquareMeters;
    }
    return volumeCubicMeters;
}

// Reads the single authoritative physical fragment volume [m^3] shared across dry deposition and liquid handoff.
[[nodiscard]] inline double readBallisticEjectaPhysicalVolumeCubicMeters(
    const ballisticVoxels::ActiveBallisticVoxel& voxel) noexcept {
    return voxel.physicalVolumeCubicMeters > 0.0 ? voxel.physicalVolumeCubicMeters
                                                 : computeBallisticEjectaCellDepositedVolumeCubicMeters(voxel);
}

[[nodiscard]] inline surfaceExplorer::SurfaceExplorer resolvePlanetFixedVoxelGridAnchor(
    const glm::dvec3& unitDirection, double planetRadiusMeters) noexcept {
    surfaceExplorer::SurfaceExplorer anchor = surfaceExplorer::placeSurfaceExplorer(unitDirection);
    surfaceExplorer::alignTerrainChart(anchor, std::max(planetRadiusMeters, 10'000.0));
    return anchor;
}

[[nodiscard]] inline glm::quat computeVoxelGridWorldOrientation(const glm::dvec3& eastUnit, const glm::dvec3& upUnit,
                                                                const glm::dvec3& southUnit) noexcept {
    const glm::mat3 basisMatrix{glm::vec3(eastUnit), glm::vec3(upUnit), glm::vec3(southUnit)};
    return glm::normalize(glm::quat_cast(basisMatrix));
}

[[nodiscard]] inline glm::dvec2 computeDepositedVoxelFootprintCenterMeters(std::int32_t baseCellX,
                                                                           std::int32_t baseCellY,
                                                                           std::uint8_t spanCells) noexcept {
    const double halfSpan = 0.5 * static_cast<double>(std::max<std::uint8_t>(spanCells, 1U));
    return {
        (static_cast<double>(baseCellX) + halfSpan) * depositedVoxelCellSizeMeters,
        (static_cast<double>(baseCellY) + halfSpan) * depositedVoxelCellSizeMeters,
    };
}

[[nodiscard]] inline glm::dvec3 computeChartPointUnitDirection(const glm::dvec3& chartEastUnit,
                                                               const glm::dvec3& chartUpUnit,
                                                               const glm::dvec3& chartSouthUnit, glm::dvec2 chartMeters,
                                                               double planetRadiusMeters) noexcept {
    const double safeRadius = std::max(planetRadiusMeters, 10'000.0);
    const glm::dvec2 scaled = chartMeters / safeRadius;
    return glm::normalize(chartUpUnit + chartEastUnit * scaled.x + chartSouthUnit * scaled.y);
}

[[nodiscard]] inline bool projectDirectionToPatchChartMeters(
    const glm::dvec3& chartEastUnit, const glm::dvec3& chartUpUnit, const glm::dvec3& chartSouthUnit,
    const glm::dvec3& surfaceDirection, double planetRadiusMeters, glm::dvec2& chartMetersOut) noexcept {
    const double upDot = glm::dot(surfaceDirection, chartUpUnit);
    if (upDot <= 0.2) {
        return false;
    }
    const double scale = std::max(planetRadiusMeters, 10'000.0) / upDot;
    chartMetersOut = {
        glm::dot(surfaceDirection, chartEastUnit) * scale,
        glm::dot(surfaceDirection, chartSouthUnit) * scale,
    };
    return true;
}

[[nodiscard]] inline std::uint64_t packDepositedVoxelCoordinateKey(std::int32_t coordinateX,
                                                                   std::int32_t coordinateY) noexcept {
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(coordinateX)) << 32U) |
           static_cast<std::uint64_t>(static_cast<std::uint32_t>(coordinateY));
}

[[nodiscard]] inline std::int32_t unpackDepositedVoxelCoordinateX(std::uint64_t packedKey) noexcept {
    return static_cast<std::int32_t>(static_cast<std::uint32_t>(packedKey >> 32U));
}

[[nodiscard]] inline std::int32_t unpackDepositedVoxelCoordinateY(std::uint64_t packedKey) noexcept {
    return static_cast<std::int32_t>(static_cast<std::uint32_t>(packedKey & 0xFFFFFFFFULL));
}

[[nodiscard]] inline std::int32_t computeDepositedVoxelBlockIndex(std::int32_t cellCoordinate) noexcept {
    if (cellCoordinate >= 0) {
        return cellCoordinate / depositedVoxelBlockCellsPerSide;
    }
    return (cellCoordinate - depositedVoxelBlockCellsPerSide + 1) / depositedVoxelBlockCellsPerSide;
}

[[nodiscard]] inline std::uint64_t hashDepositedVoxelCoordinateKey(std::uint64_t packedKey) noexcept {
    std::uint64_t mixed = packedKey + 0x9E3779B97F4A7C15ULL;
    mixed = (mixed ^ (mixed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94D049BB133111EBULL;
    return mixed ^ (mixed >> 31U);
}

} // namespace derivean::engine::depositedVoxelGrid
