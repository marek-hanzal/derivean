#include "crustal-surface/fn/SurfaceFluidTransportGeometry.hpp"

#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::crustalSurface {

SurfaceFluidTransportGeometry buildSurfaceFluidTransportGeometry(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
    double radiusSquaredSquareMeters, std::span<const double> surfaceGravityMetersPerSecondSquared,
    const CrustalSurfaceState& preCommitState, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::size_t flatNeighborCount = static_cast<std::size_t>(cellCount) * maximumSurfaceFluidNeighborSlots;

    SurfaceFluidTransportGeometry geometry{
        .bedElevationMeters = std::vector<double>(cellCount, 0.0),
        .cellAreaSquareMeters = std::vector<double>(cellCount, 0.0),
        .inverseCellAreaPerSquareMeter = std::vector<double>(cellCount, 0.0),
        .clampedGravityMetersPerSecondSquared = std::vector<double>(cellCount, 0.1),
        .ambientSkinTemperatureKelvin = std::vector<double>(cellCount, 1.0),
        .ambientSkinFourthPower = std::vector<double>(cellCount, 1.0),
        .neighborCounts = std::vector<std::uint8_t>(cellCount, 0U),
        .outflowNeighborEdges = std::vector<SurfaceFluidOutflowNeighborEdge>(flatNeighborCount),
        .reverseNeighborLinks = std::vector<SurfaceFluidReverseNeighborLink>(flatNeighborCount),
    };

    constexpr std::size_t chunkSize = 2048U;
    const std::size_t chunkCount = (static_cast<std::size_t>(cellCount) + chunkSize - 1U) / chunkSize;

    const auto buildChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const std::uint32_t endCell = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginCell) + chunkSize, cellCount));
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            geometry.bedElevationMeters[cellIndex] =
                static_cast<double>(preCommitState.surfaceElevationMeters[cellIndex]);
            const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            geometry.cellAreaSquareMeters[cellIndex] = cellArea;
            geometry.inverseCellAreaPerSquareMeter[cellIndex] = cellArea > 0.0 ? (1.0 / cellArea) : 0.0;
            geometry.clampedGravityMetersPerSecondSquared[cellIndex] =
                std::max(surfaceGravityMetersPerSecondSquared[cellIndex], 0.1);
            const double ambientSkin =
                std::max(static_cast<double>(preCommitState.surfaceSkinTemperatureKelvin[cellIndex]), 1.0);
            geometry.ambientSkinTemperatureKelvin[cellIndex] = ambientSkin;
            geometry.ambientSkinFourthPower[cellIndex] = computeFourthPowerValue(ambientSkin);

            const std::uint8_t neighborCount =
                std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[cellIndex],
                                       static_cast<std::uint8_t>(maximumSurfaceFluidNeighborSlots));
            geometry.neighborCounts[cellIndex] = neighborCount;

            const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * maximumSurfaceFluidNeighborSlots;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const std::uint32_t neighborIndex =
                    (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                const double centerDistanceMeters = std::max(planetRadiusMeters * edge.centerArcRadians, 1.0);
                const double edgeWidthMeters = planetRadiusMeters * edge.edgeArcRadians;
                const std::uint8_t reverseNeighborCount =
                    std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[neighborIndex],
                                           static_cast<std::uint8_t>(maximumSurfaceFluidNeighborSlots));
                geometry.outflowNeighborEdges[baseSlot + slot] = SurfaceFluidOutflowNeighborEdge{
                    .neighborCellIndex = neighborIndex,
                    .edgeWidthMeters = edgeWidthMeters,
                    .edgeWidthOverCenterDistance = edgeWidthMeters / centerDistanceMeters,
                };

                std::uint32_t reverseSlot = 0U;
                for (std::uint8_t candidateSlot = 0U; candidateSlot < reverseNeighborCount; ++candidateSlot) {
                    if (surfaceGrid.cellIncidentEdgeIndices[neighborIndex][candidateSlot] == edgeIndex) {
                        reverseSlot = candidateSlot;
                        break;
                    }
                }
                geometry.reverseNeighborLinks[baseSlot + slot] = SurfaceFluidReverseNeighborLink{
                    .neighborCellIndex = neighborIndex,
                    .reverseFlatSlotIndex = neighborIndex * maximumSurfaceFluidNeighborSlots + reverseSlot,
                };
            }
        }
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, buildChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            buildChunk(chunkIndex);
        }
    }
    for (const auto& pendingCell : preCommitState.pendingMobileSurfaceFluid.cells) {
        if (pendingCell.cellIndex < cellCount) {
            geometry.bedElevationMeters[pendingCell.cellIndex] -= pendingCell.appliedAiryElevationOffsetMeters;
        }
    }
    return geometry;
}

} // namespace derivean::simulation::crustalSurface
