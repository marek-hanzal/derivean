#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/BuildSparseVoronoiMultigrid.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "column-climate/schema/SparseVoronoiMultigridHierarchy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <numbers>
#include <span>
#include <vector>

namespace derivean::simulation::columnClimate::detail {

// Thread-local cache for the Stommel barotropic ocean operator matrix and its geometric multigrid hierarchy.
// Validated strictly by (subdivisionLevel, lloydRelaxationIterations, cellCount, planetRadiusMeters, rotationRate)
// plus exact byte-for-byte activeOceanMask equality so cache hits are 0-ULP bit-identical.
struct CachedStommelOceanOperator {
    std::uint32_t subdivisionLevel = 0U;
    std::uint32_t lloydRelaxationIterations = 0U;
    std::uint32_t cellCount = 0U;
    std::uint64_t planetRadiusBits = 0U;
    std::uint64_t rotationRateBits = 0U;
    std::vector<std::uint8_t> activeOceanMask{};
    SparseVoronoiLinearSystem stommelSystem{};
    SparseVoronoiMultigridHierarchy stommelMultigrid{};
    bool hasMultigrid = false;
    bool operatorValid = false;
};

[[nodiscard]] inline bool matchesCachedStommelOperator(const CachedStommelOceanOperator& cached,
                                                       const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                       double planetaryRotationRateRadiansPerSecond,
                                                       std::span<const std::uint8_t> activeOceanMask) noexcept {
    const std::uint32_t cellCount = grid.totalCellCount;
    return cached.operatorValid && cached.subdivisionLevel == grid.subdivisionLevel &&
           cached.lloydRelaxationIterations == grid.lloydRelaxationIterations && cached.cellCount == cellCount &&
           cached.planetRadiusBits == std::bit_cast<std::uint64_t>(grid.planetRadiusMeters) &&
           cached.rotationRateBits == std::bit_cast<std::uint64_t>(planetaryRotationRateRadiansPerSecond) &&
           cached.stommelSystem.cellCount == cellCount && cached.activeOceanMask.size() == cellCount &&
           (cellCount == 0U || std::memcmp(cached.activeOceanMask.data(), activeOceanMask.data(), cellCount) == 0);
}

[[nodiscard]] inline double evaluateOceanEdgeWindStressCurlTerm(
    double edgeArcRadians, const core::Vector3Double& counterClockwiseUnitTangent, std::int8_t incidentSign,
    std::size_t cellIndex, std::uint32_t neighborIndex, bool neighborActive, double planetRadiusMeters,
    std::span<const core::Vector3Double> surfaceWindStressPascals) noexcept {
    const core::Vector3Double faceStress =
        neighborActive
            ? core::scaleVector(
                  core::addVectors(surfaceWindStressPascals[cellIndex], surfaceWindStressPascals[neighborIndex]), 0.5)
            : surfaceWindStressPascals[cellIndex];
    const double edgeLengthMeters = edgeArcRadians * planetRadiusMeters;
    return static_cast<double>(incidentSign) * core::computeDotProduct(faceStress, counterClockwiseUnitTangent) *
           edgeLengthMeters;
}

inline void prefetchActiveOceanLookaheadEdges(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                              std::span<const std::uint8_t> activeOceanMask, std::size_t currentIndex,
                                              std::size_t endIndex,
                                              const world::voronoiSphere::VoronoiSphereEdge* edgesData) noexcept {
    const std::size_t lookaheadIndex = currentIndex + voronoiLargeEdgeGatherPrefetchLookahead;
    if (lookaheadIndex < endIndex && activeOceanMask[lookaheadIndex] != 0U) {
        prefetchCellIncidentLargeEdgesLowLocality(grid, lookaheadIndex, edgesData);
    }
}

inline void assembleStommelOceanSystemAndMultigrid(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                   const VoronoiDualEdgeTopology& dualTopology,
                                                   std::span<const std::uint8_t> activeOceanMask,
                                                   std::span<const core::Vector3Double> surfaceWindStressPascals,
                                                   double planetaryRotationRateRadiansPerSecond,
                                                   std::size_t cellChunkSize, core::WorkQueue* activeWorkQueue,
                                                   CachedStommelOceanOperator& cache) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    const bool operatorCacheHit =
        matchesCachedStommelOperator(cache, grid, planetaryRotationRateRadiansPerSecond, activeOceanMask);
    cache.stommelSystem.rightHandSide.assign(cellCount, 0.0);

    const auto* edgesData = grid.edges.data();
    if (operatorCacheHit) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, activeWorkQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    prefetchActiveOceanLookaheadEdges(grid, activeOceanMask, index, endIndex, edgesData);
                    if (activeOceanMask[index] == 0U) {
                        cache.stommelSystem.rightHandSide[index] = 0.0;
                        continue;
                    }
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[index];
                    double windStressCurlIntegral = 0.0;
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[index][slot];
                        const auto& edge = grid.edges[edgeIndex];
                        const std::uint32_t neighborIndex =
                            (edge.firstCellIndex == index) ? edge.secondCellIndex : edge.firstCellIndex;
                        windStressCurlIntegral += evaluateOceanEdgeWindStressCurlTerm(
                            edge.edgeArcRadians, dualTopology.edges[edgeIndex].counterClockwiseUnitTangent,
                            grid.cellIncidentEdgeSigns[index][slot], index, neighborIndex,
                            activeOceanMask[neighborIndex] != 0U, planetRadiusMeters, surfaceWindStressPascals);
                    }
                    cache.stommelSystem.rightHandSide[index] =
                        -windStressCurlIntegral / referenceSeawaterDensityKilogramsPerCubicMeter;
                }
            });
        return;
    }

    const double absoluteRotationRate = std::abs(planetaryRotationRateRadiansPerSecond);
    const double meanGridSpacingMeters =
        planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
    const double boundaryLayerWidthMeters =
        std::max(stommelMinimumBoundaryLayerWidthMeters, stommelGridSpacingBoundaryLayerFactor * meanGridSpacingMeters);
    const double stommelFrictionPerSecond =
        (2.0 * absoluteRotationRate / planetRadiusMeters) * boundaryLayerWidthMeters;
    const double aquaplanetRegularization =
        (stommelAquaplanetRegularizationRatio * stommelFrictionPerSecond) / (planetRadiusMeters * planetRadiusMeters);

    cache.stommelSystem.resize(cellCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, activeWorkQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                prefetchActiveOceanLookaheadEdges(grid, activeOceanMask, index, endIndex, edgesData);
                if (activeOceanMask[index] == 0U) {
                    cache.stommelSystem.clearInactiveRow(index);
                    continue;
                }
                const double cellArea = std::max(grid.cellAreasSquareMeters[index], 1.0);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[index];
                double diagonalSum = aquaplanetRegularization * cellArea;
                double windStressCurlIntegral = 0.0;
                std::uint8_t activeSlotCount = 0U;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[index][slot];
                    const std::int8_t incidentSign = grid.cellIncidentEdgeSigns[index][slot];
                    const auto& edge = grid.edges[edgeIndex];
                    const auto& dualEdge = dualTopology.edges[edgeIndex];
                    const std::uint32_t neighborIndex =
                        (edge.firstCellIndex == index) ? edge.secondCellIndex : edge.firstCellIndex;
                    const bool neighborActive = activeOceanMask[neighborIndex] != 0U;

                    const double diffusionConductance =
                        stommelFrictionPerSecond * dualEdge.edgeLengthOverCenterDistance;
                    const double rossbyFlux = static_cast<double>(incidentSign) * 2.0 *
                                              planetaryRotationRateRadiansPerSecond *
                                              dualEdge.deltaSineLatitudeStartMinusEnd;
                    const double absoluteRossby = std::abs(rossbyFlux);
                    const double upwindBlend =
                        (absoluteRossby > 1.0e-30 && diffusionConductance < 0.65 * absoluteRossby)
                            ? std::clamp(1.0 - (1.5 * diffusionConductance) / absoluteRossby, 0.0, 1.0)
                            : 0.0;

                    diagonalSum += diffusionConductance + 0.5 * rossbyFlux + 0.5 * upwindBlend * absoluteRossby;
                    if (neighborActive) {
                        auto& row = cache.stommelSystem.offDiagonalRows[index];
                        row.neighborCellIndices[activeSlotCount] = neighborIndex;
                        row.offDiagonalWeights[activeSlotCount] =
                            -diffusionConductance + 0.5 * rossbyFlux - 0.5 * upwindBlend * absoluteRossby;
                        ++activeSlotCount;
                    }
                    windStressCurlIntegral += evaluateOceanEdgeWindStressCurlTerm(
                        edge.edgeArcRadians, dualEdge.counterClockwiseUnitTangent, incidentSign, index, neighborIndex,
                        neighborActive, planetRadiusMeters, surfaceWindStressPascals);
                }
                cache.stommelSystem.neighborCounts[index] = activeSlotCount;
                cache.stommelSystem.padUnusedNeighborSlots(index, activeSlotCount);
                cache.stommelSystem.diagonalWeights[index] = diagonalSum;
                cache.stommelSystem.rightHandSide[index] =
                    -windStressCurlIntegral / referenceSeawaterDensityKilogramsPerCubicMeter;
            }
        });

    cache.hasMultigrid = buildSparseVoronoiMultigridHierarchy(cache.stommelSystem, grid.subdivisionLevel,
                                                              cache.stommelMultigrid, 1.0, {}, activeWorkQueue);
    cache.subdivisionLevel = grid.subdivisionLevel;
    cache.lloydRelaxationIterations = grid.lloydRelaxationIterations;
    cache.cellCount = cellCount;
    cache.planetRadiusBits = std::bit_cast<std::uint64_t>(grid.planetRadiusMeters);
    cache.rotationRateBits = std::bit_cast<std::uint64_t>(planetaryRotationRateRadiansPerSecond);
    cache.activeOceanMask.assign(activeOceanMask.begin(), activeOceanMask.end());
    cache.operatorValid = true;
}

} // namespace derivean::simulation::columnClimate::detail
