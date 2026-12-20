#pragma once

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnFracture {

// Computes the physical-radius (~0.22 * R_planet, ~1,400 km on Earth) regional maximum of a per-edge driving score on
// every Voronoi cell via deterministic ping-pong neighbor-max dilation. Resolution-independent across L4..L7,
// rotationally isotropic on S^2, identically constant on uniform Seed 0, and bitwise 1T == NT deterministic.
inline void computeRegionalPeakEdgeDrivingPerCell(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                  std::span<const double> edgeDrivingScore,
                                                  std::vector<double>& outCellRegionalPeak,
                                                  core::WorkQueue* workQueue = nullptr) {
    const std::uint32_t cellCount = grid.totalCellCount;
    outCellRegionalPeak.assign(cellCount, 0.0);
    if (cellCount == 0U || edgeDrivingScore.size() != grid.edges.size()) {
        return;
    }

    // Initial cell peak from directly incident edges.
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                double peak = 0.0;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    peak = std::max(peak, edgeDrivingScore[grid.cellIncidentEdgeIndices[cellIndex][slot]]);
                }
                outCellRegionalPeak[cellIndex] = peak;
            }
        });

    const double meanCellSpacingMeters = std::max(grid.targetCellSpacingKilometers * 1000.0, 1000.0);
    const double shadowRadiusMeters = fractureStressShadowingRadiusFraction * std::max(grid.planetRadiusMeters, 1.0);
    const std::uint32_t dilationRings =
        static_cast<std::uint32_t>(std::clamp(std::round(shadowRadiusMeters / meanCellSpacingMeters), 1.0, 16.0));

    std::vector<double> scratchBuffer(cellCount, 0.0);
    for (std::uint32_t ring = 0U; ring < dilationRings; ++ring) {
        const double* sourcePointer = outCellRegionalPeak.data();
        double* targetPointer = scratchBuffer.data();
        planetColumns::dispatchDeterministicChunks(
            cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    double localMaximum = sourcePointer[cellIndex];
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const auto& edge = grid.edges[grid.cellIncidentEdgeIndices[cellIndex][slot]];
                        const std::uint32_t neighborIndex =
                            (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                        localMaximum = std::max(localMaximum, sourcePointer[neighborIndex]);
                    }
                    targetPointer[cellIndex] = localMaximum;
                }
            });
        outCellRegionalPeak.swap(scratchBuffer);
    }
}

// Smoothstep weight over [smoothLocalizationLowerFraction, 1.0] of the regional driving peak: allows oblique
// multi-edge curved fault propagation (zero 1-edge 60-degree grid locking) while suppressing flanking slush.
[[nodiscard]] inline double evaluateSmoothRegionalBandWeight(double edgeDriving, double regionalPeak) noexcept {
    if (!(edgeDriving > 0.0) || !(regionalPeak > 0.0)) {
        return 0.0;
    }
    const double relativeStrength = edgeDriving / regionalPeak;
    if (relativeStrength <= smoothLocalizationLowerFraction) {
        return 0.0;
    }
    const double normalizedBand = std::clamp(
        (relativeStrength - smoothLocalizationLowerFraction) / (1.0 - smoothLocalizationLowerFraction), 0.0, 1.0);
    return normalizedBand * normalizedBand * (3.0 - 2.0 * normalizedBand);
}

} // namespace derivean::simulation::columnFracture
