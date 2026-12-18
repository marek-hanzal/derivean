#pragma once

#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalSurface {

inline constexpr std::size_t stratigraphyAdvectionChunkSize = 2048U;
inline constexpr std::size_t maximumAdvectionNeighborsPerCell = 6U;

template <typename Callback>
void dispatchStratigraphyAdvectionChunks(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (count + stratigraphyAdvectionChunkSize - 1U) / stratigraphyAdvectionChunkSize);
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * stratigraphyAdvectionChunkSize;
            const std::size_t end = std::min(begin + stratigraphyAdvectionChunkSize, count);
            callback(chunkIndex, begin, end);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t begin = chunkIndex * stratigraphyAdvectionChunkSize;
            const std::size_t end = std::min(begin + stratigraphyAdvectionChunkSize, count);
            callback(chunkIndex, begin, end);
        }
    }
}

struct GradientNeighborTerm {
    std::uint32_t neighborCellIndex = 0U;
    double weightEastPerMeter = 0.0;
    double weightNorthPerMeter = 0.0;
};

struct PrecomputedAdvectionStencil {
    std::vector<double> cellAreaSquareMeters;
    std::vector<double> inverseCellAreaPerSquareMeter;
    std::vector<std::uint8_t> gradientNeighborCounts;
    std::vector<GradientNeighborTerm> gradientNeighborTerms;
    std::vector<std::uint32_t> edgeDonorCells;
    std::vector<std::uint32_t> edgeReceiverCells;
    std::vector<double> edgeFlowAreaSquareMeters;
    std::vector<double> edgeSafeFlowAreaSquareMeters;
    std::vector<double> edgeCharacteristicFactors;
    std::vector<double> edgeDonorToReceiverEastMeters;
    std::vector<double> edgeDonorToReceiverNorthMeters;
    std::vector<double> edgeReceiverToDonorEastMeters;
    std::vector<double> edgeReceiverToDonorNorthMeters;
    std::vector<std::uint8_t> outgoingCounts;
    std::vector<std::uint32_t> outgoingEdges;
    std::vector<std::uint8_t> incomingCounts;
    std::vector<std::uint32_t> incomingEdges;
    std::uint32_t donorOutflowClippedCellCount = 0U;
};

[[nodiscard]] PrecomputedAdvectionStencil buildPrecomputedAdvectionStencil(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
    std::span<const double> edgeNormalSpeedsMetersPerSecond, double substepDurationSeconds,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
