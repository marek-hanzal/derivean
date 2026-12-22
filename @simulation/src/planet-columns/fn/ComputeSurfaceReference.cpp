#include "planet-columns/fn/PlanetColumnBalance.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>

namespace derivean::simulation::planetColumns {
namespace {

struct ChunkSurfaceReference {
    double minimumRadius = std::numeric_limits<double>::infinity();
    double maximumRadius = -std::numeric_limits<double>::infinity();
    double weightedRadius = 0.0;
    double volume = 0.0;
    double solidAngle = 0.0;
};

} // namespace

world::SurfaceReference computeSurfaceReference(const PlanetColumns& columns, core::WorkQueue* workQueue) noexcept {
    world::SurfaceReference reference{};
    const double baseRadius = columns.parameters.referenceRadiusMeters;
    const std::uint32_t cellCount = columns.columnCount();
    if (!(baseRadius > 0.0) || cellCount == 0U || columns.elevationMeters.size() != cellCount) {
        return reference;
    }

    const auto& solidAngles = columns.grid->cellSolidAnglesSteradians;
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = computeDeterministicChunkCount(cellCount, chunkSize);
    DeterministicChunkBuffer<ChunkSurfaceReference> chunkTotalsBuffer(chunkCount);
    ChunkSurfaceReference* chunkTotals = chunkTotalsBuffer.data();

    dispatchDeterministicChunks(cellCount, chunkSize, workQueue,
                                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                                    double minimumRadius = std::numeric_limits<double>::infinity();
                                    double maximumRadius = -std::numeric_limits<double>::infinity();
                                    world::CompensatedSum weightedRadiusSum{};
                                    world::CompensatedSum volumeSum{};
                                    world::CompensatedSum solidAngleSum{};
                                    for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                                        const double radius =
                                            std::max(1.0, baseRadius + columns.elevationMeters[columnIndex]);
                                        const double solidAngle = solidAngles[columnIndex];
                                        minimumRadius = std::min(minimumRadius, radius);
                                        maximumRadius = std::max(maximumRadius, radius);
                                        world::accumulate(weightedRadiusSum, solidAngle * radius);
                                        world::accumulate(volumeSum, (solidAngle / 3.0) * radius * radius * radius);
                                        world::accumulate(solidAngleSum, solidAngle);
                                    }
                                    chunkTotals[chunkIndex] = ChunkSurfaceReference{
                                        .minimumRadius = minimumRadius,
                                        .maximumRadius = maximumRadius,
                                        .weightedRadius = world::combined(weightedRadiusSum),
                                        .volume = world::combined(volumeSum),
                                        .solidAngle = world::combined(solidAngleSum),
                                    };
                                });

    double minimumRadius = std::numeric_limits<double>::infinity();
    double maximumRadius = -std::numeric_limits<double>::infinity();
    world::CompensatedSum weightedRadiusSum{};
    world::CompensatedSum volumeSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        const auto& chunk = chunkTotals[chunkIndex];
        minimumRadius = std::min(minimumRadius, chunk.minimumRadius);
        maximumRadius = std::max(maximumRadius, chunk.maximumRadius);
        world::accumulate(weightedRadiusSum, chunk.weightedRadius);
        world::accumulate(volumeSum, chunk.volume);
        world::accumulate(solidAngleSum, chunk.solidAngle);
    }

    const double totalSolidAngle = world::combined(solidAngleSum);
    reference.minimumSurfaceRadiusMeters = minimumRadius;
    reference.maximumSurfaceRadiusMeters = maximumRadius;
    reference.meanSurfaceRadiusMeters =
        totalSolidAngle > 0.0 ? (world::combined(weightedRadiusSum) / totalSolidAngle) : baseRadius;
    reference.totalVolumeCubicMeters = world::combined(volumeSum);
    reference.equalVolumeRadiusMeters = std::cbrt((3.0 * reference.totalVolumeCubicMeters) / (4.0 * std::numbers::pi));
    return reference;
}

} // namespace derivean::simulation::planetColumns
