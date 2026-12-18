#include "planet-surface-map/fn/ComputeGlobeReliefGradients.hpp"

#include "surface-relief/fn/EvaluateVoronoiTangentGradient.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <mutex>
#include <numbers>
#include <thread>
#include <utility>

namespace derivean::render::world {
namespace {

constexpr std::size_t gradientCellChunkSize = 2048U;
constexpr std::size_t parallelGradientMinimumCells = 16384U;

[[nodiscard]] std::size_t computeGradientSharedWorkerCount() noexcept {
    const auto hardwareConcurrency = static_cast<std::size_t>(std::thread::hardware_concurrency());
    return std::clamp<std::size_t>(hardwareConcurrency / 2U, 2U, 6U);
}

template <typename Callback>
void runGradientChunks(core::WorkQueue* workQueue, std::size_t chunkCount, Callback&& callback) {
    if (workQueue == nullptr || chunkCount <= 1U) {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            callback(chunkIndex);
        }
        return;
    }
    workQueue->runBatch(chunkCount, std::forward<Callback>(callback));
}

} // namespace

std::vector<glm::vec4> computeGlobeReliefGradients(const derivean::world::voronoiSphere::VoronoiSphereGrid& grid,
                                                   double meanSurfaceRadiusMeters,
                                                   std::span<const double> surfaceElevationsMeters,
                                                   core::WorkQueue* workQueue) {
    const std::size_t cellCount = grid.totalCellCount;
    std::vector<glm::vec4> gradients(cellCount, glm::vec4{0.0f});
    if (cellCount == 0U || surfaceElevationsMeters.size() != cellCount || !(meanSurfaceRadiusMeters > 0.0)) {
        return gradients;
    }

    static std::mutex sharedQueueMutex;
    static core::WorkQueue sharedQueue{computeGradientSharedWorkerCount()};
    std::unique_lock<std::mutex> sharedQueueLock;
    core::WorkQueue* activeWorkQueue = workQueue;
    if (activeWorkQueue == nullptr && cellCount >= parallelGradientMinimumCells) {
        sharedQueueLock = std::unique_lock<std::mutex>(sharedQueueMutex, std::try_to_lock);
        if (sharedQueueLock.owns_lock()) {
            activeWorkQueue = &sharedQueue;
        }
    }

    const bool hasDirectNeighborTable = grid.cellNeighborIndices.size() == cellCount;
    const std::size_t chunkCount = (cellCount + gradientCellChunkSize - 1U) / gradientCellChunkSize;

    // Edge-preserving bilateral pre-filter on a temporary elevation copy (Tomasi & Manduchi 1998, see
    // docs/credits.md) removes sub-threshold Voronoi interior dimples while keeping mountain escarpments sharp.
    constexpr double bilateralRangeSigmaMeters = 650.0;
    constexpr double inverseTwoSigmaSquared = 0.5 / (bilateralRangeSigmaMeters * bilateralRangeSigmaMeters);
    std::vector<double> filteredElevations(surfaceElevationsMeters.begin(), surfaceElevationsMeters.end());
    std::vector<double> nextFilteredElevations(cellCount);
    for (int passIndex = 0; passIndex < 2; ++passIndex) {
        runGradientChunks(activeWorkQueue, chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t beginCell = chunkIndex * gradientCellChunkSize;
            const std::size_t endCell = std::min(beginCell + gradientCellChunkSize, cellCount);
            for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const double centerElevation = filteredElevations[cellIndex];
                double weightedElevationSum = centerElevation;
                double totalWeight = 1.0;
                engine::surfaceExplorer::forEachValidVoronoiNeighbor(
                    grid, cellIndex, cellCount, hasDirectNeighborTable, [&](std::uint32_t neighborIndex) noexcept {
                        const double neighborElevation = filteredElevations[neighborIndex];
                        const double deltaElevation = neighborElevation - centerElevation;
                        // Fast-skip transcendental exp() when neighbor elevation is identical (flat oceans/plains).
                        const double rangeWeight =
                            (deltaElevation == 0.0)
                                ? 1.0
                                : std::exp(-(deltaElevation * deltaElevation) * inverseTwoSigmaSquared);
                        weightedElevationSum += rangeWeight * neighborElevation;
                        totalWeight += rangeWeight;
                    });
                nextFilteredElevations[cellIndex] = weightedElevationSum / totalWeight;
            }
        });
        filteredElevations.swap(nextFilteredElevations);
    }

    // Resolution-consistent cartographic slope exaggeration (Horn 1981, see docs/credits.md):
    // scales planetary-scale Voronoi slopes so kilometer-scale mountains, continents, and rifts show clear
    // matte 3D relief from orbit while remaining strictly zero on uniform elevations.
    const double characteristicCellSpacingMeters =
        meanSurfaceRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
    const double reliefSlopeExaggeration = std::clamp(characteristicCellSpacingMeters / 6500.0, 8.0, 30.0);
    constexpr double maximumEffectiveSlope = 1.35;
    constexpr double minimumReliefSlopeThreshold = 0.0012;
    constexpr double fullReliefSlopeThreshold = 0.0055;

    runGradientChunks(activeWorkQueue, chunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * gradientCellChunkSize;
        const std::size_t endCell = std::min(beginCell + gradientCellChunkSize, cellCount);
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const glm::dvec3 eastUnit = engine::surfaceExplorer::toDoubleVector3(grid.cellEastTangents[cellIndex]);
            const glm::dvec3 northUnit = engine::surfaceExplorer::toDoubleVector3(grid.cellNorthTangents[cellIndex]);
            const auto localGradient = engine::surfaceExplorer::evaluateVoronoiScalarTangentGradient(
                grid, meanSurfaceRadiusMeters, cellIndex, filteredElevations, hasDirectNeighborTable);

            glm::dvec3 finalGradient{0.0};
            if (localGradient.valid) {
                const glm::dvec3 rawGradient =
                    localGradient.eastGradient * eastUnit + localGradient.northGradient * northUnit;
                const double rawMagnitude = glm::length(rawGradient);
                const double normalizedSlope = std::clamp((rawMagnitude - minimumReliefSlopeThreshold) /
                                                              (fullReliefSlopeThreshold - minimumReliefSlopeThreshold),
                                                          0.0, 1.0);
                const double slopeReliefWeight = normalizedSlope * normalizedSlope * (3.0 - 2.0 * normalizedSlope);
                const glm::dvec3 scaledGradient = (reliefSlopeExaggeration * slopeReliefWeight) * rawGradient;
                const double scaledMagnitude = glm::length(scaledGradient);
                if (scaledMagnitude > 0.0) {
                    const double normalizedRatio = scaledMagnitude / maximumEffectiveSlope;
                    finalGradient = scaledGradient / std::sqrt(1.0 + normalizedRatio * normalizedRatio);
                }
            }

            gradients[cellIndex] = glm::vec4{
                static_cast<float>(finalGradient.x),
                static_cast<float>(finalGradient.y),
                static_cast<float>(finalGradient.z),
                static_cast<float>(surfaceElevationsMeters[cellIndex]),
            };
        }
    });

    // One-ring gradient vector smoothing suppresses alternating single-cell Voronoi dimples while preserving
    // multi-cell continental margins, mountain chains, and trenches (zero gradient remains strictly zero).
    std::vector<glm::vec4> smoothedGradients(cellCount);
    runGradientChunks(activeWorkQueue, chunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * gradientCellChunkSize;
        const std::size_t endCell = std::min(beginCell + gradientCellChunkSize, cellCount);
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const glm::vec3 centerGradient(gradients[cellIndex]);
            glm::vec3 neighborSum{0.0f};
            std::uint32_t validNeighbors = 0U;
            engine::surfaceExplorer::forEachValidVoronoiNeighbor(grid, cellIndex, cellCount, hasDirectNeighborTable,
                                                                 [&](std::uint32_t neighborIndex) noexcept {
                                                                     neighborSum += glm::vec3(gradients[neighborIndex]);
                                                                     ++validNeighbors;
                                                                 });
            const glm::vec3 blended =
                validNeighbors > 0U
                    ? (0.5f * centerGradient + (0.5f / static_cast<float>(validNeighbors)) * neighborSum)
                    : centerGradient;
            smoothedGradients[cellIndex] = glm::vec4{blended, gradients[cellIndex].w};
        }
    });

    return smoothedGradients;
}

} // namespace derivean::render::world
