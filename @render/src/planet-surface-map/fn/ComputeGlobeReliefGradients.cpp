#include "planet-surface-map/fn/ComputeGlobeReliefGradients.hpp"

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

[[nodiscard]] glm::dvec3 toDoubleVector(const core::Vector3Double& vector) noexcept {
    return glm::dvec3{vector.coordinateX, vector.coordinateY, vector.coordinateZ};
}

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

template <typename Callback>
void forEachValidVoronoiNeighbor(const derivean::world::voronoiSphere::VoronoiSphereGrid& grid, std::size_t cellIndex,
                                 std::size_t cellCount, bool hasDirectNeighborTable,
                                 Callback&& visitNeighbor) noexcept {
    const std::uint32_t neighborCount = std::min<std::uint32_t>(grid.cellPolygonVertexCounts[cellIndex], 6U);
    if (hasDirectNeighborTable) {
        const auto& neighbors = grid.cellNeighborIndices[cellIndex];
        for (std::uint32_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborIndex = neighbors[slot];
            if (neighborIndex < cellCount) {
                visitNeighbor(neighborIndex);
            }
        }
        return;
    }
    for (std::uint32_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
        if (edgeIndex >= grid.edges.size()) {
            continue;
        }
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t neighborIndex =
            edge.firstCellIndex == cellIndex ? edge.secondCellIndex : edge.firstCellIndex;
        if (neighborIndex < cellCount) {
            visitNeighbor(neighborIndex);
        }
    }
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
                forEachValidVoronoiNeighbor(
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
            // VoronoiSphereGrid::cellDirections are already unit vectors; avoid redundant per-neighbor normalize().
            const glm::dvec3 normalUnit = toDoubleVector(grid.cellDirections[cellIndex]);
            const glm::dvec3 eastUnit = toDoubleVector(grid.cellEastTangents[cellIndex]);
            const glm::dvec3 northUnit = toDoubleVector(grid.cellNorthTangents[cellIndex]);
            const double centerElevationMeters = filteredElevations[cellIndex];

            double matrixEastEast = 0.0;
            double matrixEastNorth = 0.0;
            double matrixNorthNorth = 0.0;
            double rightHandEast = 0.0;
            double rightHandNorth = 0.0;

            forEachValidVoronoiNeighbor(
                grid, cellIndex, cellCount, hasDirectNeighborTable, [&](std::uint32_t neighborIndex) noexcept {
                    const glm::dvec3 neighborUnit = toDoubleVector(grid.cellDirections[neighborIndex]);
                    const glm::dvec3 tangentOffsetMeters =
                        meanSurfaceRadiusMeters * (neighborUnit - normalUnit * glm::dot(neighborUnit, normalUnit));
                    const double offsetEastMeters = glm::dot(tangentOffsetMeters, eastUnit);
                    const double offsetNorthMeters = glm::dot(tangentOffsetMeters, northUnit);
                    const double squaredDistanceMeters =
                        offsetEastMeters * offsetEastMeters + offsetNorthMeters * offsetNorthMeters;
                    if (!(squaredDistanceMeters > 1.0)) {
                        return;
                    }
                    const double weight = 1.0 / squaredDistanceMeters;
                    const double deltaElevationMeters = filteredElevations[neighborIndex] - centerElevationMeters;
                    matrixEastEast += weight * offsetEastMeters * offsetEastMeters;
                    matrixEastNorth += weight * offsetEastMeters * offsetNorthMeters;
                    matrixNorthNorth += weight * offsetNorthMeters * offsetNorthMeters;
                    rightHandEast += weight * offsetEastMeters * deltaElevationMeters;
                    rightHandNorth += weight * offsetNorthMeters * deltaElevationMeters;
                });

            const double determinant = matrixEastEast * matrixNorthNorth - matrixEastNorth * matrixEastNorth;
            glm::dvec3 finalGradient{0.0};
            if (determinant > 1.0e-18) {
                const double slopeEast =
                    (matrixNorthNorth * rightHandEast - matrixEastNorth * rightHandNorth) / determinant;
                const double slopeNorth =
                    (matrixEastEast * rightHandNorth - matrixEastNorth * rightHandEast) / determinant;
                const glm::dvec3 rawGradient = slopeEast * eastUnit + slopeNorth * northUnit;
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
            forEachValidVoronoiNeighbor(grid, cellIndex, cellCount, hasDirectNeighborTable,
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
