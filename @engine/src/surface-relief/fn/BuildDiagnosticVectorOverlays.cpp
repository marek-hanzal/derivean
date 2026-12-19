#include "surface-relief/fn/BuildDiagnosticVectorOverlays.hpp"

#include "surface-relief/fn/EvaluateVoronoiTangentGradient.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <span>
#include <utility>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr std::size_t vectorOverlayCellChunkSize = 2048U;

template <typename Callback>
void dispatchVectorOverlayChunks(core::WorkQueue* workQueue, std::size_t chunkCount, Callback&& callback) {
    if (workQueue == nullptr || chunkCount <= 1U) {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            callback(chunkIndex);
        }
        return;
    }
    workQueue->runBatch(chunkCount, std::forward<Callback>(callback));
}

[[nodiscard]] glm::dvec3 toDoubleVector(const core::Vector3Double& vector) noexcept {
    return {vector.coordinateX, vector.coordinateY, vector.coordinateZ};
}

[[nodiscard]] glm::vec4 encodeWorldTangentArrow(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                std::size_t cellIndex, double eastComponent, double northComponent,
                                                double normalizedStrength) noexcept {
    if (!std::isfinite(eastComponent) || !std::isfinite(northComponent) || !std::isfinite(normalizedStrength) ||
        !(normalizedStrength > 0.0)) {
        return glm::vec4{0.0f};
    }
    const glm::dvec3 normalUnit = glm::normalize(toDoubleVector(surfaceGrid.cellDirections[cellIndex]));
    const glm::dvec3 eastUnit = toDoubleVector(surfaceGrid.cellEastTangents[cellIndex]);
    const glm::dvec3 northUnit = toDoubleVector(surfaceGrid.cellNorthTangents[cellIndex]);
    glm::dvec3 tangent = eastComponent * eastUnit + northComponent * northUnit;
    tangent -= normalUnit * glm::dot(tangent, normalUnit);
    const double tangentLength = glm::length(tangent);
    if (!(tangentLength > 1.0e-18) || !std::isfinite(tangentLength)) {
        return glm::vec4{0.0f};
    }
    const glm::dvec3 unitTangent = tangent / tangentLength;
    return glm::vec4{
        static_cast<float>(unitTangent.x),
        static_cast<float>(unitTangent.y),
        static_cast<float>(unitTangent.z),
        static_cast<float>(std::clamp(normalizedStrength, 0.0, 1.0)),
    };
}

[[nodiscard]] std::vector<glm::vec4> buildHorizontalVelocityVectorOverlay(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, std::span<const double> eastVelocities,
    std::span<const double> northVelocities, core::WorkQueue* workQueue) {
    const std::size_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || eastVelocities.size() != cellCount || northVelocities.size() != cellCount) {
        return {};
    }
    double maximumSpeed = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double east = eastVelocities[cellIndex];
        const double north = northVelocities[cellIndex];
        if (std::isfinite(east) && std::isfinite(north)) {
            maximumSpeed = std::max(maximumSpeed, std::hypot(east, north));
        }
    }
    std::vector<glm::vec4> arrows(cellCount, glm::vec4{0.0f});
    if (!(maximumSpeed > 1.0e-15)) {
        return arrows;
    }
    const double inverseReferenceSpeed = 1.0 / std::max(maximumSpeed, 1.0e-12);
    const std::size_t chunkCount = (cellCount + vectorOverlayCellChunkSize - 1U) / vectorOverlayCellChunkSize;
    dispatchVectorOverlayChunks(workQueue, chunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * vectorOverlayCellChunkSize;
        const std::size_t endCell = std::min(beginCell + vectorOverlayCellChunkSize, cellCount);
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double east = eastVelocities[cellIndex];
            const double north = northVelocities[cellIndex];
            if (!std::isfinite(east) || !std::isfinite(north)) {
                continue;
            }
            const double speed = std::hypot(east, north);
            if (!(speed > 1.0e-15)) {
                continue;
            }
            const double strength = std::pow(std::clamp(speed * inverseReferenceSpeed, 0.0, 1.0), 0.55);
            arrows[cellIndex] = encodeWorldTangentArrow(surfaceGrid, cellIndex, east, north, strength);
        }
    });
    return arrows;
}

} // namespace

std::vector<glm::vec4> buildPlateVelocityVectorOverlay(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                       const simulation::planetColumns::PlanetColumns* columns,
                                                       core::WorkQueue* workQueue) {
    if (columns == nullptr) {
        return {};
    }
    return buildHorizontalVelocityVectorOverlay(surfaceGrid, columns->plateVelocityEastMetersPerSecond,
                                                columns->plateVelocityNorthMetersPerSecond, workQueue);
}

std::vector<glm::vec4> buildSlabPullVectorOverlay(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                  const simulation::planetColumns::PlanetColumns* columns,
                                                  core::WorkQueue* workQueue) {
    const std::size_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || columns == nullptr || columns->slabPullLoadKilogramsPerSquareMeter.size() != cellCount ||
        columns->slabPullDirectionEast.size() != cellCount || columns->slabPullDirectionNorth.size() != cellCount) {
        return {};
    }
    double maximumBuoyancy = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double load = columns->slabPullLoadKilogramsPerSquareMeter[cellIndex];
        if (std::isfinite(load) && load > 0.0 &&
            std::hypot(columns->slabPullDirectionEast[cellIndex], columns->slabPullDirectionNorth[cellIndex]) >
                1.0e-6) {
            maximumBuoyancy = std::max(maximumBuoyancy, load);
        }
    }
    std::vector<glm::vec4> arrows(cellCount, glm::vec4{0.0f});
    if (!(maximumBuoyancy > 1.0e-12)) {
        return arrows;
    }
    const double inverseMaximum = 1.0 / maximumBuoyancy;
    const std::size_t chunkCount = (cellCount + vectorOverlayCellChunkSize - 1U) / vectorOverlayCellChunkSize;
    dispatchVectorOverlayChunks(workQueue, chunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * vectorOverlayCellChunkSize;
        const std::size_t endCell = std::min(beginCell + vectorOverlayCellChunkSize, cellCount);
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double load = columns->slabPullLoadKilogramsPerSquareMeter[cellIndex];
            const double east = columns->slabPullDirectionEast[cellIndex];
            const double north = columns->slabPullDirectionNorth[cellIndex];
            if (!std::isfinite(load) || !(load > 0.0) || !(std::hypot(east, north) > 1.0e-6)) {
                continue;
            }
            const double strength = std::pow(std::clamp(load * inverseMaximum, 0.0, 1.0), 0.50);
            arrows[cellIndex] = encodeWorldTangentArrow(surfaceGrid, cellIndex, east, north, strength);
        }
    });
    return arrows;
}

std::vector<glm::vec4> buildRidgePushVectorOverlay(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                   double meanSurfaceRadiusMeters,
                                                   const simulation::planetColumns::PlanetColumns* columns,
                                                   core::WorkQueue* workQueue) {
    const std::size_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || !(meanSurfaceRadiusMeters > 0.0) || columns == nullptr ||
        columns->lithosphereThicknessMeters.size() != cellCount) {
        return {};
    }
    std::vector<double> squaredThickness(cellCount, 0.0);
    double maximumThickness = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double thickness = std::max(0.0, columns->lithosphereThicknessMeters[cellIndex]);
        squaredThickness[cellIndex] = thickness * thickness;
        maximumThickness = std::max(maximumThickness, thickness);
    }
    std::vector<glm::vec4> arrows(cellCount, glm::vec4{0.0f});
    if (!(maximumThickness > 1.0e-6)) {
        return arrows;
    }

    const bool hasDirectNeighbors = surfaceGrid.cellNeighborIndices.size() == cellCount;
    std::vector<double> eastGradients(cellCount, 0.0);
    std::vector<double> northGradients(cellCount, 0.0);
    double maximumGradient = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const LocalTangentGradient gradient = evaluateVoronoiScalarTangentGradient(
            surfaceGrid, meanSurfaceRadiusMeters, cellIndex, squaredThickness, hasDirectNeighbors);
        if (!gradient.valid) {
            continue;
        }
        eastGradients[cellIndex] = gradient.eastGradient;
        northGradients[cellIndex] = gradient.northGradient;
        maximumGradient = std::max(maximumGradient, std::hypot(gradient.eastGradient, gradient.northGradient));
    }
    if (!(maximumGradient > 1.0e-12)) {
        return arrows;
    }
    const double inverseMaximum = 1.0 / maximumGradient;
    const std::size_t chunkCount = (cellCount + vectorOverlayCellChunkSize - 1U) / vectorOverlayCellChunkSize;
    dispatchVectorOverlayChunks(workQueue, chunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * vectorOverlayCellChunkSize;
        const std::size_t endCell = std::min(beginCell + vectorOverlayCellChunkSize, cellCount);
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double magnitude = std::hypot(eastGradients[cellIndex], northGradients[cellIndex]);
            if (!(magnitude > 1.0e-12)) {
                continue;
            }
            const double strength = std::pow(std::clamp(magnitude * inverseMaximum, 0.0, 1.0), 0.55);
            arrows[cellIndex] = encodeWorldTangentArrow(surfaceGrid, cellIndex, eastGradients[cellIndex],
                                                        northGradients[cellIndex], strength);
        }
    });
    return arrows;
}

std::vector<glm::vec4> buildMantleVelocityVectorOverlay(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                        const simulation::planetColumns::PlanetColumns* columns,
                                                        core::WorkQueue* workQueue) {
    if (columns == nullptr) {
        return {};
    }
    return buildHorizontalVelocityVectorOverlay(surfaceGrid, columns->mantleVelocityEastMetersPerSecond,
                                                columns->mantleVelocityNorthMetersPerSecond, workQueue);
}

} // namespace derivean::engine::surfaceExplorer
