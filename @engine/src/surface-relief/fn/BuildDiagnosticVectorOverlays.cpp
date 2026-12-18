// Cohesive planetary diagnostic tangent-vector overlay builder (~320 lines): packs world-space unit tangent arrows
// for plate velocity, trench slab pull, thermal lithosphere ridge push, and 3D upper-mantle convection velocity across
// WorkQueue with exact 1T == NT bitwise parity.
#include "surface-relief/fn/BuildDiagnosticVectorOverlays.hpp"

#include "surface-relief/fn/EvaluateVoronoiTangentGradient.hpp"
#include "surface-relief/fn/InterpolateMantleHorizontalVelocity.hpp"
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

[[nodiscard]] glm::vec4 encodeWorldTangentArrow(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                std::size_t cellIndex, double eastComponent, double northComponent,
                                                double normalizedStrength) noexcept {
    if (!std::isfinite(eastComponent) || !std::isfinite(northComponent) || !std::isfinite(normalizedStrength) ||
        !(normalizedStrength > 0.0)) {
        return glm::vec4{0.0f};
    }
    const glm::dvec3 normalUnit = glm::normalize(toDoubleVector3(surfaceGrid.cellDirections[cellIndex]));
    const glm::dvec3 eastUnit = toDoubleVector3(surfaceGrid.cellEastTangents[cellIndex]);
    const glm::dvec3 northUnit = toDoubleVector3(surfaceGrid.cellNorthTangents[cellIndex]);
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
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, std::span<const float> eastVelocitiesMetersPerSecond,
    std::span<const float> northVelocitiesMetersPerSecond, core::WorkQueue* workQueue) {
    const std::size_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || eastVelocitiesMetersPerSecond.size() != cellCount ||
        northVelocitiesMetersPerSecond.size() != cellCount) {
        return {};
    }

    const std::size_t chunkCount = (cellCount + vectorOverlayCellChunkSize - 1U) / vectorOverlayCellChunkSize;
    std::vector<double> chunkMaximumSpeeds(chunkCount, 0.0);
    dispatchVectorOverlayChunks(workQueue, chunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * vectorOverlayCellChunkSize;
        const std::size_t endCell = std::min(beginCell + vectorOverlayCellChunkSize, cellCount);
        double localMaximum = 0.0;
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const float rawEast = eastVelocitiesMetersPerSecond[cellIndex];
            const float rawNorth = northVelocitiesMetersPerSecond[cellIndex];
            if (!std::isfinite(rawEast) || !std::isfinite(rawNorth)) {
                continue;
            }
            localMaximum =
                std::max(localMaximum, std::hypot(static_cast<double>(rawEast), static_cast<double>(rawNorth)));
        }
        chunkMaximumSpeeds[chunkIndex] = localMaximum;
    });

    double maximumSpeedMetersPerSecond = 0.0;
    for (const double chunkMaximum : chunkMaximumSpeeds) {
        maximumSpeedMetersPerSecond = std::max(maximumSpeedMetersPerSecond, chunkMaximum);
    }

    std::vector<glm::vec4> arrows(cellCount, glm::vec4{0.0f});
    if (!(maximumSpeedMetersPerSecond > 1.0e-15)) {
        return arrows;
    }

    const double inverseReferenceSpeed = 1.0 / std::max(maximumSpeedMetersPerSecond, 1.0e-12);
    dispatchVectorOverlayChunks(workQueue, chunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * vectorOverlayCellChunkSize;
        const std::size_t endCell = std::min(beginCell + vectorOverlayCellChunkSize, cellCount);
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const float rawEast = eastVelocitiesMetersPerSecond[cellIndex];
            const float rawNorth = northVelocitiesMetersPerSecond[cellIndex];
            if (!std::isfinite(rawEast) || !std::isfinite(rawNorth)) {
                continue;
            }
            const double eastVelocity = static_cast<double>(rawEast);
            const double northVelocity = static_cast<double>(rawNorth);
            const double speed = std::hypot(eastVelocity, northVelocity);
            if (!(speed > 1.0e-15)) {
                continue;
            }
            const double strength = std::pow(std::clamp(speed * inverseReferenceSpeed, 0.0, 1.0), 0.55);
            arrows[cellIndex] = encodeWorldTangentArrow(surfaceGrid, cellIndex, eastVelocity, northVelocity, strength);
        }
    });
    return arrows;
}

} // namespace

std::vector<glm::vec4> buildPlateVelocityVectorOverlay(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, core::WorkQueue* workQueue) {
    if (crustalSurface == nullptr) {
        return {};
    }
    return buildHorizontalVelocityVectorOverlay(surfaceGrid, crustalSurface->plateVelocityEastMetersPerSecond,
                                                crustalSurface->plateVelocityNorthMetersPerSecond, workQueue);
}

std::vector<glm::vec4> buildSlabPullVectorOverlay(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                  const simulation::crustalSurface::CrustalSurfaceState* crustalSurface,
                                                  core::WorkQueue* workQueue) {
    const std::size_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || crustalSurface == nullptr ||
        crustalSurface->subductedSlabNegativeBuoyancyKilogramsPerSquareMeter.size() != cellCount ||
        crustalSurface->subductedSlabPullDirectionEast.size() != cellCount ||
        crustalSurface->subductedSlabPullDirectionNorth.size() != cellCount) {
        return {};
    }

    const std::size_t chunkCount = (cellCount + vectorOverlayCellChunkSize - 1U) / vectorOverlayCellChunkSize;
    std::vector<double> chunkMaximumBuoyancies(chunkCount, 0.0);
    dispatchVectorOverlayChunks(workQueue, chunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * vectorOverlayCellChunkSize;
        const std::size_t endCell = std::min(beginCell + vectorOverlayCellChunkSize, cellCount);
        double localMaximum = 0.0;
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const float rawBuoyancy = crustalSurface->subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cellIndex];
            const float rawEast = crustalSurface->subductedSlabPullDirectionEast[cellIndex];
            const float rawNorth = crustalSurface->subductedSlabPullDirectionNorth[cellIndex];
            if (!std::isfinite(rawBuoyancy) || !std::isfinite(rawEast) || !std::isfinite(rawNorth) ||
                !(rawBuoyancy > 0.0f)) {
                continue;
            }
            if (std::hypot(static_cast<double>(rawEast), static_cast<double>(rawNorth)) > 1.0e-6) {
                localMaximum = std::max(localMaximum, static_cast<double>(rawBuoyancy));
            }
        }
        chunkMaximumBuoyancies[chunkIndex] = localMaximum;
    });

    double maximumBuoyancy = 0.0;
    for (const double chunkMaximum : chunkMaximumBuoyancies) {
        maximumBuoyancy = std::max(maximumBuoyancy, chunkMaximum);
    }

    std::vector<glm::vec4> arrows(cellCount, glm::vec4{0.0f});
    if (!(maximumBuoyancy > 1.0e-12)) {
        return arrows;
    }

    const double inverseMaximumBuoyancy = 1.0 / maximumBuoyancy;
    dispatchVectorOverlayChunks(workQueue, chunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * vectorOverlayCellChunkSize;
        const std::size_t endCell = std::min(beginCell + vectorOverlayCellChunkSize, cellCount);
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const float rawBuoyancy = crustalSurface->subductedSlabNegativeBuoyancyKilogramsPerSquareMeter[cellIndex];
            const float rawEast = crustalSurface->subductedSlabPullDirectionEast[cellIndex];
            const float rawNorth = crustalSurface->subductedSlabPullDirectionNorth[cellIndex];
            if (!std::isfinite(rawBuoyancy) || !std::isfinite(rawEast) || !std::isfinite(rawNorth) ||
                !(rawBuoyancy > 0.0f)) {
                continue;
            }
            const double pullEast = static_cast<double>(rawEast);
            const double pullNorth = static_cast<double>(rawNorth);
            if (!(std::hypot(pullEast, pullNorth) > 1.0e-6)) {
                continue;
            }
            const double strength =
                std::pow(std::clamp(static_cast<double>(rawBuoyancy) * inverseMaximumBuoyancy, 0.0, 1.0), 0.50);
            arrows[cellIndex] = encodeWorldTangentArrow(surfaceGrid, cellIndex, pullEast, pullNorth, strength);
        }
    });
    return arrows;
}

std::vector<glm::vec4> buildRidgePushVectorOverlay(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double meanSurfaceRadiusMeters,
    const simulation::crustalSurface::CrustalSurfaceState* crustalSurface, core::WorkQueue* workQueue) {
    const std::size_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || !(meanSurfaceRadiusMeters > 0.0) || crustalSurface == nullptr ||
        crustalSurface->thermalLithosphereThicknessMeters.size() != cellCount) {
        return {};
    }

    const std::size_t chunkCount = (cellCount + vectorOverlayCellChunkSize - 1U) / vectorOverlayCellChunkSize;
    std::vector<double> squaredThicknessSquareMeters(cellCount, 0.0);
    std::vector<double> chunkMaximumThicknesses(chunkCount, 0.0);
    dispatchVectorOverlayChunks(workQueue, chunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * vectorOverlayCellChunkSize;
        const std::size_t endCell = std::min(beginCell + vectorOverlayCellChunkSize, cellCount);
        double localMaximum = 0.0;
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const float rawThickness = crustalSurface->thermalLithosphereThicknessMeters[cellIndex];
            const double thicknessMeters =
                std::isfinite(rawThickness) ? std::max(0.0, static_cast<double>(rawThickness)) : 0.0;
            squaredThicknessSquareMeters[cellIndex] = thicknessMeters * thicknessMeters;
            localMaximum = std::max(localMaximum, thicknessMeters);
        }
        chunkMaximumThicknesses[chunkIndex] = localMaximum;
    });

    double maximumThicknessMeters = 0.0;
    for (const double chunkMaximum : chunkMaximumThicknesses) {
        maximumThicknessMeters = std::max(maximumThicknessMeters, chunkMaximum);
    }

    std::vector<glm::vec4> arrows(cellCount, glm::vec4{0.0f});
    if (!(maximumThicknessMeters > 1.0e-6)) {
        return arrows;
    }

    const bool hasDirectNeighborTable = surfaceGrid.cellNeighborIndices.size() == cellCount;
    std::vector<double> eastGradients(cellCount, 0.0);
    std::vector<double> northGradients(cellCount, 0.0);
    std::vector<double> chunkMaximumGradients(chunkCount, 0.0);
    dispatchVectorOverlayChunks(workQueue, chunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * vectorOverlayCellChunkSize;
        const std::size_t endCell = std::min(beginCell + vectorOverlayCellChunkSize, cellCount);
        double localMaximum = 0.0;
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const LocalTangentGradient gradient = evaluateVoronoiScalarTangentGradient(
                surfaceGrid, meanSurfaceRadiusMeters, cellIndex, squaredThicknessSquareMeters, hasDirectNeighborTable);
            if (!gradient.valid) {
                continue;
            }
            eastGradients[cellIndex] = gradient.eastGradient;
            northGradients[cellIndex] = gradient.northGradient;
            localMaximum = std::max(localMaximum, std::hypot(gradient.eastGradient, gradient.northGradient));
        }
        chunkMaximumGradients[chunkIndex] = localMaximum;
    });

    double maximumGradientMagnitude = 0.0;
    for (const double chunkMaximum : chunkMaximumGradients) {
        maximumGradientMagnitude = std::max(maximumGradientMagnitude, chunkMaximum);
    }
    if (!(maximumGradientMagnitude > 1.0e-12)) {
        return arrows;
    }

    const double minimumVisibleGradient = maximumGradientMagnitude * 1.0e-6;
    const double inverseMaximumGradient = 1.0 / maximumGradientMagnitude;
    dispatchVectorOverlayChunks(workQueue, chunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * vectorOverlayCellChunkSize;
        const std::size_t endCell = std::min(beginCell + vectorOverlayCellChunkSize, cellCount);
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double eastComponent = eastGradients[cellIndex];
            const double northComponent = northGradients[cellIndex];
            const double magnitude = std::hypot(eastComponent, northComponent);
            if (!(magnitude > minimumVisibleGradient)) {
                continue;
            }
            const double strength = std::pow(std::clamp(magnitude * inverseMaximumGradient, 0.0, 1.0), 0.50);
            arrows[cellIndex] =
                encodeWorldTangentArrow(surfaceGrid, cellIndex, eastComponent, northComponent, strength);
        }
    });
    return arrows;
}

std::vector<glm::vec4> buildMantleVelocityVectorOverlay(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const world::voronoiSphere::VoronoiSphereGrid& mantleGrid,
    const simulation::sphericalMultigrid::MantleToSurfaceGridMapping* mantleMapping,
    const simulation::crustalTectonics::TectonicSurfaceState* tectonicSurface, core::WorkQueue* workQueue) {
    if (!hasValidMantleHorizontalVelocityField(surfaceGrid, mantleGrid, mantleMapping, tectonicSurface)) {
        return {};
    }
    if (!usesBarycentricMantleVelocityMapping(surfaceGrid, mantleGrid, mantleMapping)) {
        return buildHorizontalVelocityVectorOverlay(
            surfaceGrid, tectonicSurface->mantleHorizontalVelocityEastMetersPerSecond,
            tectonicSurface->mantleHorizontalVelocityNorthMetersPerSecond, workQueue);
    }

    const std::size_t surfaceCellCount = surfaceGrid.totalCellCount;
    const std::vector<glm::dvec3> mantleVelocityVectors =
        reconstructMantleColumnVelocityVectors3D(mantleGrid, *tectonicSurface);
    std::vector<float> surfaceEastMetersPerSecond(surfaceCellCount, 0.0f);
    std::vector<float> surfaceNorthMetersPerSecond(surfaceCellCount, 0.0f);
    const std::size_t chunkCount = (surfaceCellCount + vectorOverlayCellChunkSize - 1U) / vectorOverlayCellChunkSize;
    dispatchVectorOverlayChunks(workQueue, chunkCount, [&](std::size_t chunkIndex) noexcept {
        const std::size_t beginCell = chunkIndex * vectorOverlayCellChunkSize;
        const std::size_t endCell = std::min(beginCell + vectorOverlayCellChunkSize, surfaceCellCount);
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const auto [eastVelocity, northVelocity] = evaluateMappedMantleVelocityEastNorthAtSurfaceCell(
                surfaceGrid, mantleVelocityVectors, *mantleMapping, cellIndex);
            surfaceEastMetersPerSecond[cellIndex] = eastVelocity;
            surfaceNorthMetersPerSecond[cellIndex] = northVelocity;
        }
    });
    return buildHorizontalVelocityVectorOverlay(surfaceGrid, surfaceEastMetersPerSecond, surfaceNorthMetersPerSecond,
                                                workQueue);
}

} // namespace derivean::engine::surfaceExplorer
