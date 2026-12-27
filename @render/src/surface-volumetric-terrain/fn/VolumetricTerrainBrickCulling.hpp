#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/gtc/matrix_access.hpp>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <limits>

namespace derivean::render::world {

// Projects a chart-space (east, elevation, south) point onto the curved planetary sphere matching
// VolumetricTerrain.vert.
[[nodiscard]] inline glm::vec3 projectVolumetricChartPointToCurvedMeters(glm::dvec3 chartPointMeters,
                                                                         double planetRadiusMeters) noexcept {
    const double safeRadius = std::max(planetRadiusMeters, 1.0);
    const double scaledEast = chartPointMeters.x / safeRadius;
    const double scaledSouth = chartPointMeters.z / safeRadius;
    const double squaredOffset = scaledEast * scaledEast + scaledSouth * scaledSouth;
    const double lengthFactor = std::sqrt(1.0 + squaredOffset);
    const double inverseLength = 1.0 / lengthFactor;
    const glm::dvec3 outward{scaledEast * inverseLength, inverseLength, scaledSouth * inverseLength};
    const glm::dvec3 surfacePoint{
        chartPointMeters.x * inverseLength,
        -safeRadius * squaredOffset * inverseLength / (1.0 + lengthFactor),
        chartPointMeters.z * inverseLength,
    };
    return glm::vec3(surfacePoint + outward * chartPointMeters.y);
}

// Computes the conservative axis-aligned bounding box of a curved 16^3 volumetric brick in chart-curved meter
// coordinates.
inline void computeVolumetricBrickCurvedBounds(const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey& key,
                                               float minimumElevationMeters, float maximumElevationMeters,
                                               double planetRadiusMeters, glm::vec3& minimumCurvedMetersOut,
                                               glm::vec3& maximumCurvedMetersOut) noexcept {
    const double minimumEast = static_cast<double>(key.originEastMeters);
    const double maximumEast = minimumEast + static_cast<double>(key.brickEdgeMeters);
    const double minimumSouth = static_cast<double>(key.originSouthMeters);
    const double maximumSouth = minimumSouth + static_cast<double>(key.brickEdgeMeters);
    const double voxelSpacingMeters =
        static_cast<double>(key.brickEdgeMeters) /
        static_cast<double>(engine::surfaceVolumetricTerrain::volumetricBrickCellsPerSide);
    const double verticalPaddingMeters = std::max(0.25, 0.08 * static_cast<double>(key.brickEdgeMeters));
    const double horizontalPaddingMeters =
        key.coarseEdgesMask != 0U ? std::max(0.25, 2.75 * voxelSpacingMeters) : verticalPaddingMeters;
    const double lowerElevation = static_cast<double>(minimumElevationMeters) - verticalPaddingMeters;
    const double upperElevation = static_cast<double>(maximumElevationMeters) + verticalPaddingMeters;

    glm::vec3 minimumBounds{std::numeric_limits<float>::infinity()};
    glm::vec3 maximumBounds{-std::numeric_limits<float>::infinity()};
    const std::array<double, 2U> eastCoordinates{minimumEast - horizontalPaddingMeters,
                                                 maximumEast + horizontalPaddingMeters};
    const std::array<double, 2U> elevationCoordinates{lowerElevation, upperElevation};
    const std::array<double, 2U> southCoordinates{minimumSouth - horizontalPaddingMeters,
                                                  maximumSouth + horizontalPaddingMeters};
    for (const double east : eastCoordinates) {
        for (const double elevation : elevationCoordinates) {
            for (const double south : southCoordinates) {
                const glm::vec3 projected =
                    projectVolumetricChartPointToCurvedMeters({east, elevation, south}, planetRadiusMeters);
                minimumBounds = glm::min(minimumBounds, projected);
                maximumBounds = glm::max(maximumBounds, projected);
            }
        }
    }
    // Include the center crown point so large curved bricks do not under-bound spherical convexity at the top center.
    const glm::vec3 topCenter = projectVolumetricChartPointToCurvedMeters(
        {0.5 * (minimumEast + maximumEast), upperElevation, 0.5 * (minimumSouth + maximumSouth)}, planetRadiusMeters);
    minimumCurvedMetersOut = glm::min(minimumBounds, topCenter);
    maximumCurvedMetersOut = glm::max(maximumBounds, topCenter);
}

// Extracts Gribb-Hartmann frustum planes for [0, 1] clip-space depth (valid for both reversed-Z camera and shadow
// cascades). Omit the lower depth plane (z >= 0) for orthographic shadow cascades so shadow casters behind the near
// plane stay active.
[[nodiscard]] inline std::size_t extractVolumetricClipFrustumPlanes(const glm::mat4& viewProjection,
                                                                    bool includeLowerDepthPlane,
                                                                    std::array<glm::vec4, 6U>& planesOut) noexcept {
    const glm::vec4 rowZero = glm::row(viewProjection, 0);
    const glm::vec4 rowOne = glm::row(viewProjection, 1);
    const glm::vec4 rowTwo = glm::row(viewProjection, 2);
    const glm::vec4 rowThree = glm::row(viewProjection, 3);
    planesOut[0U] = rowThree + rowZero; // Left:   x + w >= 0
    planesOut[1U] = rowThree - rowZero; // Right:  w - x >= 0
    planesOut[2U] = rowThree + rowOne;  // Bottom: y + w >= 0
    planesOut[3U] = rowThree - rowOne;  // Top:    w - y >= 0
    planesOut[4U] = rowThree - rowTwo;  // Upper depth: w - z >= 0 (near for reversed-Z, far for shadow cascade)
    if (includeLowerDepthPlane) {
        planesOut[5U] = rowTwo; // Lower depth: z >= 0 (far for reversed-Z)
        return 6U;
    }
    return 5U;
}

[[nodiscard]] inline bool isVolumetricCurvedBoxVisibleInFrustum(glm::vec3 minimumCurvedMeters,
                                                                glm::vec3 maximumCurvedMeters, glm::vec3 eyeMeters,
                                                                const std::array<glm::vec4, 6U>& planes,
                                                                std::size_t planeCount) noexcept {
    const glm::vec3 relativeMinimum = minimumCurvedMeters - eyeMeters;
    const glm::vec3 relativeMaximum = maximumCurvedMeters - eyeMeters;
    for (std::size_t planeIndex = 0U; planeIndex < planeCount; ++planeIndex) {
        const glm::vec4& plane = planes[planeIndex];
        const glm::vec3 positiveVertex{
            plane.x >= 0.0f ? relativeMaximum.x : relativeMinimum.x,
            plane.y >= 0.0f ? relativeMaximum.y : relativeMinimum.y,
            plane.z >= 0.0f ? relativeMaximum.z : relativeMinimum.z,
        };
        if (plane.x * positiveVertex.x + plane.y * positiveVertex.y + plane.z * positiveVertex.z + plane.w < 0.0f) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::render::world
