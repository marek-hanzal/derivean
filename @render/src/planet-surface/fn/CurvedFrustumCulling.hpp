#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/gtc/matrix_access.hpp>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Projects a chart-space (east, elevation, south) point onto the curved planetary sphere matching CdlodTerrainCommon.
[[nodiscard]] inline glm::vec3 projectChartPointToCurvedMeters(glm::dvec3 chartPointMeters,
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

// Extracts Gribb-Hartmann frustum planes for [0, 1] clip-space depth (reversed-Z camera and orthographic shadow
// cascades).
[[nodiscard]] inline std::size_t extractClipFrustumPlanes(const glm::mat4& viewProjection, bool includeLowerDepthPlane,
                                                          std::array<glm::vec4, 6U>& planesOut) noexcept {
    const glm::vec4 rowZero = glm::row(viewProjection, 0);
    const glm::vec4 rowOne = glm::row(viewProjection, 1);
    const glm::vec4 rowTwo = glm::row(viewProjection, 2);
    const glm::vec4 rowThree = glm::row(viewProjection, 3);
    planesOut[0U] = rowThree + rowZero;
    planesOut[1U] = rowThree - rowZero;
    planesOut[2U] = rowThree + rowOne;
    planesOut[3U] = rowThree - rowOne;
    planesOut[4U] = rowThree - rowTwo;
    if (includeLowerDepthPlane) {
        planesOut[5U] = rowTwo;
        return 6U;
    }
    return 5U;
}

[[nodiscard]] inline bool isCurvedBoxVisibleInFrustum(glm::vec3 minimumCurvedMeters, glm::vec3 maximumCurvedMeters,
                                                      glm::vec3 eyeMeters, const std::array<glm::vec4, 6U>& planes,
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
