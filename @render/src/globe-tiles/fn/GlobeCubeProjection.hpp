#pragma once

#include "globe-tiles/constant/GlobeTileSettings.hpp"
#include "globe-tiles/schema/GlobeTileKey.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::render::world {

// Equiangular cubed-sphere forward/inverse projection shared identically with GlobeTileAtlas.slang
// (Putman & Lin 2007, Section 3.1, docs/credits.md).
// Face ordering: 0:+X, 1:-X, 2:+Y, 3:-Y, 4:+Z, 5:-Z.
struct GlobeCubeFaceCoordinate {
    std::uint8_t cubeFaceIndex = 0U;
    double faceCoordinateU = 0.5;
    double faceCoordinateV = 0.5;
};

struct GlobeTileBoundingCap {
    glm::dvec3 centerDirection{1.0, 0.0, 0.0};
    double angularRadiusRadians = 0.0;
};

[[nodiscard]] inline GlobeCubeFaceCoordinate projectUnitDirectionToGlobeCubeFace(
    const glm::dvec3& unitDirection) noexcept {
    const double absoluteX = std::abs(unitDirection.x);
    const double absoluteY = std::abs(unitDirection.y);
    const double absoluteZ = std::abs(unitDirection.z);

    std::uint8_t cubeFaceIndex = 0U;
    double ratioU = 0.0;
    double ratioV = 0.0;
    if (absoluteX >= absoluteY && absoluteX >= absoluteZ) {
        cubeFaceIndex = unitDirection.x >= 0.0 ? 0U : 1U;
        const double denominator = std::max(absoluteX, 1.0e-30);
        ratioU = unitDirection.y / denominator;
        ratioV = unitDirection.z / denominator;
    } else if (absoluteY >= absoluteX && absoluteY >= absoluteZ) {
        cubeFaceIndex = unitDirection.y >= 0.0 ? 2U : 3U;
        const double denominator = std::max(absoluteY, 1.0e-30);
        ratioU = unitDirection.z / denominator;
        ratioV = unitDirection.x / denominator;
    } else {
        cubeFaceIndex = unitDirection.z >= 0.0 ? 4U : 5U;
        const double denominator = std::max(absoluteZ, 1.0e-30);
        ratioU = unitDirection.x / denominator;
        ratioV = unitDirection.y / denominator;
    }

    constexpr double twoOverPi = 2.0 / std::numbers::pi;
    return GlobeCubeFaceCoordinate{
        .cubeFaceIndex = cubeFaceIndex,
        .faceCoordinateU = std::clamp(twoOverPi * std::atan(ratioU) + 0.5, 0.0, 1.0),
        .faceCoordinateV = std::clamp(twoOverPi * std::atan(ratioV) + 0.5, 0.0, 1.0),
    };
}

// Smoothly extends past [0, 1]^2 so 1-texel border samples step continuously across cube-face boundaries.
[[nodiscard]] inline glm::dvec3 globeCubeFaceCoordinateToUnitDirection(std::uint8_t cubeFaceIndex,
                                                                       double faceCoordinateU,
                                                                       double faceCoordinateV) noexcept {
    constexpr double halfPi = 0.5 * std::numbers::pi;
    const double tangentU = std::tan((faceCoordinateU - 0.5) * halfPi);
    const double tangentV = std::tan((faceCoordinateV - 0.5) * halfPi);

    glm::dvec3 rawDirection{0.0};
    switch (cubeFaceIndex) {
    case 0U: // +X
        rawDirection = {1.0, tangentU, tangentV};
        break;
    case 1U: // -X
        rawDirection = {-1.0, tangentU, tangentV};
        break;
    case 2U: // +Y
        rawDirection = {tangentV, 1.0, tangentU};
        break;
    case 3U: // -Y
        rawDirection = {tangentV, -1.0, tangentU};
        break;
    case 4U: // +Z
        rawDirection = {tangentU, tangentV, 1.0};
        break;
    default: // -Z
        rawDirection = {tangentU, tangentV, -1.0};
        break;
    }
    return glm::normalize(rawDirection);
}

[[nodiscard]] inline double computeGlobeTileTexelSpacingMeters(std::uint8_t levelOfDetail,
                                                               double meanSurfaceRadiusMeters) noexcept {
    const double tilesPerFaceSide =
        static_cast<double>(1U << std::min<std::uint32_t>(levelOfDetail, globeTileMaximumLevelOfDetail));
    const double angularSpanRadians =
        (0.5 * std::numbers::pi) / (tilesPerFaceSide * static_cast<double>(globeTileInnerTexelsPerSide));
    return std::max(meanSurfaceRadiusMeters, 1.0) * angularSpanRadians;
}

[[nodiscard]] inline glm::dvec3 computeGlobeTileTexelUnitDirection(const GlobeTileKey& key, std::uint32_t texelColumn,
                                                                   std::uint32_t texelRow) noexcept {
    const double inverseTilesPerFaceSide =
        1.0 / static_cast<double>(1U << std::min<std::uint32_t>(key.levelOfDetail, globeTileMaximumLevelOfDetail));
    const double localCoordinateU =
        (static_cast<double>(texelColumn) - 0.5) / static_cast<double>(globeTileInnerTexelsPerSide);
    const double localCoordinateV =
        (static_cast<double>(texelRow) - 0.5) / static_cast<double>(globeTileInnerTexelsPerSide);
    const double faceCoordinateU = (static_cast<double>(key.tileColumn) + localCoordinateU) * inverseTilesPerFaceSide;
    const double faceCoordinateV = (static_cast<double>(key.tileRow) + localCoordinateV) * inverseTilesPerFaceSide;
    return globeCubeFaceCoordinateToUnitDirection(key.cubeFaceIndex, faceCoordinateU, faceCoordinateV);
}

[[nodiscard]] inline GlobeTileBoundingCap computeGlobeTileBoundingCap(const GlobeTileKey& key) noexcept {
    const double inverseTilesPerFaceSide =
        1.0 / static_cast<double>(1U << std::min<std::uint32_t>(key.levelOfDetail, globeTileMaximumLevelOfDetail));
    const double minimumFaceU = static_cast<double>(key.tileColumn) * inverseTilesPerFaceSide;
    const double maximumFaceU = static_cast<double>(key.tileColumn + 1U) * inverseTilesPerFaceSide;
    const double minimumFaceV = static_cast<double>(key.tileRow) * inverseTilesPerFaceSide;
    const double maximumFaceV = static_cast<double>(key.tileRow + 1U) * inverseTilesPerFaceSide;
    const glm::dvec3 centerDirection = globeCubeFaceCoordinateToUnitDirection(
        key.cubeFaceIndex, 0.5 * (minimumFaceU + maximumFaceU), 0.5 * (minimumFaceV + maximumFaceV));
    const std::array<glm::dvec3, 4U> corners{{
        globeCubeFaceCoordinateToUnitDirection(key.cubeFaceIndex, minimumFaceU, minimumFaceV),
        globeCubeFaceCoordinateToUnitDirection(key.cubeFaceIndex, maximumFaceU, minimumFaceV),
        globeCubeFaceCoordinateToUnitDirection(key.cubeFaceIndex, minimumFaceU, maximumFaceV),
        globeCubeFaceCoordinateToUnitDirection(key.cubeFaceIndex, maximumFaceU, maximumFaceV),
    }};
    double maximumAngleRadians = 0.0;
    for (const glm::dvec3& corner : corners) {
        const double cosineAngle = std::clamp(glm::dot(centerDirection, corner), -1.0, 1.0);
        maximumAngleRadians = std::max(maximumAngleRadians, std::acos(cosineAngle));
    }
    // 6% conservative cap margin covers equiangular edge curvature across coarse cube faces.
    const double conservativeRadius = std::min(maximumAngleRadians * 1.06, 0.5 * std::numbers::pi);
    return GlobeTileBoundingCap{
        .centerDirection = centerDirection,
        .angularRadiusRadians = conservativeRadius,
    };
}

} // namespace derivean::render::world
