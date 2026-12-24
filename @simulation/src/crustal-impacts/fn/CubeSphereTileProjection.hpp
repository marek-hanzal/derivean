#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::crustalImpacts {

struct CubeSphereTileCoordinate {
    std::uint8_t faceIndex = 0U;
    std::uint32_t tileX = 0U;
    std::uint32_t tileY = 0U;
    double localFractionX = 0.0;
    double localFractionY = 0.0;
};

struct CubeSphereTileKey {
    std::uint8_t faceIndex = 0U;
    std::uint32_t tileX = 0U;
    std::uint32_t tileY = 0U;

    bool operator==(const CubeSphereTileKey&) const = default;
};

// Maps an equal-angle cube-sphere coordinate (u, v) on cube face [0..5] to a unit 3D direction.
// Smoothly extends past |u|, |v| = 1 so neighbor tile centers step continuously across cube face edges.
[[nodiscard]] inline core::Vector3Double cubeSphereCoordinateToUnitDirection(std::uint8_t faceIndex, double coordinateU,
                                                                             double coordinateV) noexcept {
    constexpr double quarterPi = 0.25 * std::numbers::pi;
    const double tangentA = std::tan(quarterPi * coordinateU);
    const double tangentB = std::tan(quarterPi * coordinateV);

    double rawX = 0.0;
    double rawY = 0.0;
    double rawZ = 0.0;
    switch (faceIndex) {
    case 0U: // +X
        rawX = 1.0;
        rawY = tangentA;
        rawZ = tangentB;
        break;
    case 1U: // -X
        rawX = -1.0;
        rawY = tangentA;
        rawZ = tangentB;
        break;
    case 2U: // +Y
        rawX = tangentB;
        rawY = 1.0;
        rawZ = tangentA;
        break;
    case 3U: // -Y
        rawX = tangentB;
        rawY = -1.0;
        rawZ = tangentA;
        break;
    case 4U: // +Z
        rawX = tangentA;
        rawY = tangentB;
        rawZ = 1.0;
        break;
    default: // -Z
        rawX = tangentA;
        rawY = tangentB;
        rawZ = -1.0;
        break;
    }

    const double inverseLength = 1.0 / std::sqrt(rawX * rawX + rawY * rawY + rawZ * rawZ);
    return {rawX * inverseLength, rawY * inverseLength, rawZ * inverseLength};
}

struct CubeSphereFaceCoordinate {
    std::uint8_t faceIndex = 0U;
    double coordinateU = 0.0;
    double coordinateV = 0.0;
};

// Projects any unit 3D direction onto its equal-angle cube-sphere face coordinate (u, v) in [-1, 1]^2 (called once
// across all mesoscale bands).
[[nodiscard]] inline CubeSphereFaceCoordinate projectUnitDirectionToCubeSphereFace(
    const core::Vector3Double& unitDirection) noexcept {
    const double absoluteX = std::abs(unitDirection.coordinateX);
    const double absoluteY = std::abs(unitDirection.coordinateY);
    const double absoluteZ = std::abs(unitDirection.coordinateZ);

    std::uint8_t faceIndex = 0U;
    double ratioA = 0.0;
    double ratioB = 0.0;
    if (absoluteX >= absoluteY && absoluteX >= absoluteZ) {
        faceIndex = unitDirection.coordinateX >= 0.0 ? 0U : 1U;
        const double denominator = std::max(absoluteX, 1.0e-30);
        ratioA = unitDirection.coordinateY / denominator;
        ratioB = unitDirection.coordinateZ / denominator;
    } else if (absoluteY >= absoluteX && absoluteY >= absoluteZ) {
        faceIndex = unitDirection.coordinateY >= 0.0 ? 2U : 3U;
        const double denominator = std::max(absoluteY, 1.0e-30);
        ratioA = unitDirection.coordinateZ / denominator;
        ratioB = unitDirection.coordinateX / denominator;
    } else {
        faceIndex = unitDirection.coordinateZ >= 0.0 ? 4U : 5U;
        const double denominator = std::max(absoluteZ, 1.0e-30);
        ratioA = unitDirection.coordinateX / denominator;
        ratioB = unitDirection.coordinateY / denominator;
    }

    constexpr double fourOverPi = 4.0 / std::numbers::pi;
    return CubeSphereFaceCoordinate{
        .faceIndex = faceIndex,
        .coordinateU = std::clamp(fourOverPi * std::atan(ratioA), -1.0, 1.0),
        .coordinateV = std::clamp(fourOverPi * std::atan(ratioB), -1.0, 1.0),
    };
}

[[nodiscard]] inline CubeSphereTileCoordinate quantizeCubeSphereFaceCoordinate(
    const CubeSphereFaceCoordinate& faceCoordinate, std::uint32_t gridResolution) noexcept {
    const double resolutionDouble = static_cast<double>(gridResolution);
    const double scaledU =
        std::clamp(0.5 * (faceCoordinate.coordinateU + 1.0) * resolutionDouble, 0.0, resolutionDouble);
    const double scaledV =
        std::clamp(0.5 * (faceCoordinate.coordinateV + 1.0) * resolutionDouble, 0.0, resolutionDouble);

    const std::uint32_t maxIndex = gridResolution > 0U ? (gridResolution - 1U) : 0U;
    const std::uint32_t tileX = std::min(static_cast<std::uint32_t>(scaledU), maxIndex);
    const std::uint32_t tileY = std::min(static_cast<std::uint32_t>(scaledV), maxIndex);

    return CubeSphereTileCoordinate{
        .faceIndex = faceCoordinate.faceIndex,
        .tileX = tileX,
        .tileY = tileY,
        .localFractionX = std::clamp(scaledU - static_cast<double>(tileX), 0.0, 1.0),
        .localFractionY = std::clamp(scaledV - static_cast<double>(tileY), 0.0, 1.0),
    };
}

// Projects any unit 3D direction onto its exact equal-angle cube-sphere tile coordinate.
[[nodiscard]] inline CubeSphereTileCoordinate projectUnitDirectionToCubeSphereTile(
    const core::Vector3Double& unitDirection, std::uint32_t gridResolution) noexcept {
    return quantizeCubeSphereFaceCoordinate(projectUnitDirectionToCubeSphereFace(unitDirection), gridResolution);
}

// Collects the full deduplicated 3x3 cross-face tile neighborhood surrounding coordinate on any cube face.
[[nodiscard]] inline std::uint32_t collectCubeSphereThreeByThreeTiles(
    const CubeSphereTileCoordinate& coordinate, std::uint32_t gridResolution,
    std::array<CubeSphereTileKey, 9U>& tilesOut) noexcept {
    if (gridResolution == 0U) {
        return 0U;
    }
    std::uint32_t uniqueCount = 0U;
    const double inverseResolution = 1.0 / static_cast<double>(gridResolution);
    for (std::int32_t deltaY = -1; deltaY <= 1; ++deltaY) {
        for (std::int32_t deltaX = -1; deltaX <= 1; ++deltaX) {
            const std::int32_t candidateX = static_cast<std::int32_t>(coordinate.tileX) + deltaX;
            const std::int32_t candidateY = static_cast<std::int32_t>(coordinate.tileY) + deltaY;
            CubeSphereTileKey key{};
            if (candidateX >= 0 && candidateX < static_cast<std::int32_t>(gridResolution) && candidateY >= 0 &&
                candidateY < static_cast<std::int32_t>(gridResolution)) {
                key = {coordinate.faceIndex, static_cast<std::uint32_t>(candidateX),
                       static_cast<std::uint32_t>(candidateY)};
            } else {
                const double centerU = -1.0 + 2.0 * (static_cast<double>(candidateX) + 0.5) * inverseResolution;
                const double centerV = -1.0 + 2.0 * (static_cast<double>(candidateY) + 0.5) * inverseResolution;
                const core::Vector3Double neighborDirection =
                    cubeSphereCoordinateToUnitDirection(coordinate.faceIndex, centerU, centerV);
                const auto projected = projectUnitDirectionToCubeSphereTile(neighborDirection, gridResolution);
                key = {projected.faceIndex, projected.tileX, projected.tileY};
            }
            bool duplicate = false;
            for (std::uint32_t existingIndex = 0U; existingIndex < uniqueCount; ++existingIndex) {
                if (tilesOut[existingIndex] == key) {
                    duplicate = true;
                    break;
                }
            }
            if (!duplicate && uniqueCount < tilesOut.size()) {
                tilesOut[uniqueCount++] = key;
            }
        }
    }
    return uniqueCount;
}

// Collects all neighbor cube-sphere tiles that can contain a crater whose ejecta disk touches the query point.
// Uses an exact 2x2 same-face stencil on interior tiles without drift and a 3x3 stencil on face edges or drifted crust.
[[nodiscard]] inline std::uint32_t collectCubeSphereNeighborTiles(const CubeSphereTileCoordinate& coordinate,
                                                                  std::uint32_t gridResolution,
                                                                  std::array<CubeSphereTileKey, 9U>& tilesOut,
                                                                  bool forceThreeByThree = false) noexcept {
    if (gridResolution == 0U) {
        return 0U;
    }
    const bool isInteriorTile = coordinate.tileX > 0U && (coordinate.tileX + 1U) < gridResolution &&
                                coordinate.tileY > 0U && (coordinate.tileY + 1U) < gridResolution;
    if (!forceThreeByThree && isInteriorTile) {
        const std::int32_t stepX = coordinate.localFractionX < 0.5 ? -1 : 1;
        const std::int32_t stepY = coordinate.localFractionY < 0.5 ? -1 : 1;
        const std::uint32_t neighborX = static_cast<std::uint32_t>(static_cast<std::int32_t>(coordinate.tileX) + stepX);
        const std::uint32_t neighborY = static_cast<std::uint32_t>(static_cast<std::int32_t>(coordinate.tileY) + stepY);
        tilesOut[0] = {coordinate.faceIndex, coordinate.tileX, coordinate.tileY};
        tilesOut[1] = {coordinate.faceIndex, neighborX, coordinate.tileY};
        tilesOut[2] = {coordinate.faceIndex, coordinate.tileX, neighborY};
        tilesOut[3] = {coordinate.faceIndex, neighborX, neighborY};
        return 4U;
    }
    return collectCubeSphereThreeByThreeTiles(coordinate, gridResolution, tilesOut);
}

// Exact O(1) membership test matching collectCubeSphereNeighborTiles on interior tiles, falling back to 3x3 on edges.
[[nodiscard]] inline bool isTileInCubeSphereNeighborStencil(const CubeSphereTileCoordinate& coordinate,
                                                            std::uint32_t gridResolution,
                                                            const CubeSphereTileKey& candidateTile,
                                                            bool forceThreeByThree = false) noexcept {
    if (gridResolution == 0U) {
        return false;
    }
    const bool isInteriorTile = coordinate.tileX > 0U && (coordinate.tileX + 1U) < gridResolution &&
                                coordinate.tileY > 0U && (coordinate.tileY + 1U) < gridResolution;
    if (isInteriorTile) {
        if (candidateTile.faceIndex != coordinate.faceIndex) {
            return false;
        }
        if (forceThreeByThree) {
            return (candidateTile.tileX + 1U >= coordinate.tileX && coordinate.tileX + 1U >= candidateTile.tileX) &&
                   (candidateTile.tileY + 1U >= coordinate.tileY && coordinate.tileY + 1U >= candidateTile.tileY);
        }
        const std::int32_t stepX = coordinate.localFractionX < 0.5 ? -1 : 1;
        const std::int32_t stepY = coordinate.localFractionY < 0.5 ? -1 : 1;
        const std::uint32_t neighborX = static_cast<std::uint32_t>(static_cast<std::int32_t>(coordinate.tileX) + stepX);
        const std::uint32_t neighborY = static_cast<std::uint32_t>(static_cast<std::int32_t>(coordinate.tileY) + stepY);
        return (candidateTile.tileX == coordinate.tileX || candidateTile.tileX == neighborX) &&
               (candidateTile.tileY == coordinate.tileY || candidateTile.tileY == neighborY);
    }
    std::array<CubeSphereTileKey, 9U> edgeNeighbors{};
    const std::uint32_t count = collectCubeSphereThreeByThreeTiles(coordinate, gridResolution, edgeNeighbors);
    for (std::uint32_t index = 0U; index < count; ++index) {
        if (edgeNeighbors[index] == candidateTile) {
            return true;
        }
    }
    return false;
}

} // namespace derivean::simulation::crustalImpacts
