#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalCubeProjection.hpp"
#include "regional-landscape/fn/RegionalTileBlendSet.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::regionalLandscape {

// Earth-anchored ~16 m mesoscale cubed-sphere tiling: 40x40 mesoscale tiles per 78.2 km regional tile -> 5,120
// tiles/face (~1,955 m core, 120 core cells -> 16.29 m spacing, 16-cell apron -> 152x152 grid, 8-cell C^2 seam band).
inline constexpr std::uint32_t mesoscaleSubdivisionsPerRegionalTile = 40U;
inline constexpr std::uint32_t mesoscaleTileCoreCells = 120U;
inline constexpr std::uint32_t mesoscaleTileApronCells = 16U;
inline constexpr std::uint32_t mesoscaleTileGridSide = mesoscaleTileCoreCells + 2U * mesoscaleTileApronCells;
inline constexpr std::uint32_t mesoscaleTileNodeCount = mesoscaleTileGridSide * mesoscaleTileGridSide;
inline constexpr std::uint32_t mesoscaleTileSeamBlendHalfCells = 8U;
inline constexpr double mesoscaleTileSeamBlendHalfFraction =
    static_cast<double>(mesoscaleTileSeamBlendHalfCells) / static_cast<double>(mesoscaleTileCoreCells);
inline constexpr std::uint32_t mesoscaleTileOuterRelaxationCells = 4U;

// Nyquist filter-width handoff: preserves exact 1.0 mesoscale stratified parity across near-field surface, collision,
// and <= 32 m 3D chunks (2 * 16 m grid Nyquist), attenuates smoothly through 64 m (0.50), and reaches exact 0.0 at
// >= 96 m so coarse >= 96 m chunks and orbital globe tiles incur zero mesoscaleStore cache misses.
inline constexpr double mesoscaleFilterWidthStartMeters = 32.0;
inline constexpr double mesoscaleFilterWidthEndMeters = 96.0;
inline constexpr std::size_t defaultMaximumCachedMesoscaleTiles = 256U;

[[nodiscard]] inline std::uint32_t computeMesoscaleTilesPerCubeFace(std::uint32_t regionalTilesPerCubeFace) noexcept {
    return std::max(regionalTilesPerCubeFace, minimumTilesPerCubeFace) * mesoscaleSubdivisionsPerRegionalTile;
}

[[nodiscard]] inline double computeMesoscaleFilterWidthHandoffWeight(double filterWidthMeters) noexcept {
    if (!std::isfinite(filterWidthMeters) || filterWidthMeters <= mesoscaleFilterWidthStartMeters) {
        return 1.0;
    }
    if (filterWidthMeters >= mesoscaleFilterWidthEndMeters) {
        return 0.0;
    }
    const double fraction = (filterWidthMeters - mesoscaleFilterWidthStartMeters) /
                            (mesoscaleFilterWidthEndMeters - mesoscaleFilterWidthStartMeters);
    return 1.0 - fraction * fraction * (3.0 - 2.0 * fraction);
}

[[nodiscard]] inline glm::dvec3 mesoscaleTileGridNodeToUnitDirection(const RegionalLandscapeTileKey& tileKey,
                                                                     std::uint32_t mesoscaleTilesPerCubeFace,
                                                                     double gridU, double gridV) noexcept {
    const double tileSpan = 2.0 / static_cast<double>(std::max(mesoscaleTilesPerCubeFace, 1U));
    const double coreCellsDouble = static_cast<double>(mesoscaleTileCoreCells);
    const double apronCellsDouble = static_cast<double>(mesoscaleTileApronCells);
    const double faceU =
        -1.0 + (static_cast<double>(tileKey.tileColumn) + (gridU - apronCellsDouble) / coreCellsDouble) * tileSpan;
    const double faceV =
        -1.0 + (static_cast<double>(tileKey.tileRow) + (gridV - apronCellsDouble) / coreCellsDouble) * tileSpan;
    return regionalCubeFaceToUnitDirection(tileKey.cubeFaceIndex, faceU, faceV);
}

[[nodiscard]] inline double computeMesoscaleTileNodeSpacingMeters(const RegionalLandscapeTileKey& tileKey,
                                                                  double planetRadiusMeters,
                                                                  std::uint32_t mesoscaleTilesPerCubeFace) noexcept {
    const double centerCoordinate =
        static_cast<double>(mesoscaleTileApronCells) + 0.5 * static_cast<double>(mesoscaleTileCoreCells);
    const glm::dvec3 centerDirection =
        mesoscaleTileGridNodeToUnitDirection(tileKey, mesoscaleTilesPerCubeFace, centerCoordinate, centerCoordinate);
    const glm::dvec3 plusUDirection = mesoscaleTileGridNodeToUnitDirection(tileKey, mesoscaleTilesPerCubeFace,
                                                                           centerCoordinate + 1.0, centerCoordinate);
    const glm::dvec3 plusVDirection = mesoscaleTileGridNodeToUnitDirection(tileKey, mesoscaleTilesPerCubeFace,
                                                                           centerCoordinate, centerCoordinate + 1.0);
    const double safeRadius = std::max(planetRadiusMeters, minimumRegionalPlanetRadiusMeters);
    const double stepU = safeRadius * std::acos(std::clamp(glm::dot(centerDirection, plusUDirection), -1.0, 1.0));
    const double stepV = safeRadius * std::acos(std::clamp(glm::dot(centerDirection, plusVDirection), -1.0, 1.0));
    return std::max(0.5 * (stepU + stepV), 1.0);
}

[[nodiscard]] inline RegionalTileBlendSet evaluateMesoscaleTileBlendSet(
    const glm::dvec3& unitDirection, double planetRadiusMeters, std::uint32_t mesoscaleTilesPerCubeFace) noexcept {
    return evaluateParameterizedCubeTileBlendSet(unitDirection, planetRadiusMeters, mesoscaleTilesPerCubeFace,
                                                 mesoscaleTileCoreCells, mesoscaleTileApronCells,
                                                 mesoscaleTileSeamBlendHalfFraction);
}

} // namespace derivean::engine::regionalLandscape
