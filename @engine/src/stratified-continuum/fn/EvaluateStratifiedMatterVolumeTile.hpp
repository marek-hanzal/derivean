#pragma once

#include "stratified-continuum/schema/MultiSpanAirClearanceResult.hpp"
#include "stratified-continuum/schema/StratifiedContinuumVolumeSample.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolumeTileKey.hpp"
#include "stratified-continuum/schema/StratifiedVolumeBilinearCell.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::stratifiedContinuum {

struct StratifiedTileTangentFrame {
    glm::dvec3 centerDirectionUnit{0.0, 1.0, 0.0};
    glm::dvec3 eastAxisUnit{1.0, 0.0, 0.0};
    glm::dvec3 northAxisUnit{0.0, 0.0, 1.0};
};

[[nodiscard]] double computeStratifiedTileNominalPitchMeters(double tileEdgeMeters,
                                                             double edgeBlendMarginMeters) noexcept;

[[nodiscard]] std::uint32_t computeStratifiedTilesPerCubeFace(double planetRadiusMeters,
                                                              double tilePitchMeters) noexcept;

[[nodiscard]] StratifiedMatterVolumeTileKey locateStratifiedContinuumTileKey(const glm::dvec3& unitDirection,
                                                                             double planetRadiusMeters,
                                                                             double tilePitchMeters) noexcept;

[[nodiscard]] StratifiedTileTangentFrame buildStratifiedTileTangentFrame(const StratifiedMatterVolumeTileKey& tileKey,
                                                                         std::uint32_t tilesPerCubeFace) noexcept;

[[nodiscard]] bool projectDirectionToStratifiedTileMeters(const StratifiedMatterVolumeTile& tile,
                                                          const glm::dvec3& unitDirection,
                                                          glm::dvec2& localEastNorthMetersOut,
                                                          double& perimeterBlendWeightOut) noexcept;

[[nodiscard]] inline StratifiedVolumeBilinearCell resolveStratifiedVolumeBilinearCell(
    const StratifiedMatterVolume& volume, glm::dvec2 localMeters) noexcept {
    const double inverseSpacing = 1.0 / std::max(volume.columnSpacingMeters, 1.0e-3);
    const double continuousEast = std::clamp((localMeters.x - volume.originEastMeters) * inverseSpacing - 0.5, 0.0,
                                             static_cast<double>(volume.columnCountEast - 1U));
    const double continuousNorth = std::clamp((localMeters.y - volume.originNorthMeters) * inverseSpacing - 0.5, 0.0,
                                              static_cast<double>(volume.columnCountNorth - 1U));
    const auto eastZero = static_cast<std::uint32_t>(std::floor(continuousEast));
    const auto northZero = static_cast<std::uint32_t>(std::floor(continuousNorth));
    const std::uint32_t eastOne = std::min(eastZero + 1U, volume.columnCountEast - 1U);
    const std::uint32_t northOne = std::min(northZero + 1U, volume.columnCountNorth - 1U);
    const double fractionEast = continuousEast - static_cast<double>(eastZero);
    const double fractionNorth = continuousNorth - static_cast<double>(northZero);
    return StratifiedVolumeBilinearCell{
        .eastZero = eastZero,
        .eastOne = eastOne,
        .northZero = northZero,
        .northOne = northOne,
        .weightZeroZero = (1.0 - fractionEast) * (1.0 - fractionNorth),
        .weightOneZero = fractionEast * (1.0 - fractionNorth),
        .weightZeroOne = (1.0 - fractionEast) * fractionNorth,
        .weightOneOne = fractionEast * fractionNorth,
    };
}

[[nodiscard]] double evaluateStratifiedTileSignedDistanceMeters(const StratifiedMatterVolumeTile& tile,
                                                                const glm::dvec3& unitDirection, double elevationMeters,
                                                                double* perimeterBlendWeightOut = nullptr) noexcept;

[[nodiscard]] StratifiedContinuumVolumeSample sampleStratifiedTileMatterAtPoint(const StratifiedMatterVolumeTile& tile,
                                                                                const glm::dvec3& unitDirection,
                                                                                double elevationMeters) noexcept;

[[nodiscard]] MultiSpanAirClearanceResult evaluateStratifiedTileAirClearance(
    const StratifiedMatterVolumeTile& tile, const glm::dvec3& unitDirection, double queryElevationMeters,
    double observerHeightMeters, double observerClearanceRadiusMeters, double& perimeterBlendWeightOut) noexcept;

void refreshStratifiedTileEnvelope(StratifiedMatterVolumeTile& tile) noexcept;

[[nodiscard]] bool chartBoundsOverlapStratifiedTile(const StratifiedMatterVolumeTile& tile, const glm::dvec3& chartEast,
                                                    const glm::dvec3& chartUp, const glm::dvec3& chartSouth,
                                                    double radiusMeters, glm::dvec2 minimumChartMeters,
                                                    glm::dvec2 maximumChartMeters) noexcept;

} // namespace derivean::engine::stratifiedContinuum
