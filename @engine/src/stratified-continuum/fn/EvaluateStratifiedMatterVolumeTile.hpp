#pragma once

#include "stratified-continuum/schema/MultiSpanAirClearanceResult.hpp"
#include "stratified-continuum/schema/StratifiedContinuumVolumeSample.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolumeTileKey.hpp"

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
