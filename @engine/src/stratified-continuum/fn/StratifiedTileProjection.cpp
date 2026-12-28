#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"

#include "regional-landscape/fn/RegionalCubeProjection.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::stratifiedContinuum {
namespace {

[[nodiscard]] double evaluateQuinticRamp(double parameter) noexcept {
    const double clamped = std::clamp(parameter, 0.0, 1.0);
    return clamped * clamped * clamped * (clamped * (clamped * 6.0 - 15.0) + 10.0);
}

} // namespace

double computeStratifiedTileNominalPitchMeters(double tileEdgeMeters, double edgeBlendMarginMeters) noexcept {
    const double safeEdgeMeters = std::max(tileEdgeMeters, 8.0);
    const double safeMarginMeters = std::clamp(edgeBlendMarginMeters, 0.0, 0.25 * safeEdgeMeters);
    // Reserve >= 2 * edgeBlendMarginMeters + safety margin of overlap apron between adjacent equiangular cubed-sphere
    // tiles so every boundary and 4-tile corner maintains sum(perimeterBlendWeight) >= 1.0 (zero macro SDF seam dip).
    const double overlapApronMeters = 2.0 * safeMarginMeters + std::min(4.0, 0.5 * safeMarginMeters);
    return std::max(0.5 * safeEdgeMeters, safeEdgeMeters - overlapApronMeters);
}

std::uint32_t computeStratifiedTilesPerCubeFace(double planetRadiusMeters, double tilePitchMeters) noexcept {
    const double safeRadiusMeters = std::max(planetRadiusMeters, 1'000.0);
    const double safePitchMeters = std::max(tilePitchMeters, 4.0);
    const double faceArcMeters = safeRadiusMeters * (0.5 * std::numbers::pi);
    return static_cast<std::uint32_t>(std::clamp(std::round(faceArcMeters / safePitchMeters), 1.0, 1'000'000.0));
}

StratifiedMatterVolumeTileKey locateStratifiedContinuumTileKey(const glm::dvec3& unitDirection,
                                                               double planetRadiusMeters,
                                                               double tilePitchMeters) noexcept {
    const double absoluteX = std::abs(unitDirection.x);
    const double absoluteY = std::abs(unitDirection.y);
    const double absoluteZ = std::abs(unitDirection.z);
    std::uint32_t cubeFaceIndex = 0U;
    if (absoluteX >= absoluteY && absoluteX >= absoluteZ) {
        cubeFaceIndex = unitDirection.x >= 0.0 ? 0U : 1U;
    } else if (absoluteY >= absoluteX && absoluteY >= absoluteZ) {
        cubeFaceIndex = unitDirection.y >= 0.0 ? 2U : 3U;
    } else {
        cubeFaceIndex = unitDirection.z >= 0.0 ? 4U : 5U;
    }
    const std::uint32_t tilesPerFace = computeStratifiedTilesPerCubeFace(planetRadiusMeters, tilePitchMeters);
    const auto projection = regionalLandscape::projectUnitDirectionToRegionalCubeFace(unitDirection, cubeFaceIndex);
    const double normalizedEast = std::clamp(0.5 * (projection.faceCoordinateU + 1.0), 0.0, 1.0);
    const double normalizedNorth = std::clamp(0.5 * (projection.faceCoordinateV + 1.0), 0.0, 1.0);
    const auto tileIndexEast = std::min<std::uint32_t>(
        static_cast<std::uint32_t>(std::floor(normalizedEast * static_cast<double>(tilesPerFace))), tilesPerFace - 1U);
    const auto tileIndexNorth = std::min<std::uint32_t>(
        static_cast<std::uint32_t>(std::floor(normalizedNorth * static_cast<double>(tilesPerFace))), tilesPerFace - 1U);
    return StratifiedMatterVolumeTileKey{
        .cubeFaceIndex = cubeFaceIndex,
        .tileIndexEast = tileIndexEast,
        .tileIndexNorth = tileIndexNorth,
    };
}

StratifiedTileTangentFrame buildStratifiedTileTangentFrame(const StratifiedMatterVolumeTileKey& tileKey,
                                                           std::uint32_t tilesPerCubeFace) noexcept {
    const double inverseTiles = 1.0 / static_cast<double>(std::max(tilesPerCubeFace, 1U));
    const double centerU = 2.0 * (static_cast<double>(tileKey.tileIndexEast) + 0.5) * inverseTiles - 1.0;
    const double centerV = 2.0 * (static_cast<double>(tileKey.tileIndexNorth) + 0.5) * inverseTiles - 1.0;
    const glm::dvec3 centerDirection =
        regionalLandscape::regionalCubeFaceToUnitDirection(tileKey.cubeFaceIndex, centerU, centerV);
    const auto basis = regionalLandscape::computeRegionalCubeFaceBasis(tileKey.cubeFaceIndex);
    const glm::dvec3 eastAxis = glm::normalize(basis.axisU - glm::dot(basis.axisU, centerDirection) * centerDirection);
    const glm::dvec3 projectedNorth = basis.axisV - glm::dot(basis.axisV, centerDirection) * centerDirection -
                                      glm::dot(basis.axisV, eastAxis) * eastAxis;
    return StratifiedTileTangentFrame{
        .centerDirectionUnit = centerDirection,
        .eastAxisUnit = eastAxis,
        .northAxisUnit = glm::normalize(projectedNorth),
    };
}

bool projectDirectionToStratifiedTileMeters(const StratifiedMatterVolumeTile& tile, const glm::dvec3& unitDirection,
                                            glm::dvec2& localEastNorthMetersOut,
                                            double& perimeterBlendWeightOut) noexcept {
    perimeterBlendWeightOut = 0.0;
    if (!tile.active || tile.volume.columnCountEast == 0U || tile.volume.columnCountNorth == 0U ||
        !(tile.planetRadiusMeters > 0.0)) {
        return false;
    }
    const double alignment = glm::dot(unitDirection, tile.centerDirectionUnit);
    if (!(alignment > 0.5)) {
        return false;
    }
    const double scaleMeters = tile.planetRadiusMeters / alignment;
    const double offsetEastMeters = scaleMeters * glm::dot(unitDirection, tile.eastAxisUnit);
    const double offsetNorthMeters = scaleMeters * glm::dot(unitDirection, tile.northAxisUnit);
    const double widthMeters = static_cast<double>(tile.volume.columnCountEast) * tile.volume.columnSpacingMeters;
    const double depthMeters = static_cast<double>(tile.volume.columnCountNorth) * tile.volume.columnSpacingMeters;
    const double localEastMeters = tile.volume.originEastMeters + tile.halfExtentEastMeters + offsetEastMeters;
    const double localNorthMeters = tile.volume.originNorthMeters + tile.halfExtentNorthMeters + offsetNorthMeters;
    const double minimumEdgeDistance = std::min({localEastMeters - tile.volume.originEastMeters,
                                                 (tile.volume.originEastMeters + widthMeters) - localEastMeters,
                                                 localNorthMeters - tile.volume.originNorthMeters,
                                                 (tile.volume.originNorthMeters + depthMeters) - localNorthMeters});
    if (minimumEdgeDistance <= 0.0) {
        return false;
    }
    localEastNorthMetersOut = {localEastMeters, localNorthMeters};
    perimeterBlendWeightOut = tile.edgeBlendMarginMeters > 1.0e-6
                                  ? evaluateQuinticRamp(minimumEdgeDistance / tile.edgeBlendMarginMeters)
                                  : 1.0;
    return perimeterBlendWeightOut > 0.0;
}

void refreshStratifiedTileEnvelope(StratifiedMatterVolumeTile& tile) noexcept {
    double minimumMeters = tile.volume.basalElevationMeters;
    double maximumMeters = tile.volume.basalElevationMeters;
    bool hasAirGaps = false;
    const std::size_t columnCount =
        static_cast<std::size_t>(tile.volume.columnCountEast) * static_cast<std::size_t>(tile.volume.columnCountNorth);
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::size_t beginOffset = tile.volume.columnSpanOffsets[columnIndex];
        const std::size_t endOffset = tile.volume.columnSpanOffsets[columnIndex + 1U];
        double previousTopMeters = tile.volume.basalElevationMeters;
        for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
            const StratifiedColumnSpan& span = tile.volume.spans[spanIndex];
            minimumMeters = std::min(minimumMeters, span.bottomElevationMeters);
            maximumMeters = std::max(maximumMeters, span.topElevationMeters);
            if (span.bottomElevationMeters > previousTopMeters + verticalContactToleranceMeters) {
                hasAirGaps = true;
            }
            previousTopMeters = std::max(previousTopMeters, span.topElevationMeters);
        }
    }
    tile.minimumElevationMeters = minimumMeters;
    tile.maximumElevationMeters = maximumMeters;
    tile.hasMultiSpanAirGaps = hasAirGaps;
    tile.active = !tile.volume.spans.empty() && columnCount > 0U;
}

bool chartBoundsOverlapStratifiedTile(const StratifiedMatterVolumeTile& tile, const glm::dvec3& chartEast,
                                      const glm::dvec3& chartUp, const glm::dvec3& chartSouth, double radiusMeters,
                                      glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters) noexcept {
    if (!tile.active || !(radiusMeters > 0.0)) {
        return false;
    }
    const glm::dvec2 centerChartMeters = 0.5 * (minimumChartMeters + maximumChartMeters);
    const glm::dvec3 centerDirection = glm::normalize(chartEast * (centerChartMeters.x / radiusMeters) + chartUp +
                                                      chartSouth * (centerChartMeters.y / radiusMeters));
    const double alignment = glm::dot(centerDirection, tile.centerDirectionUnit);
    if (!(alignment > 0.5)) {
        return false;
    }
    const double boxHalfDiagonalMeters = 0.5 * glm::length(maximumChartMeters - minimumChartMeters);
    const double tileHalfDiagonalMeters = std::hypot(tile.halfExtentEastMeters, tile.halfExtentNorthMeters);
    const double angularDistanceMeters = radiusMeters * std::acos(std::clamp(alignment, -1.0, 1.0));
    return angularDistanceMeters <=
           boxHalfDiagonalMeters + tileHalfDiagonalMeters + tile.volume.columnSpacingMeters * 2.0;
}

} // namespace derivean::engine::stratifiedContinuum
