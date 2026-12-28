#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedCoupling.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <utility>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

struct HoistedDetachedColumnGeometry {
    double foundationTopMeters = 0.0;
    double weight = 0.0;
    std::uint8_t detachedCount = 0U;
    std::array<std::pair<double, double>, 8U> detachedIntervals;
};

struct HoistedStratifiedTileColumn {
    double blendWeight = 0.0;
    double blendedFoundationTopMeters = 0.0;
    double multiSpanBlendBeta = 0.0;
    double clampRadiusMeters = 2.0;
    bool hasDetachedSpans = false;
    std::array<HoistedDetachedColumnGeometry, 4U> corners;
};

// Column-hoisted multi-tile stratified SDF evaluator built once per horizontal (cornerX, cornerZ) before sweeping
// 19 vertical Y slices, eliminating 19x redundant sphere projections, 4-corner span scans, and macro SDF waste.
struct HoistedStratifiedColumnBlend {
    std::uint8_t activeTileCount = 0U;
    double totalWeightSum = 0.0;
    double inverseTotalWeightSum = 0.0;
    double macroBlend = 0.0;
    double singleSpanBlendedTopMeters = 0.0;
    bool fullyStratified = false;
    bool allSingleSpan = true;
    std::array<HoistedStratifiedTileColumn, stratifiedContinuum::maximumOverlappingStratifiedTiles> tiles;

    [[nodiscard]] double evaluateBlendedTileDistanceMeters(double elevationMeters) const noexcept {
        if (allSingleSpan) {
            return elevationMeters - singleSpanBlendedTopMeters;
        }
        double weightedDistanceSum = 0.0;
        for (std::uint8_t tileIndex = 0U; tileIndex < activeTileCount; ++tileIndex) {
            const HoistedStratifiedTileColumn& tile = tiles[tileIndex];
            const double foundationDistance = elevationMeters - tile.blendedFoundationTopMeters;
            double tileDistance = foundationDistance;
            if (tile.hasDetachedSpans) {
                double multiSpanDistance = 0.0;
                for (const HoistedDetachedColumnGeometry& corner : tile.corners) {
                    double rawDistance = elevationMeters - corner.foundationTopMeters;
                    if (corner.detachedCount > 0U && elevationMeters > corner.foundationTopMeters) {
                        rawDistance = elevationMeters - corner.detachedIntervals[corner.detachedCount - 1U].second;
                        double previousSolidTop = corner.foundationTopMeters;
                        for (std::uint8_t intervalIndex = 0U; intervalIndex < corner.detachedCount; ++intervalIndex) {
                            const auto [bottomMeters, topMeters] = corner.detachedIntervals[intervalIndex];
                            if (elevationMeters < bottomMeters) {
                                rawDistance =
                                    std::min(elevationMeters - previousSolidTop, bottomMeters - elevationMeters);
                                break;
                            }
                            if (elevationMeters <= topMeters) {
                                rawDistance = -std::min(elevationMeters - bottomMeters, topMeters - elevationMeters);
                                break;
                            }
                            previousSolidTop = topMeters;
                        }
                    }
                    multiSpanDistance +=
                        corner.weight * std::clamp(rawDistance, -tile.clampRadiusMeters, tile.clampRadiusMeters);
                }
                tileDistance =
                    (1.0 - tile.multiSpanBlendBeta) * foundationDistance + tile.multiSpanBlendBeta * multiSpanDistance;
            }
            weightedDistanceSum += tile.blendWeight * tileDistance;
        }
        return weightedDistanceSum * inverseTotalWeightSum;
    }
};

[[nodiscard]] inline HoistedDetachedColumnGeometry buildHoistedColumnGeometry(
    const stratifiedContinuum::StratifiedMatterVolume& volume, std::uint32_t eastIndex, std::uint32_t northIndex,
    double weight) noexcept {
    HoistedDetachedColumnGeometry geometry{};
    geometry.weight = weight;
    const auto spans = stratifiedContinuum::getColumnSpans(volume, eastIndex, northIndex);
    double foundationTopMeters = volume.basalElevationMeters;
    if (spans.size() == 1U &&
        spans[0U].bottomElevationMeters <= foundationTopMeters + stratifiedContinuum::verticalContactToleranceMeters) {
        geometry.foundationTopMeters = std::max(foundationTopMeters, spans[0U].topElevationMeters);
        return geometry;
    }
    for (const stratifiedContinuum::StratifiedColumnSpan& span : spans) {
        if (geometry.detachedCount == 0U &&
            span.bottomElevationMeters <= foundationTopMeters + stratifiedContinuum::verticalContactToleranceMeters) {
            foundationTopMeters = std::max(foundationTopMeters, span.topElevationMeters);
            continue;
        }
        if (geometry.detachedCount > 0U &&
            span.bottomElevationMeters <= geometry.detachedIntervals[geometry.detachedCount - 1U].second +
                                              stratifiedContinuum::verticalContactToleranceMeters) {
            geometry.detachedIntervals[geometry.detachedCount - 1U].second =
                std::max(geometry.detachedIntervals[geometry.detachedCount - 1U].second, span.topElevationMeters);
            continue;
        }
        if (geometry.detachedCount < geometry.detachedIntervals.size()) {
            geometry.detachedIntervals[geometry.detachedCount++] = {span.bottomElevationMeters,
                                                                    span.topElevationMeters};
        }
    }
    geometry.foundationTopMeters = foundationTopMeters;
    return geometry;
}

[[nodiscard]] inline HoistedStratifiedColumnBlend buildHoistedStratifiedColumnBlend(
    const StratifiedTilePointerArray& tilePointers, std::uint8_t tileCount,
    const glm::dvec3& surfaceDirectionUnit) noexcept {
    HoistedStratifiedColumnBlend blend{};
    if (tileCount == 0U) {
        return blend;
    }
    double weightedSingleSpanTopSum = 0.0;
    for (std::uint8_t index = 0U; index < tileCount; ++index) {
        const auto* tile = tilePointers[index];
        if (tile == nullptr || !tile->active) {
            continue;
        }
        glm::dvec2 localMeters{0.0, 0.0};
        double blendWeight = 0.0;
        if (!stratifiedContinuum::projectDirectionToStratifiedTileMeters(*tile, surfaceDirectionUnit, localMeters,
                                                                         blendWeight) ||
            blendWeight <= 1.0e-6) {
            continue;
        }
        const auto& volume = tile->volume;
        const auto bilinearCell = stratifiedContinuum::resolveStratifiedVolumeBilinearCell(volume, localMeters);

        HoistedStratifiedTileColumn& entry = blend.tiles[blend.activeTileCount++];
        entry.blendWeight = blendWeight;
        entry.clampRadiusMeters = std::max(2.0 * volume.columnSpacingMeters, 2.0);
        entry.corners[0U] = buildHoistedColumnGeometry(volume, bilinearCell.eastZero, bilinearCell.northZero,
                                                       bilinearCell.weightZeroZero);
        entry.corners[1U] = buildHoistedColumnGeometry(volume, bilinearCell.eastOne, bilinearCell.northZero,
                                                       bilinearCell.weightOneZero);
        entry.corners[2U] = buildHoistedColumnGeometry(volume, bilinearCell.eastZero, bilinearCell.northOne,
                                                       bilinearCell.weightZeroOne);
        entry.corners[3U] =
            buildHoistedColumnGeometry(volume, bilinearCell.eastOne, bilinearCell.northOne, bilinearCell.weightOneOne);

        double foundationTop = 0.0;
        double detachedAlpha = 0.0;
        bool anyDetached = false;
        for (const HoistedDetachedColumnGeometry& corner : entry.corners) {
            foundationTop += corner.weight * corner.foundationTopMeters;
            if (corner.detachedCount > 0U) {
                detachedAlpha += corner.weight;
                anyDetached = true;
            }
        }
        entry.blendedFoundationTopMeters = foundationTop;
        entry.hasDetachedSpans = anyDetached;
        const double oneMinusAlpha = 1.0 - detachedAlpha;
        const double oneMinusAlphaSquared = oneMinusAlpha * oneMinusAlpha;
        entry.multiSpanBlendBeta = anyDetached ? (1.0 - oneMinusAlphaSquared * oneMinusAlphaSquared) : 0.0;
        if (anyDetached) {
            blend.allSingleSpan = false;
        }
        blend.totalWeightSum += blendWeight;
        weightedSingleSpanTopSum += blendWeight * foundationTop;
    }
    if (blend.totalWeightSum > 1.0e-6) {
        blend.inverseTotalWeightSum = 1.0 / blend.totalWeightSum;
        blend.macroBlend = std::clamp(blend.totalWeightSum, 0.0, 1.0);
        blend.fullyStratified = (blend.macroBlend >= 1.0 - 1.0e-6);
        blend.singleSpanBlendedTopMeters = weightedSingleSpanTopSum * blend.inverseTotalWeightSum;
    }
    return blend;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
