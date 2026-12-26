#pragma once

#include "surface-clutter/constant/SurfaceClutterConstants.hpp"
#include "surface-clutter/schema/SurfaceClutterTileData.hpp"
#include "surface-clutter/schema/SurfaceClutterTileKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <memory>
#include <vector>

namespace derivean::render::world {

inline constexpr double surfaceClutterLevelOfDetailBucketSizeMeters = 8.0;
inline constexpr double surfaceClutterMaximumActivationAltitudeMeters = 260.0;
inline constexpr double surfaceClutterNearTierMaximumAltitudeMeters = 70.0;

[[nodiscard]] inline glm::i64vec2 quantizeSurfaceClutterLevelOfDetailBucket(glm::dvec2 eyeChartMeters) noexcept {
    return glm::i64vec2{
        static_cast<std::int64_t>(std::floor(eyeChartMeters.x / surfaceClutterLevelOfDetailBucketSizeMeters)),
        static_cast<std::int64_t>(std::floor(eyeChartMeters.y / surfaceClutterLevelOfDetailBucketSizeMeters)),
    };
}

[[nodiscard]] inline glm::dvec2 computeSurfaceClutterBucketCenterChartMeters(
    glm::i64vec2 levelOfDetailBucket) noexcept {
    return (glm::dvec2{static_cast<double>(levelOfDetailBucket.x), static_cast<double>(levelOfDetailBucket.y)} +
            glm::dvec2{0.5, 0.5}) *
           surfaceClutterLevelOfDetailBucketSizeMeters;
}

// Selects planet-fixed tier 0 (16 m, radius <= 64 m) and tier 1 (32 m, radius <= 216 m) clutter tiles around the
// quantized 8 m LOD bucket center so 360-degree camera rotations and small walks select the exact same tile set
// (zero GPU upload). Skips completely when altitude > 260 m so high-altitude flight and orbit pay 0.00 ms.
inline void selectVisibleSurfaceClutterTileKeys(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    double radiusMeters, const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary, std::size_t maximumTileCount,
    std::vector<engine::surfaceClutter::SurfaceClutterTileKey>& selectedKeysOut) {
    using namespace engine::surfaceClutter;
    using namespace engine::surfaceExplorer;
    selectedKeysOut.clear();
    static_cast<void>(view);

    if (!hasValidPlanetarySurfaceRelief(planetary) || !planetary.grid || !(radiusMeters > 0.0) ||
        maximumTileCount == 0U) {
        return;
    }

    const double altitudeAboveGroundMeters =
        (std::isfinite(explorer.altitudeMeters) && explorer.altitudeMeters > 0.0) ? explorer.altitudeMeters : 0.0;
    if (altitudeAboveGroundMeters > surfaceClutterMaximumActivationAltitudeMeters) {
        return;
    }

    const glm::i64vec2 levelOfDetailBucket = quantizeSurfaceClutterLevelOfDetailBucket(explorer.chartMeters);
    const glm::dvec2 bucketCenterChartMeters = computeSurfaceClutterBucketCenterChartMeters(levelOfDetailBucket);

    struct CandidateClutterTile {
        SurfaceClutterTileKey key{};
        double distanceSquaredMeters = 0.0;
    };

    std::vector<CandidateClutterTile> candidates;
    candidates.reserve(256U);

    for (std::uint8_t tierIndex = 0U; tierIndex < 2U; ++tierIndex) {
        if (tierIndex == surfaceClutterNearDetailTier &&
            altitudeAboveGroundMeters > surfaceClutterNearTierMaximumAltitudeMeters) {
            continue;
        }
        const double tileSizeMeters = surfaceClutterTileSizesMeters[tierIndex];
        const double visibilityRadiusMeters = surfaceClutterVisibilityRadiiMeters[tierIndex];
        const double visibilityRadiusSquaredMeters = visibilityRadiusMeters * visibilityRadiusMeters;
        const auto centerTileIndexX = static_cast<std::int64_t>(std::floor(bucketCenterChartMeters.x / tileSizeMeters));
        const auto centerTileIndexZ = static_cast<std::int64_t>(std::floor(bucketCenterChartMeters.y / tileSizeMeters));
        const auto searchRadiusTiles = static_cast<std::int64_t>(std::ceil(visibilityRadiusMeters / tileSizeMeters));

        for (std::int64_t offsetZ = -searchRadiusTiles; offsetZ <= searchRadiusTiles; ++offsetZ) {
            const std::int64_t tileIndexZ = centerTileIndexZ + offsetZ;
            const double centerZ = (static_cast<double>(tileIndexZ) + 0.5) * tileSizeMeters;
            for (std::int64_t offsetX = -searchRadiusTiles; offsetX <= searchRadiusTiles; ++offsetX) {
                const std::int64_t tileIndexX = centerTileIndexX + offsetX;
                const glm::dvec2 tileCenterChartMeters{(static_cast<double>(tileIndexX) + 0.5) * tileSizeMeters,
                                                       centerZ};
                const glm::dvec2 horizontalDeltaMeters = tileCenterChartMeters - bucketCenterChartMeters;
                const double distanceSquaredMeters = glm::dot(horizontalDeltaMeters, horizontalDeltaMeters);
                if (distanceSquaredMeters > visibilityRadiusSquaredMeters) {
                    continue;
                }
                candidates.push_back(CandidateClutterTile{
                    .key = SurfaceClutterTileKey{tileIndexX, tileIndexZ, tierIndex},
                    .distanceSquaredMeters = distanceSquaredMeters,
                });
            }
        }
    }

    std::ranges::sort(candidates, [](const CandidateClutterTile& first, const CandidateClutterTile& second) noexcept {
        if (first.distanceSquaredMeters != second.distanceSquaredMeters) {
            return first.distanceSquaredMeters < second.distanceSquaredMeters;
        }
        if (first.key.tier != second.key.tier) {
            return first.key.tier < second.key.tier;
        }
        if (first.key.tileIndexZ != second.key.tileIndexZ) {
            return first.key.tileIndexZ < second.key.tileIndexZ;
        }
        return first.key.tileIndexX < second.key.tileIndexX;
    });

    const std::size_t emittedCount = std::min(candidates.size(), maximumTileCount);
    selectedKeysOut.reserve(emittedCount);
    for (std::size_t index = 0U; index < emittedCount; ++index) {
        selectedKeysOut.push_back(candidates[index].key);
    }
}

// Filters empty resident tiles and sorts canonically by (tier, tileIndexZ, tileIndexX) for deterministic upload checks.
inline void sortResidentSurfaceClutterTilesCanonical(
    std::vector<std::shared_ptr<const engine::surfaceClutter::SurfaceClutterTileData>>& residentTiles) noexcept {
    std::erase_if(residentTiles, [](const auto& tile) noexcept {
        return !tile || tile->empty();
    });
    std::ranges::sort(residentTiles, [](const auto& first, const auto& second) noexcept {
        if (first->tileKey.tier != second->tileKey.tier) {
            return first->tileKey.tier < second->tileKey.tier;
        }
        if (first->tileKey.tileIndexZ != second->tileKey.tileIndexZ) {
            return first->tileKey.tileIndexZ < second->tileKey.tileIndexZ;
        }
        return first->tileKey.tileIndexX < second->tileKey.tileIndexX;
    });
}

} // namespace derivean::render::world
