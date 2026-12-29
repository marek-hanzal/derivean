#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/PlanVisibleBandBChunks.hpp"

#include <array>
#include <glm/vec2.hpp>

namespace derivean::render::world::detail {

struct ThreeBandIncandescentOverlayFlags {
    bool hasIncandescentLiveBolide = false;
    bool hasIncandescentLiveSeismic = false;
};

[[nodiscard]] inline ThreeBandIncandescentOverlayFlags detectChartBoundsIncandescentLiveOverlays(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters) noexcept {
    ThreeBandIncandescentOverlayFlags flags{};
    if (!(planetRadiusMeters > 0.0)) {
        return flags;
    }
    if (relief.liveBolideCraters &&
        engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get())) {
        flags.hasIncandescentLiveBolide = engine::surfaceBolides::chartBoundsOverlapLiveBolideCraters(
            *relief.liveBolideCraters, explorer, planetRadiusMeters, minimumChartMeters, maximumChartMeters, true);
    }
    if (relief.liveSeismicEdits && engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get())) {
        flags.hasIncandescentLiveSeismic = engine::seismicMechanics::chartBoundsOverlapLiveSeismicEdits(
            *relief.liveSeismicEdits, explorer, planetRadiusMeters, minimumChartMeters, maximumChartMeters, true);
    }
    return flags;
}

[[nodiscard]] inline bool doesChartBoundsOverlapChangedThreeBandLiveOverlay(
    const ThreeBandFrameIdentity& previousIdentity, const ThreeBandFrameIdentity& nextIdentity,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters,
    bool bakedWithIncandescentLiveBolide, bool bakedWithIncandescentLiveSeismic) noexcept {
    const bool bolideLedgerChanged = nextIdentity.liveBolideLedgerRevision != previousIdentity.liveBolideLedgerRevision;
    const bool bolideThermalChanged =
        nextIdentity.liveBolideThermalBucketRevision != previousIdentity.liveBolideThermalBucketRevision;
    if (bolideLedgerChanged || bolideThermalChanged) {
        if (nextIdentity.liveBolideLedgerRevision == 0U) {
            return true;
        }
        if (!bolideLedgerChanged && bakedWithIncandescentLiveBolide) {
            return true;
        }
        if (relief.liveBolideCraters &&
            engine::surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get()) &&
            engine::surfaceBolides::chartBoundsOverlapLiveBolideCraters(*relief.liveBolideCraters, explorer,
                                                                        planetRadiusMeters, minimumChartMeters,
                                                                        maximumChartMeters, !bolideLedgerChanged)) {
            return true;
        }
    }

    const bool seismicLedgerChanged =
        nextIdentity.liveSeismicLedgerRevision != previousIdentity.liveSeismicLedgerRevision;
    const bool seismicThermalChanged =
        nextIdentity.liveSeismicThermalBucketRevision != previousIdentity.liveSeismicThermalBucketRevision;
    if (seismicLedgerChanged || seismicThermalChanged) {
        if (nextIdentity.liveSeismicLedgerRevision == 0U) {
            return true;
        }
        if (!seismicLedgerChanged && bakedWithIncandescentLiveSeismic) {
            return true;
        }
        if (relief.liveSeismicEdits &&
            engine::seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get()) &&
            engine::seismicMechanics::chartBoundsOverlapLiveSeismicEdits(*relief.liveSeismicEdits, explorer,
                                                                         planetRadiusMeters, minimumChartMeters,
                                                                         maximumChartMeters, !seismicLedgerChanged)) {
            return true;
        }
    }
    return false;
}

[[nodiscard]] inline std::array<std::pair<glm::dvec2, glm::dvec2>, 4U> computeBandCAnnulusChartStrips(
    glm::dvec2 centerOriginChartMeters) noexcept {
    const double inner = bandCInnerHalfExtentMeters;
    const double outer = bandCOuterHalfExtentMeters;
    return {{
        {centerOriginChartMeters + glm::dvec2{-outer, -outer}, centerOriginChartMeters + glm::dvec2{-inner, outer}},
        {centerOriginChartMeters + glm::dvec2{inner, -outer}, centerOriginChartMeters + glm::dvec2{outer, outer}},
        {centerOriginChartMeters + glm::dvec2{-inner, -outer}, centerOriginChartMeters + glm::dvec2{inner, -inner}},
        {centerOriginChartMeters + glm::dvec2{-inner, inner}, centerOriginChartMeters + glm::dvec2{inner, outer}},
    }};
}

[[nodiscard]] inline ThreeBandIncandescentOverlayFlags detectBandCAnnulusIncandescentLiveOverlays(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, glm::dvec2 centerOriginChartMeters) noexcept {
    ThreeBandIncandescentOverlayFlags combined{};
    for (const auto& [minimumChart, maximumChart] : computeBandCAnnulusChartStrips(centerOriginChartMeters)) {
        const auto stripFlags = detectChartBoundsIncandescentLiveOverlays(explorer, relief, planetRadiusMeters,
                                                                          minimumChart, maximumChart);
        combined.hasIncandescentLiveBolide = combined.hasIncandescentLiveBolide || stripFlags.hasIncandescentLiveBolide;
        combined.hasIncandescentLiveSeismic =
            combined.hasIncandescentLiveSeismic || stripFlags.hasIncandescentLiveSeismic;
    }
    return combined;
}

[[nodiscard]] inline bool doesBandCAnnulusOverlapChangedThreeBandLiveOverlay(
    const ThreeBandFrameIdentity& previousIdentity, const ThreeBandFrameIdentity& nextIdentity,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, glm::dvec2 centerOriginChartMeters, bool bakedWithIncandescentLiveBolide,
    bool bakedWithIncandescentLiveSeismic) noexcept {
    for (const auto& [minimumChart, maximumChart] : computeBandCAnnulusChartStrips(centerOriginChartMeters)) {
        if (doesChartBoundsOverlapChangedThreeBandLiveOverlay(previousIdentity, nextIdentity, explorer, relief,
                                                              planetRadiusMeters, minimumChart, maximumChart,
                                                              bakedWithIncandescentLiveBolide,
                                                              bakedWithIncandescentLiveSeismic)) {
            return true;
        }
    }
    return false;
}

template <typename BandBTileCacheMap>
[[nodiscard]] inline bool eraseBandBTilesOverlappingChangedLiveOverlay(
    BandBTileCacheMap& tileCache, const ThreeBandFrameIdentity& previousIdentity,
    const ThreeBandFrameIdentity& nextIdentity, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters) noexcept {
    bool erasedAny = false;
    for (auto iterator = tileCache.begin(); iterator != tileCache.end();) {
        const auto& boundsKey = iterator->first.boundsKey;
        const double edgeMeters = static_cast<double>(boundsKey.edgeMeters);
        const double padMeters = 2.0 * (edgeMeters / static_cast<double>(bandBGridPointsPerSide - 1U));
        if (doesChartBoundsOverlapChangedThreeBandLiveOverlay(
                previousIdentity, nextIdentity, explorer, relief, planetRadiusMeters,
                {static_cast<double>(boundsKey.westMeters) - padMeters,
                 static_cast<double>(boundsKey.northMeters) - padMeters},
                {static_cast<double>(boundsKey.westMeters) + edgeMeters + padMeters,
                 static_cast<double>(boundsKey.northMeters) + edgeMeters + padMeters},
                iterator->second.bakedWithIncandescentLiveBolide, iterator->second.bakedWithIncandescentLiveSeismic)) {
            iterator = tileCache.erase(iterator);
            erasedAny = true;
        } else {
            ++iterator;
        }
    }
    return erasedAny;
}

inline void populateBandBCoveredStaticChunkKeys(std::span<const BandBMeshletTileKey> keySequence,
                                                CoveredThreeBandStaticChunkSet& coveredKeysOut) {
    coveredKeysOut.clear();
    for (const BandBMeshletTileKey& tileKey : keySequence) {
        coveredKeysOut.insert(tileKey.boundsKey);
    }
}

} // namespace derivean::render::world::detail
