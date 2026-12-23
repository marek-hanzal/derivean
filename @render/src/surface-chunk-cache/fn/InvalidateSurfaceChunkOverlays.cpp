#include "surface-chunk-cache/fn/InvalidateSurfaceChunkOverlays.hpp"

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <glm/vec2.hpp>

namespace derivean::render::world {
namespace {

void computePaddedSurfaceChunkChartBounds(const SurfaceChunkCacheKey& key, glm::dvec2& minimumOut,
                                          glm::dvec2& maximumOut) noexcept {
    const double edgeMeters = static_cast<double>(key.edgeMeters);
    const double borderPaddingMeters =
        2.0 * (edgeMeters / static_cast<double>(engine::surfaceExplorer::cellsPerSurfaceChunkSide));
    minimumOut = {static_cast<double>(key.westMeters) - borderPaddingMeters,
                  static_cast<double>(key.northMeters) - borderPaddingMeters};
    maximumOut = {static_cast<double>(key.westMeters) + edgeMeters + borderPaddingMeters,
                  static_cast<double>(key.northMeters) + edgeMeters + borderPaddingMeters};
}

template <typename OverlapPredicate>
void applySelectiveOverlayCacheInvalidation(
    SurfaceChunkGeometryMap& staticEntries, SurfaceChunkKeySet& activeTransitionKeys, DynamicChunkBaseMap& dynamicBases,
    SurfaceChunkGeometryMap& dynamicBakedEntries, std::vector<SurfaceChunkCacheKey>& lastDynamicKeys,
    std::size_t& totalStaticEstimatedBytes, bool& hasDynamicBaked, std::uint64_t& cacheEpoch, bool hasActiveOverlay,
    bool hadOverlayPreviously, bool CachedSurfaceChunkGeometry::* staticIncandescentFlag,
    bool CachedDynamicChunkBase::* dynamicIncandescentFlag, OverlapPredicate&& keyOverlapsOverlay) noexcept {
    if (!hasActiveOverlay) {
        if (hadOverlayPreviously) {
            staticEntries.clear();
            activeTransitionKeys.clear();
            dynamicBases.clear();
            dynamicBakedEntries.clear();
            lastDynamicKeys.clear();
            totalStaticEstimatedBytes = 0U;
            hasDynamicBaked = false;
            ++cacheEpoch;
        }
        return;
    }

    bool anyInvalidated = false;
    for (auto iterator = staticEntries.begin(); iterator != staticEntries.end();) {
        if (iterator->second.*staticIncandescentFlag || keyOverlapsOverlay(iterator->first)) {
            totalStaticEstimatedBytes -= std::min(totalStaticEstimatedBytes, iterator->second.estimatedBytes);
            activeTransitionKeys.erase(iterator->first);
            iterator = staticEntries.erase(iterator);
            anyInvalidated = true;
        } else {
            ++iterator;
        }
    }
    bool anyDynamicInvalidated = false;
    for (auto iterator = dynamicBases.begin(); iterator != dynamicBases.end();) {
        if (iterator->second.*dynamicIncandescentFlag || keyOverlapsOverlay(iterator->first)) {
            iterator = dynamicBases.erase(iterator);
            anyDynamicInvalidated = true;
            anyInvalidated = true;
        } else {
            ++iterator;
        }
    }
    if (anyDynamicInvalidated) {
        dynamicBakedEntries.clear();
        hasDynamicBaked = false;
        lastDynamicKeys.clear();
    }
    if (anyInvalidated) {
        ++cacheEpoch;
    }
}

template <typename LedgerType, typename ActivePredicate, typename OverlapFunction>
void synchronizeLiveOverlayLedgerCache(
    const LedgerType* ledger, SurfaceChunkGeometryMap& staticEntries, SurfaceChunkKeySet& activeTransitionKeys,
    DynamicChunkBaseMap& dynamicBases, SurfaceChunkGeometryMap& dynamicBakedEntries,
    std::vector<SurfaceChunkCacheKey>& lastDynamicKeys, std::size_t& totalStaticEstimatedBytes, bool& hasDynamicBaked,
    std::uint64_t& cacheEpoch, std::uint64_t& lastLedgerRevision, std::uint64_t& lastThermalRevision,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    bool CachedSurfaceChunkGeometry::* staticIncandescentFlag, bool CachedDynamicChunkBase::* dynamicIncandescentFlag,
    ActivePredicate&& isLedgerActive, OverlapFunction&& chartBoundsOverlap) noexcept {
    const std::uint64_t currentLedgerRevision = ledger != nullptr ? ledger->ledgerRevision : 0U;
    const std::uint64_t currentThermalRevision = ledger != nullptr ? ledger->thermalBucketRevision : 0U;
    if (currentLedgerRevision == lastLedgerRevision && currentThermalRevision == lastThermalRevision) {
        return;
    }
    const bool incandescentOnly = (currentLedgerRevision == lastLedgerRevision);
    const bool hadOverlayPreviously = lastLedgerRevision != 0U || lastThermalRevision != 0U;
    lastLedgerRevision = currentLedgerRevision;
    lastThermalRevision = currentThermalRevision;

    const bool hasActive = ledger != nullptr && isLedgerActive(ledger);
    applySelectiveOverlayCacheInvalidation(
        staticEntries, activeTransitionKeys, dynamicBases, dynamicBakedEntries, lastDynamicKeys,
        totalStaticEstimatedBytes, hasDynamicBaked, cacheEpoch, hasActive, hadOverlayPreviously, staticIncandescentFlag,
        dynamicIncandescentFlag, [&](const SurfaceChunkCacheKey& key) noexcept {
            glm::dvec2 minimumChart{};
            glm::dvec2 maximumChart{};
            computePaddedSurfaceChunkChartBounds(key, minimumChart, maximumChart);
            return chartBoundsOverlap(*ledger, explorer, radiusMeters, minimumChart, maximumChart, incandescentOnly);
        });
}

} // namespace

void tagBakedIncandescentLiveOverlays(bool& bakedWithIncandescentLiveBolideOut,
                                      bool& bakedWithIncandescentLiveSeismicOut, const SurfaceChunkCacheKey& key,
                                      const engine::surfaceExplorer::SurfaceRelief& relief,
                                      const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                      bool hasLiveBolideCraters, bool hasLiveSeismicEdits) noexcept {
    bakedWithIncandescentLiveBolideOut = false;
    bakedWithIncandescentLiveSeismicOut = false;
    if (!hasLiveBolideCraters && !hasLiveSeismicEdits) {
        return;
    }
    glm::dvec2 minimumChart{};
    glm::dvec2 maximumChart{};
    computePaddedSurfaceChunkChartBounds(key, minimumChart, maximumChart);
    if (hasLiveBolideCraters) {
        bakedWithIncandescentLiveBolideOut = engine::surfaceBolides::chartBoundsOverlapLiveBolideCraters(
            *relief.liveBolideCraters, explorer, radiusMeters, minimumChart, maximumChart, true);
    }
    if (hasLiveSeismicEdits) {
        bakedWithIncandescentLiveSeismicOut = engine::seismicMechanics::chartBoundsOverlapLiveSeismicEdits(
            *relief.liveSeismicEdits, explorer, radiusMeters, minimumChart, maximumChart, true);
    }
}

void synchronizeLiveBolideOverlayCache(SurfaceChunkGeometryMap& staticEntries, SurfaceChunkKeySet& activeTransitionKeys,
                                       DynamicChunkBaseMap& dynamicBases, SurfaceChunkGeometryMap& dynamicBakedEntries,
                                       std::vector<SurfaceChunkCacheKey>& lastDynamicKeys,
                                       std::size_t& totalStaticEstimatedBytes, bool& hasDynamicBaked,
                                       std::uint64_t& cacheEpoch, std::uint64_t& lastLedgerRevision,
                                       std::uint64_t& lastThermalRevision,
                                       const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                       const engine::surfaceExplorer::SurfaceRelief* relief) noexcept {
    const auto* ledger =
        (relief != nullptr && relief->liveBolideCraters != nullptr) ? relief->liveBolideCraters.get() : nullptr;
    synchronizeLiveOverlayLedgerCache(
        ledger, staticEntries, activeTransitionKeys, dynamicBases, dynamicBakedEntries, lastDynamicKeys,
        totalStaticEstimatedBytes, hasDynamicBaked, cacheEpoch, lastLedgerRevision, lastThermalRevision, explorer,
        radiusMeters, &CachedSurfaceChunkGeometry::bakedWithIncandescentLiveBolide,
        &CachedDynamicChunkBase::bakedWithIncandescentLiveBolide, engine::surfaceBolides::hasActiveLiveBolideCraters,
        engine::surfaceBolides::chartBoundsOverlapLiveBolideCraters);
}

void synchronizeLiveSeismicOverlayCache(SurfaceChunkGeometryMap& staticEntries,
                                        SurfaceChunkKeySet& activeTransitionKeys, DynamicChunkBaseMap& dynamicBases,
                                        SurfaceChunkGeometryMap& dynamicBakedEntries,
                                        std::vector<SurfaceChunkCacheKey>& lastDynamicKeys,
                                        std::size_t& totalStaticEstimatedBytes, bool& hasDynamicBaked,
                                        std::uint64_t& cacheEpoch, std::uint64_t& lastLedgerRevision,
                                        std::uint64_t& lastThermalRevision,
                                        const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                        const engine::surfaceExplorer::SurfaceRelief* relief) noexcept {
    const auto* ledger =
        (relief != nullptr && relief->liveSeismicEdits != nullptr) ? relief->liveSeismicEdits.get() : nullptr;
    synchronizeLiveOverlayLedgerCache(
        ledger, staticEntries, activeTransitionKeys, dynamicBases, dynamicBakedEntries, lastDynamicKeys,
        totalStaticEstimatedBytes, hasDynamicBaked, cacheEpoch, lastLedgerRevision, lastThermalRevision, explorer,
        radiusMeters, &CachedSurfaceChunkGeometry::bakedWithIncandescentLiveSeismic,
        &CachedDynamicChunkBase::bakedWithIncandescentLiveSeismic, engine::seismicMechanics::hasActiveLiveSeismicEdits,
        engine::seismicMechanics::chartBoundsOverlapLiveSeismicEdits);
}

} // namespace derivean::render::world
