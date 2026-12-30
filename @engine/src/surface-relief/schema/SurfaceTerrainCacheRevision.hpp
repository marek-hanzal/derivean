#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <cstdint>
#include <utility>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline std::uint64_t mixSurfaceRevisionHashWord(std::uint64_t value) noexcept {
    value += 0x9e3779b97f4a7c15ULL;
    value = (value ^ (value >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27U)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31U);
}

// Shared eligibility gate for GPU Sparse SDF Band A and Band B/C planetary terrain rendering.
[[nodiscard]] inline bool isPlanetarySurfaceTerrainEligible(const SurfaceRelief* relief) noexcept {
    return relief != nullptr && relief->planetaryCells && hasValidPlanetarySurfaceRelief(*relief->planetaryCells);
}

// Revision tuple invalidating cached terrain tiles, clipmaps, and Sparse SDF bricks on matter or live-overlay changes.
struct SurfaceTerrainCacheRevision {
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t sourceCrustalSurfaceRevision = 0U;
    std::uint64_t chartReanchorEpoch = 0U;
    std::uint64_t reliefBaseRevision = 0U;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t liveBolideLedgerRevision = 0U;
    std::uint64_t liveBolideThermalBucketRevision = 0U;
    std::uint64_t liveSeismicLedgerRevision = 0U;
    std::uint64_t liveSeismicThermalBucketRevision = 0U;
    std::uint64_t localFlowPatchRevision = 0U;
    std::uint64_t stratifiedContinuumRevision = 0U;

    [[nodiscard]] bool matchesBasePlanetaryRevision(const SurfaceTerrainCacheRevision& other) const noexcept {
        return sourceMatterRevision == other.sourceMatterRevision &&
               sourceCrustalSurfaceRevision == other.sourceCrustalSurfaceRevision &&
               chartReanchorEpoch == other.chartReanchorEpoch && reliefBaseRevision == other.reliefBaseRevision &&
               sourceRunIdentity == other.sourceRunIdentity;
    }

    [[nodiscard]] friend bool operator==(const SurfaceTerrainCacheRevision&,
                                         const SurfaceTerrainCacheRevision&) noexcept = default;
};

[[nodiscard]] inline SurfaceTerrainCacheRevision buildSurfaceTerrainCacheRevision(
    const SurfaceRelief& relief, std::uint64_t chartReanchorEpoch) noexcept {
    const std::uint64_t planetaryMatterRevision =
        relief.planetaryCells ? relief.planetaryCells->sourceMatterRevision : 0U;
    const std::uint64_t planetaryRunIdentity = relief.planetaryCells ? relief.planetaryCells->sourceRunIdentity : 0U;
    SurfaceTerrainCacheRevision revision{
        .sourceMatterRevision = planetaryMatterRevision != 0U ? planetaryMatterRevision : relief.sourceMatterRevision,
        .sourceCrustalSurfaceRevision =
            relief.planetaryCells ? relief.planetaryCells->sourceCrustalSurfaceRevision : 0U,
        .chartReanchorEpoch = chartReanchorEpoch,
        .reliefBaseRevision = relief.baseRevision,
        .sourceRunIdentity = relief.sourceRunIdentity != 0U ? relief.sourceRunIdentity : planetaryRunIdentity,
    };
    if (relief.liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get())) {
        revision.liveBolideLedgerRevision = std::max<std::uint64_t>(relief.liveBolideCraters->ledgerRevision, 1U);
        revision.liveBolideThermalBucketRevision = relief.liveBolideCraters->thermalBucketRevision;
    }
    if (relief.liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get())) {
        revision.liveSeismicLedgerRevision = std::max<std::uint64_t>(relief.liveSeismicEdits->ledgerRevision, 1U);
        revision.liveSeismicThermalBucketRevision = relief.liveSeismicEdits->thermalBucketRevision;
    }
    if (relief.localFlow && hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) && !relief.localFlow->ambientOnly &&
        relief.localFlow->fluidKind != SurfaceFlowFluidKind::Water) {
        revision.localFlowPatchRevision = std::max<std::uint64_t>(relief.localFlow->patchRevision, 1U);
    }
    if (relief.stratifiedContinuumCache && relief.stratifiedContinuumCache->hasAnyResidentActiveTile()) {
        revision.stratifiedContinuumRevision =
            std::max<std::uint64_t>(relief.stratifiedContinuumCache->mutationRevision(), 1U);
    }
    return revision;
}

[[nodiscard]] inline std::uint64_t computeSurfaceLiveOverlayRevisionHash(
    const SurfaceTerrainCacheRevision& cacheRevision, const SurfaceRelief& relief) noexcept {
    std::uint64_t hash = mixSurfaceRevisionHashWord(cacheRevision.reliefBaseRevision);
    const auto mixWord = [&](std::uint64_t value) noexcept {
        hash ^= mixSurfaceRevisionHashWord(value + hash);
    };
    mixWord(cacheRevision.sourceCrustalSurfaceRevision);
    mixWord(cacheRevision.liveBolideLedgerRevision);
    mixWord(cacheRevision.liveBolideThermalBucketRevision);
    mixWord(cacheRevision.liveSeismicLedgerRevision);
    mixWord(cacheRevision.liveSeismicThermalBucketRevision);
    mixWord(cacheRevision.stratifiedContinuumRevision);
    const bool useUniformAmbientShaderCooling = relief.localFlow &&
                                                hasValidLocalSurfaceFlowSnapshot(*relief.localFlow) &&
                                                relief.localFlow->useUniformAmbientShaderCooling;
    mixWord(useUniformAmbientShaderCooling ? 1U : 0U);
    return mixSurfaceRevisionHashWord(hash);
}

[[nodiscard]] inline std::pair<std::uint64_t, std::uint64_t> computeSurfaceCollisionRevisionPair(
    const SurfaceRelief* relief) noexcept {
    if (relief == nullptr) {
        return {0U, 0U};
    }
    const SurfaceTerrainCacheRevision cacheRevision = buildSurfaceTerrainCacheRevision(*relief, 0U);
    return {cacheRevision.sourceMatterRevision, computeSurfaceLiveOverlayRevisionHash(cacheRevision, *relief)};
}

} // namespace derivean::engine::surfaceExplorer
