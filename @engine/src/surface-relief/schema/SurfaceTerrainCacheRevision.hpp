#pragma once

#include <cstdint>
#include <utility>

namespace derivean::engine::surfaceExplorer {

struct SurfaceRelief;

[[nodiscard]] inline std::uint64_t mixSurfaceRevisionHashWord(std::uint64_t value) noexcept {
    value += 0x9e3779b97f4a7c15ULL;
    value = (value ^ (value >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27U)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31U);
}

// Shared eligibility gate for GPU Sparse SDF Band A and Band B/C planetary terrain rendering.
[[nodiscard]] bool isPlanetarySurfaceTerrainEligible(const SurfaceRelief* relief) noexcept;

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

[[nodiscard]] SurfaceTerrainCacheRevision buildSurfaceTerrainCacheRevision(const SurfaceRelief& relief,
                                                                           std::uint64_t chartReanchorEpoch) noexcept;

[[nodiscard]] std::uint64_t computeSurfaceLiveOverlayRevisionHash(const SurfaceTerrainCacheRevision& cacheRevision,
                                                                  const SurfaceRelief& relief) noexcept;

[[nodiscard]] std::pair<std::uint64_t, std::uint64_t> computeSurfaceCollisionRevisionPair(
    const SurfaceRelief* relief) noexcept;

} // namespace derivean::engine::surfaceExplorer
