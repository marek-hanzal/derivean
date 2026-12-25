#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"

#include "surface-relief/fn/ReadSurfaceColumnProperties.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>

namespace derivean::engine::surfaceExplorer {
namespace {

struct CachedAuthoritativeReliefEntry {
    std::weak_ptr<const void> columnsOwner;
    const void* columnsPointer = nullptr;
    std::uint64_t runIdentity = 0U;
    std::uint64_t planetSeed = 0U;
    std::uint64_t revision = 0U;
    bool hasImpactSpatialIndex = false;
    std::shared_ptr<const AuthoritativeCrustalReliefData> data;
};

struct AuthoritativeReliefCacheState {
    std::mutex mutex;
    std::array<CachedAuthoritativeReliefEntry, 2U> entries{};
    std::size_t nextSlot = 0U;
};

[[nodiscard]] AuthoritativeReliefCacheState& authoritativeReliefCache() {
    static AuthoritativeReliefCacheState state{};
    return state;
}

} // namespace

std::shared_ptr<const AuthoritativeCrustalReliefData> acquireAuthoritativeCrustalReliefData(
    const planetRun::Snapshot& snapshot, core::WorkQueue* workQueue, bool requireImpactSpatialIndex) {
    if (!hasValidSurfaceSnapshot(snapshot)) {
        return nullptr;
    }
    const auto& sharedColumns = snapshot.sample->columns;
    const void* columnsPointer = sharedColumns.get();
    const std::uint64_t runIdentity = snapshot.runIdentity;
    const std::uint64_t revision = sharedColumns->revision;
    const std::uint64_t seed = snapshot.planetSeed;

    auto& cache = authoritativeReliefCache();
    {
        std::scoped_lock lock(cache.mutex);
        for (const auto& entry : cache.entries) {
            if (entry.data && entry.columnsPointer == columnsPointer && !entry.columnsOwner.expired() &&
                entry.runIdentity == runIdentity && entry.revision == revision && entry.planetSeed == seed &&
                (!requireImpactSpatialIndex || entry.hasImpactSpatialIndex)) {
                return entry.data;
            }
        }
    }

    auto built = std::make_shared<const AuthoritativeCrustalReliefData>(
        buildAuthoritativeCrustalReliefData(snapshot, workQueue, requireImpactSpatialIndex));
    {
        std::scoped_lock lock(cache.mutex);
        // Upgrade an existing non-indexed entry in-place when spatial index is requested for the same revision.
        for (auto& entry : cache.entries) {
            if (entry.columnsPointer == columnsPointer && !entry.columnsOwner.expired() &&
                entry.runIdentity == runIdentity && entry.revision == revision && entry.planetSeed == seed) {
                if (!entry.hasImpactSpatialIndex || requireImpactSpatialIndex) {
                    entry.hasImpactSpatialIndex = requireImpactSpatialIndex;
                    entry.data = built;
                }
                return built;
            }
        }
        auto& slot = cache.entries[cache.nextSlot];
        cache.nextSlot = (cache.nextSlot + 1U) % cache.entries.size();
        slot = CachedAuthoritativeReliefEntry{
            .columnsOwner = sharedColumns,
            .columnsPointer = columnsPointer,
            .runIdentity = runIdentity,
            .planetSeed = seed,
            .revision = revision,
            .hasImpactSpatialIndex = requireImpactSpatialIndex,
            .data = built,
        };
    }
    return built;
}

} // namespace derivean::engine::surfaceExplorer
