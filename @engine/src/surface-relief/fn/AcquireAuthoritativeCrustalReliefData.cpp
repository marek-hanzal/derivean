#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"

#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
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
    double elapsedSeconds = 0.0;
    double meanSurfaceRadiusMeters = 0.0;
    bool hasImpactSpatialIndex = false;
    bool hasFullProcessRelief = false;
    std::weak_ptr<const AuthoritativeCrustalReliefData> data;
};

struct AuthoritativeReliefCacheState {
    std::mutex mutex;
    std::array<CachedAuthoritativeReliefEntry, 4U> entries{};
    std::size_t nextSlot = 0U;
};

[[nodiscard]] AuthoritativeReliefCacheState& authoritativeReliefCache() {
    static AuthoritativeReliefCacheState state{};
    return state;
}

[[nodiscard]] bool hasAnyCatalogCratersOrFluence(const simulation::crustalImpacts::ImpactCraterCatalog& catalog,
                                                 std::uint32_t cellCount) noexcept {
    if (!catalog.macroCraters.empty()) {
        return true;
    }
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (simulation::crustalImpacts::readCellMaximumActiveFluence(catalog, cellIndex) > 0.0) {
            return true;
        }
    }
    return false;
}

[[nodiscard]] bool matchesCacheKey(const CachedAuthoritativeReliefEntry& entry, const void* columnsPointer,
                                   std::uint64_t runIdentity, std::uint64_t planetSeed, std::uint64_t revision,
                                   double elapsedSeconds, double meanSurfaceRadiusMeters) noexcept {
    return entry.columnsPointer == columnsPointer && !entry.columnsOwner.expired() &&
           entry.runIdentity == runIdentity && entry.planetSeed == planetSeed && entry.revision == revision &&
           entry.elapsedSeconds == elapsedSeconds && entry.meanSurfaceRadiusMeters == meanSurfaceRadiusMeters;
}

[[nodiscard]] bool entrySatisfiesRequirements(const CachedAuthoritativeReliefEntry& entry,
                                              bool requireImpactSpatialIndex, bool requireFullProcessRelief) noexcept {
    return (!requireImpactSpatialIndex || entry.hasImpactSpatialIndex) &&
           (!requireFullProcessRelief || entry.hasFullProcessRelief);
}

} // namespace

std::shared_ptr<const AuthoritativeCrustalReliefData> acquireAuthoritativeCrustalReliefData(
    const planetRun::Snapshot& snapshot, core::WorkQueue* workQueue, bool requireImpactSpatialIndex,
    bool requireFullProcessRelief) {
    if (!hasValidSurfaceSnapshot(snapshot)) {
        return nullptr;
    }
    const auto& sharedColumns = snapshot.sample->columns;
    const void* columnsPointer = sharedColumns.get();
    const std::uint64_t runIdentity = snapshot.runIdentity;
    const std::uint64_t revision = sharedColumns->revision;
    const std::uint64_t seed = snapshot.planetSeed;
    const double elapsedSeconds = snapshot.sample ? snapshot.sample->time.elapsedSeconds.toDouble() : 0.0;
    const double meanSurfaceRadiusMeters = snapshot.reference.meanSurfaceRadiusMeters > 0.0
                                               ? snapshot.reference.meanSurfaceRadiusMeters
                                               : sharedColumns->parameters.referenceRadiusMeters;

    auto& cache = authoritativeReliefCache();
    {
        std::scoped_lock lock(cache.mutex);
        for (const auto& entry : cache.entries) {
            if (matchesCacheKey(entry, columnsPointer, runIdentity, seed, revision, elapsedSeconds,
                                meanSurfaceRadiusMeters) &&
                entrySatisfiesRequirements(entry, requireImpactSpatialIndex, requireFullProcessRelief)) {
                if (auto locked = entry.data.lock(); locked) {
                    return locked;
                }
            }
        }
    }

    auto built = std::make_shared<const AuthoritativeCrustalReliefData>(
        buildAuthoritativeCrustalReliefData(snapshot, workQueue, requireImpactSpatialIndex, requireFullProcessRelief));
    const bool effectiveHasImpactSpatialIndex =
        requireImpactSpatialIndex ||
        !hasAnyCatalogCratersOrFluence(sharedColumns->impactCraters, sharedColumns->columnCount());
    const bool effectiveHasFullProcessRelief = requireFullProcessRelief;
    {
        std::scoped_lock lock(cache.mutex);
        // Share an equal-or-stronger live entry if another thread published one concurrently.
        for (const auto& entry : cache.entries) {
            if (matchesCacheKey(entry, columnsPointer, runIdentity, seed, revision, elapsedSeconds,
                                meanSurfaceRadiusMeters) &&
                entrySatisfiesRequirements(entry, requireImpactSpatialIndex, requireFullProcessRelief)) {
                if (auto locked = entry.data.lock(); locked) {
                    return locked;
                }
            }
        }
        // Hold only weak references so stale PlanetColumns snapshots release immediately on run switch or world close.
        CachedAuthoritativeReliefEntry* targetSlot = nullptr;
        for (auto& entry : cache.entries) {
            if (entry.data.expired() || entry.columnsOwner.expired()) {
                entry = CachedAuthoritativeReliefEntry{};
                if (targetSlot == nullptr) {
                    targetSlot = &entry;
                }
                continue;
            }
            if (matchesCacheKey(entry, columnsPointer, runIdentity, seed, revision, elapsedSeconds,
                                meanSurfaceRadiusMeters) &&
                (effectiveHasImpactSpatialIndex || !entry.hasImpactSpatialIndex) &&
                (effectiveHasFullProcessRelief || !entry.hasFullProcessRelief)) {
                targetSlot = &entry;
            }
        }
        if (targetSlot == nullptr) {
            targetSlot = &cache.entries[cache.nextSlot];
            cache.nextSlot = (cache.nextSlot + 1U) % cache.entries.size();
        }
        *targetSlot = CachedAuthoritativeReliefEntry{
            .columnsOwner = sharedColumns,
            .columnsPointer = columnsPointer,
            .runIdentity = runIdentity,
            .planetSeed = seed,
            .revision = revision,
            .elapsedSeconds = elapsedSeconds,
            .meanSurfaceRadiusMeters = meanSurfaceRadiusMeters,
            .hasImpactSpatialIndex = effectiveHasImpactSpatialIndex,
            .hasFullProcessRelief = effectiveHasFullProcessRelief,
            .data = built,
        };
    }
    return built;
}

} // namespace derivean::engine::surfaceExplorer
