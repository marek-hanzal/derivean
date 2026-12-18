#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"

#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/ResolveSurfaceFlowNeighborhood.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include <algorithm>
#include <cstddef>
#include <map>
#include <set>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

struct DomainEvictionGroup {
    std::uint64_t latestAccessSequence = 0U;
    std::vector<WorldSurfaceFlowTileKey> memberKeys;
};

[[nodiscard]] double inferStorePlanetRadiusMeters(const PersistentSurfaceFlowStore& store,
                                                  double explicitRadiusMeters) noexcept {
    if (explicitRadiusMeters > 0.0) {
        return explicitRadiusMeters;
    }
    for (const auto& [tileKey, entry] : store.tiles) {
        static_cast<void>(tileKey);
        if (entry.patch.planetRadiusMeters > 0.0) {
            return entry.patch.planetRadiusMeters;
        }
    }
    return 6'371'000.0;
}

void pruneOrphanedSeamRecords(PersistentSurfaceFlowStore& store) {
    const auto tileExists = [&](const WorldSurfaceFlowTileKey& key) noexcept {
        return store.tiles.contains(key) || store.archivedTiles.contains(key);
    };
    // Decouple unconsumed physical seam flux obligations from temporary LRU tile cache eviction (H10):
    // never discard seam histories, cursors, or obligation records while any receiver still owes physical fluxes.
    std::set<WorldSurfaceFlowSeamKey> protectedObligationSeams;
    for (const auto& seamKey : store.deferredOuterSeamKeys) {
        if (seamHasUnconsumedPhysicalObligation(store, seamKey)) {
            protectedObligationSeams.insert(seamKey);
        }
    }
    const auto seamCanBePruned = [&](const WorldSurfaceFlowSeamKey& seamKey) noexcept {
        return !tileExists(seamKey.firstTileKey) && !tileExists(seamKey.secondTileKey) &&
               !protectedObligationSeams.contains(seamKey);
    };
    std::erase_if(store.seamEdgeDischargesSquareMetersPerSecond, [&](const auto& pair) noexcept {
        return seamCanBePruned(pair.first);
    });
    std::erase_if(store.seamFluxHistories, [&](const auto& pair) noexcept {
        return seamCanBePruned(pair.first);
    });
    std::erase_if(store.seamConsumerCursors, [&](const auto& pair) noexcept {
        return !tileExists(pair.first.first) && seamCanBePruned(pair.first.second);
    });
    std::erase_if(store.seamLastPhysicallyAppliedSubsteps, [&](const auto& pair) noexcept {
        return !tileExists(pair.first.receiverTileKey) && seamCanBePruned(pair.first.seamKey);
    });
    std::erase_if(store.deferredOuterSeamKeys, [&](const auto& seamKey) noexcept {
        return seamCanBePruned(seamKey);
    });
    std::erase_if(store.seamFirstMandatorySubsteps, [&](const auto& pair) noexcept {
        return seamCanBePruned(pair.first);
    });
    std::erase_if(store.seamPendingReceiverMasks, [&](const auto& pair) noexcept {
        return seamCanBePruned(pair.first);
    });
}

void enforceColdArchiveBudget(PersistentSurfaceFlowStore& store,
                              const WorldSurfaceFlowTileKey& protectedDomainIdentityKey, double planetRadiusMeters) {
    const std::size_t coldLimit = store.maximumArchivedTiles;
    if (store.archivedTiles.size() <= coldLimit) {
        return;
    }
    bool prunedAny = false;
    while (store.archivedTiles.size() > coldLimit) {
        std::map<WorldSurfaceFlowTileKey, DomainEvictionGroup> archivedDomains;
        for (const auto& [tileKey, archived] : store.archivedTiles) {
            const WorldSurfaceFlowTileKey domainIdentityKey = canonicalDomainIdentityKey(tileKey, planetRadiusMeters);
            auto& group = archivedDomains[domainIdentityKey];
            group.latestAccessSequence = std::max(group.latestAccessSequence, archived.lastAccessSequence);
            group.memberKeys.push_back(tileKey);
        }
        auto oldestDomain = archivedDomains.end();
        for (auto iterator = archivedDomains.begin(); iterator != archivedDomains.end(); ++iterator) {
            if (iterator->first == protectedDomainIdentityKey) {
                continue;
            }
            if (oldestDomain == archivedDomains.end() ||
                iterator->second.latestAccessSequence < oldestDomain->second.latestAccessSequence) {
                oldestDomain = iterator;
            }
        }
        if (oldestDomain == archivedDomains.end()) {
            break;
        }
        for (const auto& key : oldestDomain->second.memberKeys) {
            store.archivedTiles.erase(key);
            ++store.evictedArchivedTileCount;
        }
        prunedAny = true;
    }
    if (prunedAny) {
        pruneOrphanedSeamRecords(store);
    }
}

} // namespace

void evictAndArchiveOldestTilesAboveLimit(PersistentSurfaceFlowStore& store, bool targetActiveState, std::size_t limit,
                                          const WorldSurfaceFlowTileKey& protectedKey, double planetRadiusMeters) {
    const double radiusMeters = inferStorePlanetRadiusMeters(store, planetRadiusMeters);
    const WorldSurfaceFlowTileKey protectedDomainIdentityKey = canonicalDomainIdentityKey(protectedKey, radiusMeters);

    if (!targetActiveState) {
        while (true) {
            std::size_t matchingCount = 0U;
            auto oldestIterator = store.tiles.end();
            for (auto iterator = store.tiles.begin(); iterator != store.tiles.end(); ++iterator) {
                if (iterator->second.patch.hasActiveMobileFlow) {
                    continue;
                }
                ++matchingCount;
                if (iterator->first == protectedKey) {
                    continue;
                }
                if (oldestIterator == store.tiles.end() ||
                    iterator->second.lastAccessSequence < oldestIterator->second.lastAccessSequence) {
                    oldestIterator = iterator;
                }
            }
            if (matchingCount <= limit || oldestIterator == store.tiles.end()) {
                return;
            }
            store.tiles.erase(oldestIterator);
        }
    }

    std::set<WorldSurfaceFlowTileKey> protectedDomains{protectedDomainIdentityKey};
    if (store.activeTileKey) {
        if (const auto activeIterator = store.tiles.find(*store.activeTileKey); activeIterator != store.tiles.end()) {
            const auto& activePatch = activeIterator->second.patch;
            bool protectMooreWetNeighborDomains =
                !activePatch.hasActiveMobileFlow && activePatch.hasActiveNeighborhoodFlow;
            if (activePatch.hasActiveMobileFlow && activePatch.usesCubeFaceLattice) {
                const auto activeDomainKeys = resolveCanonicalDomainTileKeys(activePatch.tileKey, radiusMeters);
                std::size_t activeDomainWetCount = 0U;
                for (const auto& memberKey : activeDomainKeys) {
                    if (const auto memberIterator = store.tiles.find(memberKey);
                        memberIterator != store.tiles.end() && memberIterator->second.patch.hasActiveMobileFlow) {
                        ++activeDomainWetCount;
                    }
                }
                protectMooreWetNeighborDomains =
                    isLocalizedFluidPatchRegion(activePatch, activeDomainKeys, activeDomainWetCount);
            }
            if (protectMooreWetNeighborDomains) {
                for (const auto& neighborKey : collectMooreNeighborhoodTileKeys(*store.activeTileKey, radiusMeters)) {
                    if (const auto neighborIterator = store.tiles.find(neighborKey);
                        neighborIterator != store.tiles.end() && neighborIterator->second.patch.hasActiveMobileFlow) {
                        protectedDomains.insert(canonicalDomainIdentityKey(neighborKey, radiusMeters));
                    }
                }
            }
        }
    }

    while (true) {
        std::size_t activeTileCount = 0U;
        std::map<WorldSurfaceFlowTileKey, DomainEvictionGroup> hotDomains;
        for (const auto& [tileKey, entry] : store.tiles) {
            if (!entry.patch.hasActiveMobileFlow) {
                continue;
            }
            ++activeTileCount;
            const WorldSurfaceFlowTileKey domainIdentityKey = canonicalDomainIdentityKey(tileKey, radiusMeters);
            auto& group = hotDomains[domainIdentityKey];
            group.latestAccessSequence = std::max(group.latestAccessSequence, entry.lastAccessSequence);
            group.memberKeys.push_back(tileKey);
        }
        if (activeTileCount <= limit) {
            break;
        }
        auto oldestDomain = hotDomains.end();
        for (auto iterator = hotDomains.begin(); iterator != hotDomains.end(); ++iterator) {
            if (protectedDomains.contains(iterator->first)) {
                continue;
            }
            if (oldestDomain == hotDomains.end() ||
                iterator->second.latestAccessSequence < oldestDomain->second.latestAccessSequence) {
                oldestDomain = iterator;
            }
        }
        if (oldestDomain == hotDomains.end()) {
            break;
        }
        for (const auto& memberKey : oldestDomain->second.memberKeys) {
            const auto iterator = store.tiles.find(memberKey);
            if (iterator == store.tiles.end()) {
                continue;
            }
            store.tileLastKnownCompletedSubsteps[memberKey] = std::max(
                store.tileLastKnownCompletedSubsteps[memberKey], iterator->second.patch.completedCanonicalSubsteps);
            store.archivedTiles[memberKey] =
                archiveLocalSurfaceFlowPatch(iterator->second.patch, iterator->second.lastAccessSequence, &store);
            ++store.evictedActiveTileCount;
            store.tiles.erase(iterator);
        }
    }
    enforceColdArchiveBudget(store, protectedDomainIdentityKey, radiusMeters);
}

} // namespace derivean::engine::surfaceFlowPatch
