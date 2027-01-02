#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"

#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include <algorithm>
#include <cstddef>
#include <span>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {

std::expected<ArchivedSurfaceFlowDomainBundle, std::string> archivePreparedSurfaceFlowDomainIntoStore(
    PersistentSurfaceFlowStore& store, const PreparedSurfaceFlowDomain& preparedDomain) {
    // Phase 1: Validate session compatibility and stage ALL seam-history merges BEFORE mutating store (H06).
    if (preparedDomain.activeTileKey.sourceRunIdentity != 0U &&
        (store.sourceRunIdentity != preparedDomain.activeTileKey.sourceRunIdentity ||
         store.sourceMatterRevision != preparedDomain.activeTileKey.sourceMatterRevision)) {
        return std::unexpected("Prepared surface-flow domain belongs to a stale planet session");
    }
    auto stagedSeamHistories = stageValidatedSeamFluxHistoryMerges(store, preparedDomain.seamFluxHistories);
    if (!stagedSeamHistories) {
        return std::unexpected(std::move(stagedSeamHistories.error()));
    }

    // Phase 2: Commit validated archives, discharges, seam histories (sharing immutable sealed pages), and metadata.
    ArchivedSurfaceFlowDomainBundle bundle{};
    bundle.enableAstronomicalForcing = store.enableAstronomicalForcing;
    bundle.initializeWithAmbientOceanWaves = store.initializeWithAmbientOceanWaves;
    for (const auto& tile : preparedDomain.tiles) {
        store.tileLastKnownCompletedSubsteps[tile.tileKey] =
            std::max(store.tileLastKnownCompletedSubsteps[tile.tileKey], tile.completedCanonicalSubsteps);
        bundle.seamObligations.tileLastKnownCompletedSubsteps[tile.tileKey] = tile.completedCanonicalSubsteps;
        if (tile.hasActiveMobileFlow) {
            auto archived = archiveLocalSurfaceFlowPatch(tile, store.nextAccessSequence, &store);
            for (const auto& [applicationKey, appliedSubstep] :
                 preparedDomain.seamObligations.seamLastPhysicallyAppliedSubsteps) {
                if (applicationKey.receiverTileKey == tile.tileKey && appliedSubstep > 0U) {
                    archived.seamLastPhysicallyAppliedSubsteps[applicationKey.seamKey] =
                        std::min(appliedSubstep, tile.completedCanonicalSubsteps);
                }
            }
            store.archivedTiles[tile.tileKey] = archived;
            bundle.archivedTiles.emplace(tile.tileKey, std::move(archived));
        }
    }
    for (const auto& [seamKey, discharges] : preparedDomain.seamEdgeDischargesSquareMetersPerSecond) {
        store.seamEdgeDischargesSquareMetersPerSecond[seamKey] = discharges;
        bundle.seamEdgeDischargesSquareMetersPerSecond.emplace(seamKey, discharges);
    }
    for (auto& [seamKey, stagedHistory] : *stagedSeamHistories) {
        auto [iterator, inserted] = store.seamFluxHistories.insert_or_assign(seamKey, std::move(stagedHistory));
        static_cast<void>(inserted);
        // Copy shares immutable sealed pages read-only in O(pages) with zero record deep copy (H10).
        bundle.seamFluxHistories.emplace(seamKey, iterator->second);
    }
    mergeDeferredSeamMetadataIntoStore(store, preparedDomain.seamObligations);
    bundle.seamObligations.deferredOuterSeamKeys = preparedDomain.seamObligations.deferredOuterSeamKeys;
    bundle.seamObligations.seamFirstMandatorySubsteps = preparedDomain.seamObligations.seamFirstMandatorySubsteps;
    bundle.seamObligations.seamPendingReceiverMasks = preparedDomain.seamObligations.seamPendingReceiverMasks;
    bundle.seamObligations.seamLastPhysicallyAppliedSubsteps =
        preparedDomain.seamObligations.seamLastPhysicallyAppliedSubsteps;
    return bundle;
}

ArchivedSurfaceFlowDomainBundle extractArchivedSurfaceFlowDomainBundle(const PersistentSurfaceFlowStore& store,
                                                                       const WorldSurfaceFlowTileKey& targetKey,
                                                                       double planetRadiusMeters) {
    ArchivedSurfaceFlowDomainBundle bundle{};
    bundle.enableAstronomicalForcing = store.enableAstronomicalForcing;
    bundle.initializeWithAmbientOceanWaves = store.initializeWithAmbientOceanWaves;
    const FixedSurfaceFlowTileKeyBuffer domainKeyBuffer =
        resolveCanonicalDomainTileKeysFixed(targetKey, planetRadiusMeters);
    const std::span<const WorldSurfaceFlowTileKey> domainKeys = domainKeyBuffer.span();
    for (const auto& memberKey : domainKeys) {
        if (const auto hotIterator = store.tiles.find(memberKey); hotIterator != store.tiles.end()) {
            bundle.seamObligations.tileLastKnownCompletedSubsteps[memberKey] =
                hotIterator->second.patch.completedCanonicalSubsteps;
            if (hotIterator->second.patch.hasActiveMobileFlow) {
                bundle.archivedTiles.emplace(
                    memberKey, archiveLocalSurfaceFlowPatch(hotIterator->second.patch,
                                                            hotIterator->second.lastAccessSequence, &store));
            }
        } else if (const auto coldIterator = store.archivedTiles.find(memberKey);
                   coldIterator != store.archivedTiles.end()) {
            bundle.seamObligations.tileLastKnownCompletedSubsteps[memberKey] =
                coldIterator->second.completedCanonicalSubsteps;
            bundle.archivedTiles.emplace(memberKey, coldIterator->second);
        }
    }
    for (std::size_t firstIndex = 0U; firstIndex < domainKeys.size(); ++firstIndex) {
        for (std::size_t secondIndex = firstIndex + 1U; secondIndex < domainKeys.size(); ++secondIndex) {
            const WorldSurfaceFlowSeamKey seamKey{
                .firstTileKey = domainKeys[firstIndex],
                .secondTileKey = domainKeys[secondIndex],
            };
            if (const auto dischargeIterator = store.seamEdgeDischargesSquareMetersPerSecond.find(seamKey);
                dischargeIterator != store.seamEdgeDischargesSquareMetersPerSecond.end()) {
                bundle.seamEdgeDischargesSquareMetersPerSecond.emplace(seamKey, dischargeIterator->second);
            }
            if (const auto historyIterator = store.seamFluxHistories.find(seamKey);
                historyIterator != store.seamFluxHistories.end()) {
                // O(pages) immutable sealed-page sharing (zero full-channel deep copy).
                bundle.seamFluxHistories.emplace(seamKey, historyIterator->second);
            }
        }
    }
    const auto containsDomainKey = [domainKeys](const WorldSurfaceFlowTileKey& candidateKey) noexcept {
        return std::binary_search(domainKeys.begin(), domainKeys.end(), candidateKey);
    };
    for (const auto& seamKey : store.deferredOuterSeamKeys) {
        if (!containsDomainKey(seamKey.firstTileKey) && !containsDomainKey(seamKey.secondTileKey)) {
            continue;
        }
        bundle.seamObligations.deferredOuterSeamKeys.insert(seamKey);
        if (const auto historyIterator = store.seamFluxHistories.find(seamKey);
            historyIterator != store.seamFluxHistories.end()) {
            bundle.seamFluxHistories.try_emplace(seamKey, historyIterator->second);
        }
        if (const auto mandatoryIterator = store.seamFirstMandatorySubsteps.find(seamKey);
            mandatoryIterator != store.seamFirstMandatorySubsteps.end()) {
            bundle.seamObligations.seamFirstMandatorySubsteps.emplace(seamKey, mandatoryIterator->second);
        }
        if (const auto maskIterator = store.seamPendingReceiverMasks.find(seamKey);
            maskIterator != store.seamPendingReceiverMasks.end()) {
            bundle.seamObligations.seamPendingReceiverMasks.emplace(seamKey, maskIterator->second);
        }
        for (const WorldSurfaceFlowTileKey& endpointKey : {seamKey.firstTileKey, seamKey.secondTileKey}) {
            if (const auto knownIterator = store.tileLastKnownCompletedSubsteps.find(endpointKey);
                knownIterator != store.tileLastKnownCompletedSubsteps.end()) {
                bundle.seamObligations.tileLastKnownCompletedSubsteps[endpointKey] = knownIterator->second;
            }
            const SurfaceFlowSeamApplicationKey applicationKey{
                .sourceRunIdentity = store.sourceRunIdentity,
                .sourceMatterRevision = store.sourceMatterRevision,
                .receiverTileKey = endpointKey,
                .seamKey = seamKey,
            };
            if (const auto applyIterator = store.seamLastPhysicallyAppliedSubsteps.find(applicationKey);
                applyIterator != store.seamLastPhysicallyAppliedSubsteps.end()) {
                bundle.seamObligations.seamLastPhysicallyAppliedSubsteps.emplace(applicationKey, applyIterator->second);
            }
        }
    }
    return bundle;
}

} // namespace derivean::engine::surfaceFlowPatch
