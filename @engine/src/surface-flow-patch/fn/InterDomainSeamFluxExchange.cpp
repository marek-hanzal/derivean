#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"

#include <cstdint>
#include <format>

namespace derivean::engine::surfaceFlowPatch {

std::uint64_t resolveKnownCompletedSubstepsForTile(const PersistentSurfaceFlowStore& store,
                                                   const WorldSurfaceFlowTileKey& tileKey) noexcept {
    if (const auto hotIterator = store.tiles.find(tileKey); hotIterator != store.tiles.end()) {
        return hotIterator->second.patch.completedCanonicalSubsteps;
    }
    if (const auto coldIterator = store.archivedTiles.find(tileKey); coldIterator != store.archivedTiles.end()) {
        return coldIterator->second.completedCanonicalSubsteps;
    }
    if (const auto knownIterator = store.tileLastKnownCompletedSubsteps.find(tileKey);
        knownIterator != store.tileLastKnownCompletedSubsteps.end()) {
        return knownIterator->second;
    }
    return 0U;
}

SeamFluxLookupResult lookupSeamFluxRecordWithCursor(const PersistentSurfaceFlowStore& store,
                                                    const WorldSurfaceFlowSeamKey& seamKey,
                                                    std::uint64_t canonicalSubstepIndex,
                                                    simulation::history::HistoryConsumerCursor& cursor,
                                                    std::uint64_t expectedProducerCompletedSubsteps,
                                                    std::uint64_t minimumRequiredSubstep) {
    const auto iterator = store.seamFluxHistories.find(seamKey);
    const bool hasSeamHistory = iterator != store.seamFluxHistories.end() && iterator->second.publishedCount() > 0U;
    const bool seamExpected = store.deferredOuterSeamKeys.contains(seamKey) ||
                              (minimumRequiredSubstep > 0U && canonicalSubstepIndex >= minimumRequiredSubstep);

    if (!hasSeamHistory) {
        if (!seamExpected) {
            return SeamFluxLookupResult{.status = SeamFluxLookupStatus::NoExpectedFlux};
        }
        if (expectedProducerCompletedSubsteps >= canonicalSubstepIndex) {
            return SeamFluxLookupResult{
                .status = SeamFluxLookupStatus::CoverageError,
                .errorMessage =
                    std::format("Deferred outer-seam flux history is empty at canonical substep {} (producer at {})",
                                canonicalSubstepIndex, expectedProducerCompletedSubsteps),
            };
        }
        return SeamFluxLookupResult{.status = SeamFluxLookupStatus::PendingFlux};
    }

    const auto& channel = iterator->second;
    const SurfaceFlowSeamFluxView matchedFlux = channel.lookupSubstepWithCursor(canonicalSubstepIndex, cursor);
    if (matchedFlux.valid()) {
        return SeamFluxLookupResult{
            .status = matchedFlux.isExplicitZero ? SeamFluxLookupStatus::ExplicitZeroFlux
                                                 : SeamFluxLookupStatus::AvailableFlux,
            .flux = matchedFlux,
        };
    }

    const std::uint64_t earliestSubstep = channel.firstCanonicalSubstep();
    const std::uint64_t latestSubstep = channel.lastCanonicalSubstep();
    if (canonicalSubstepIndex > latestSubstep) {
        if (expectedProducerCompletedSubsteps >= canonicalSubstepIndex) {
            return SeamFluxLookupResult{
                .status = SeamFluxLookupStatus::CoverageError,
                .errorMessage = std::format(
                    "Surface-flow seam flux history ends at substep {} before expected substep {} (producer at {})",
                    latestSubstep, canonicalSubstepIndex, expectedProducerCompletedSubsteps),
            };
        }
        return SeamFluxLookupResult{.status = SeamFluxLookupStatus::PendingFlux};
    }
    if (canonicalSubstepIndex > earliestSubstep && canonicalSubstepIndex < latestSubstep) {
        return SeamFluxLookupResult{
            .status = SeamFluxLookupStatus::CoverageError,
            .errorMessage =
                std::format("Surface-flow seam flux history has missing gap at canonical substep {} within [{}, {}]",
                            canonicalSubstepIndex, earliestSubstep, latestSubstep),
        };
    }
    if (minimumRequiredSubstep > 0U && canonicalSubstepIndex >= minimumRequiredSubstep &&
        canonicalSubstepIndex < earliestSubstep) {
        return SeamFluxLookupResult{
            .status = SeamFluxLookupStatus::CoverageError,
            .errorMessage = std::format("Surface-flow seam flux history starts at substep {} after required substep {}",
                                        earliestSubstep, canonicalSubstepIndex),
        };
    }
    return SeamFluxLookupResult{.status = SeamFluxLookupStatus::NoExpectedFlux};
}

bool seamHasUnconsumedPhysicalObligation(const PersistentSurfaceFlowStore& store,
                                         const WorldSurfaceFlowSeamKey& seamKey) noexcept {
    if (!store.deferredOuterSeamKeys.contains(seamKey)) {
        return false;
    }
    const auto historyIterator = store.seamFluxHistories.find(seamKey);
    if (historyIterator == store.seamFluxHistories.end() || historyIterator->second.empty()) {
        return false;
    }
    const std::uint64_t latestSubstep = historyIterator->second.lastCanonicalSubstep();
    if (latestSubstep == 0U) {
        return false;
    }
    const auto maskIterator = store.seamPendingReceiverMasks.find(seamKey);
    const std::uint8_t receiverMask =
        maskIterator != store.seamPendingReceiverMasks.end() ? maskIterator->second : static_cast<std::uint8_t>(0x3U);
    const auto endpointAppliedUpToLatest = [&](const WorldSurfaceFlowTileKey& endpointKey) noexcept {
        const SurfaceFlowSeamApplicationKey applicationKey{
            .sourceRunIdentity = store.sourceRunIdentity,
            .sourceMatterRevision = store.sourceMatterRevision,
            .receiverTileKey = endpointKey,
            .seamKey = seamKey,
        };
        const auto applyIterator = store.seamLastPhysicallyAppliedSubsteps.find(applicationKey);
        return applyIterator != store.seamLastPhysicallyAppliedSubsteps.end() && applyIterator->second >= latestSubstep;
    };
    if ((receiverMask & 0x1U) != 0U && !endpointAppliedUpToLatest(seamKey.firstTileKey)) {
        return true;
    }
    if ((receiverMask & 0x2U) != 0U && !endpointAppliedUpToLatest(seamKey.secondTileKey)) {
        return true;
    }
    return false;
}

} // namespace derivean::engine::surfaceFlowPatch
