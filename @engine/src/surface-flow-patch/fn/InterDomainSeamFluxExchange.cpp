// Cohesive inter-domain seam flux lookup, single-apply consumption, and obligation tracking (~250 lines):
// strictly separates read cursors from physical application watermarks per (run, revision, receiverTile, seam)
// and validates all affected seams and flux arrays before mutating any cell state.
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

using namespace simulation::surfaceFlow;

constexpr std::array<TileBorderSide, 4> allCardinalBorders{
    TileBorderSide::West,
    TileBorderSide::East,
    TileBorderSide::North,
    TileBorderSide::South,
};

[[nodiscard]] bool borderHasActiveOpenWetCells(const LocalSurfaceFlowPatch& tile, TileBorderSide borderSide) noexcept {
    const std::uint32_t side = tile.gridSideCells;
    for (std::uint32_t slot = 0U; slot < side; ++slot) {
        std::uint32_t row = 0U;
        std::uint32_t column = 0U;
        borderCellRowColumn(borderSide, slot, side, row, column);
        const std::size_t localIndex = static_cast<std::size_t>(row) * side + column;
        if (tile.cellOpenBoundaryMask[localIndex] != 0U ||
            tile.state.cells[localIndex].mobileDepthMeters > tile.solverConfiguration.wettingThresholdMeters) {
            return true;
        }
    }
    return false;
}

[[nodiscard]] std::uint64_t readLastPhysicallyAppliedSubstep(
    const PersistentSurfaceFlowStore& store,
    const std::map<SurfaceFlowSeamApplicationKey, std::uint64_t>* stagedPhysicalApplySubsteps,
    const SurfaceFlowSeamApplicationKey& applicationKey) noexcept {
    if (stagedPhysicalApplySubsteps != nullptr) {
        if (const auto stagedIterator = stagedPhysicalApplySubsteps->find(applicationKey);
            stagedIterator != stagedPhysicalApplySubsteps->end()) {
            return stagedIterator->second;
        }
    }
    if (const auto committedIterator = store.seamLastPhysicallyAppliedSubsteps.find(applicationKey);
        committedIterator != store.seamLastPhysicallyAppliedSubsteps.end()) {
        return committedIterator->second;
    }
    return 0U;
}

[[nodiscard]] bool validateFiniteSeamFluxView(const SurfaceFlowSeamFluxView& flux, std::uint32_t side) noexcept {
    if (!flux.valid() || flux.edgeSlotCount != side) {
        return false;
    }
    if (flux.isExplicitZero) {
        return true;
    }
    for (std::uint32_t slot = 0U; slot < side; ++slot) {
        if (!std::isfinite(flux.edgeVolumeFluxesCubicMeters[slot]) ||
            !std::isfinite(flux.edgeMassFluxesKilograms[slot]) ||
            !std::isfinite(flux.edgeBulkEnthalpyFluxesJoules[slot]) ||
            !std::isfinite(flux.edgeSkinEnthalpyFluxesJoules[slot])) {
            return false;
        }
    }
    return true;
}

} // namespace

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

std::expected<void, std::string> applyCommittedDeferredOuterSeamFluxesForSubstep(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const CoupledSurfaceFlowDomainLayout& layout, const SurfaceFlowGraph& coupledGraph, SurfaceFlowState& coupledState,
    std::span<double> coupledSkinTemperaturesKelvin, std::uint64_t runningCanonicalSubstep,
    std::vector<std::uint8_t>& tileConsumedBorderMasksOut, std::vector<double>& tileDeferredBoundaryVolumesOut,
    std::map<SurfaceFlowSeamApplicationKey, std::uint64_t>* stagedPhysicalApplySubsteps,
    std::vector<std::uint8_t>* tileReceivedExternalInputOut) {
    const std::size_t tileCount = coupledTiles.size();
    tileConsumedBorderMasksOut.assign(tileCount, 0U);
    tileDeferredBoundaryVolumesOut.assign(tileCount, 0.0);
    if (tileReceivedExternalInputOut != nullptr) {
        tileReceivedExternalInputOut->assign(tileCount, 0U);
    }
    if (store.deferredOuterSeamKeys.empty() || tileCount == 0U || runningCanonicalSubstep == 0U) {
        return {};
    }

    struct ValidatedSeamApplication {
        std::size_t tileIndex = 0U;
        TileBorderSide borderSide = TileBorderSide::West;
        std::uint8_t borderBit = 0U;
        SurfaceFlowSeamApplicationKey applicationKey{};
        SurfaceFlowSeamFluxView flux{};
        WorldSurfaceFlowSeamDescriptor descriptor{};
        bool isSecondSide = false;
    };

    const std::uint32_t side = layout.gridSideCells;
    const double radiusMeters = coupledTiles.front()->planetRadiusMeters;
    const double tileStrideMeters = static_cast<double>(side) * coupledTiles.front()->cellSpacingMeters;
    std::vector<ValidatedSeamApplication> pendingApplications;
    std::vector<std::uint8_t> alreadyAppliedBorderMasks(tileCount, 0U);

    // Phase 1: Validate all active deferred outer seams, producer coverage, and flux arrays before mutating any state.
    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        const auto& tile = *coupledTiles[tileIndex];
        if (!tile.usesCubeFaceLattice) {
            continue;
        }
        for (const TileBorderSide borderSide : allCardinalBorders) {
            const std::uint8_t borderBit = tileBorderMaskBit(borderSide);
            if ((layout.tileCoupledBorderMasks[tileIndex] & borderBit) != 0U ||
                (tile.impermeableBorderMask & borderBit) != 0U || !borderHasActiveOpenWetCells(tile, borderSide)) {
                continue;
            }
            const WorldSurfaceFlowTileKey neighborKey =
                resolveCardinalNeighborTileKey(tile.tileKey, borderSide, radiusMeters, tileStrideMeters);
            const WorldSurfaceFlowTileKey firstKey = (tile.tileKey < neighborKey) ? tile.tileKey : neighborKey;
            const WorldSurfaceFlowTileKey secondKey = (tile.tileKey < neighborKey) ? neighborKey : tile.tileKey;
            const WorldSurfaceFlowSeamKey seamKey{firstKey, secondKey};
            if (!store.deferredOuterSeamKeys.contains(seamKey)) {
                continue;
            }

            const SurfaceFlowSeamApplicationKey applicationKey{
                .sourceRunIdentity = store.sourceRunIdentity,
                .sourceMatterRevision = store.sourceMatterRevision,
                .receiverTileKey = tile.tileKey,
                .seamKey = seamKey,
            };
            const std::uint64_t lastPhysicallyAppliedSubstep =
                readLastPhysicallyAppliedSubstep(store, stagedPhysicalApplySubsteps, applicationKey);
            if (runningCanonicalSubstep <= lastPhysicallyAppliedSubstep) {
                alreadyAppliedBorderMasks[tileIndex] |= borderBit;
                continue;
            }

            const std::uint64_t producerCompletedSubsteps = resolveKnownCompletedSubstepsForTile(store, neighborKey);
            const auto mandatoryIterator = store.seamFirstMandatorySubsteps.find(seamKey);
            const std::uint64_t minimumRequiredSubstep =
                mandatoryIterator != store.seamFirstMandatorySubsteps.end() ? mandatoryIterator->second : 0U;
            auto& readCursor = store.seamConsumerCursors[{tile.tileKey, seamKey}];
            const SeamFluxLookupResult lookup = lookupSeamFluxRecordWithCursor(
                store, seamKey, runningCanonicalSubstep, readCursor, producerCompletedSubsteps, minimumRequiredSubstep);
            if (lookup.status == SeamFluxLookupStatus::CoverageError) {
                return std::unexpected(lookup.errorMessage);
            }
            if (lookup.status == SeamFluxLookupStatus::NoExpectedFlux ||
                lookup.status == SeamFluxLookupStatus::PendingFlux) {
                continue;
            }
            if (!validateFiniteSeamFluxView(lookup.flux, side)) {
                return std::unexpected(
                    std::format("Malformed or non-finite surface-flow seam flux record at canonical substep {}",
                                runningCanonicalSubstep));
            }
            const auto descriptor =
                resolveSharedTileSeamDescriptor(firstKey, secondKey, radiusMeters, tileStrideMeters);
            if (!descriptor) {
                continue;
            }
            pendingApplications.push_back(ValidatedSeamApplication{
                .tileIndex = tileIndex,
                .borderSide = borderSide,
                .borderBit = borderBit,
                .applicationKey = applicationKey,
                .flux = lookup.flux,
                .descriptor = *descriptor,
                .isSecondSide = (tile.tileKey == secondKey),
            });
        }
    }

    // Phase 2: Commit validated physical fluxes and advance physical application watermarks atomically.
    std::vector<world::CompensatedSum> tileDeferredVolumeSums(tileCount);
    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        tileConsumedBorderMasksOut[tileIndex] |= alreadyAppliedBorderMasks[tileIndex];
    }
    for (const ValidatedSeamApplication& application : pendingApplications) {
        const std::size_t cellOffset = application.tileIndex * layout.cellsPerTile;
        tileConsumedBorderMasksOut[application.tileIndex] |= application.borderBit;
        if (tileReceivedExternalInputOut != nullptr) {
            (*tileReceivedExternalInputOut)[application.tileIndex] = 1U;
        } else {
            coupledTiles[application.tileIndex]->hasExternalPhysicalInput = true;
        }
        if (!application.flux.isExplicitZero) {
            const double directionSign = application.isSecondSide ? 1.0 : -1.0;
            const bool reverseSlots = application.isSecondSide && application.descriptor.reverseSecondTileSlotOrder;
            for (std::uint32_t slot = 0U; slot < side; ++slot) {
                const std::uint32_t tileSlot = reverseSlots ? (side - 1U - slot) : slot;
                std::uint32_t row = 0U;
                std::uint32_t column = 0U;
                borderCellRowColumn(application.borderSide, tileSlot, side, row, column);
                const std::size_t globalIndex = cellOffset + static_cast<std::size_t>(row) * side + column;
                auto& cell = coupledState.cells[globalIndex];
                const double area = coupledGraph.cellAreasSquareMeters[globalIndex];
                const double deltaVolume = directionSign * application.flux.edgeVolumeFluxesCubicMeters[slot];
                const double deltaMass = directionSign * application.flux.edgeMassFluxesKilograms[slot];
                const double deltaBulkEnthalpy = directionSign * application.flux.edgeBulkEnthalpyFluxesJoules[slot];
                const double deltaSkinEnthalpy = directionSign * application.flux.edgeSkinEnthalpyFluxesJoules[slot];
                world::accumulate(tileDeferredVolumeSums[application.tileIndex], deltaVolume);

                applyConservativeSeamFluxDeltaToCell(cell, area, &coupledSkinTemperaturesKelvin[globalIndex],
                                                     deltaVolume, deltaMass, deltaBulkEnthalpy, deltaSkinEnthalpy);
            }
        }
        if (stagedPhysicalApplySubsteps != nullptr) {
            (*stagedPhysicalApplySubsteps)[application.applicationKey] = runningCanonicalSubstep;
        } else {
            store.seamLastPhysicallyAppliedSubsteps[application.applicationKey] = runningCanonicalSubstep;
        }
    }
    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        tileDeferredBoundaryVolumesOut[tileIndex] = world::combined(tileDeferredVolumeSums[tileIndex]);
    }
    return {};
}

} // namespace derivean::engine::surfaceFlowPatch
