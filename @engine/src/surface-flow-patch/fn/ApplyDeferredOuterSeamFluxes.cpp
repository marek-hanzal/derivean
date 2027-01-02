#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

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

std::expected<void, std::string> applyCommittedDeferredOuterSeamFluxesForSubstep(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const CoupledSurfaceFlowDomainLayout& layout, const simulation::surfaceFlow::SurfaceFlowGraph& coupledGraph,
    simulation::surfaceFlow::SurfaceFlowState& coupledState, std::span<double> coupledSkinTemperaturesKelvin,
    std::uint64_t runningCanonicalSubstep, std::span<std::uint8_t> tileConsumedBorderMasksOut,
    std::span<double> tileDeferredBoundaryVolumesOut,
    std::map<SurfaceFlowSeamApplicationKey, std::uint64_t>* stagedPhysicalApplySubsteps,
    std::span<std::uint8_t> tileReceivedExternalInputOut) {
    const std::size_t tileCount = coupledTiles.size();
    std::ranges::fill(tileConsumedBorderMasksOut, static_cast<std::uint8_t>(0U));
    std::ranges::fill(tileDeferredBoundaryVolumesOut, 0.0);
    if (!tileReceivedExternalInputOut.empty()) {
        std::ranges::fill(tileReceivedExternalInputOut, static_cast<std::uint8_t>(0U));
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
    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto pendingApplications = frameArena::makeArenaVector<ValidatedSeamApplication>(scratchArena, 8U);
    auto alreadyAppliedBorderMasks = frameArena::makeFilledArenaVector<std::uint8_t>(scratchArena, tileCount, 0U);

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
    auto tileDeferredVolumeSums = frameArena::makeFilledArenaVector<world::CompensatedSum>(scratchArena, tileCount);
    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        tileConsumedBorderMasksOut[tileIndex] |= alreadyAppliedBorderMasks[tileIndex];
    }
    for (const ValidatedSeamApplication& application : pendingApplications) {
        const std::size_t cellOffset = application.tileIndex * layout.cellsPerTile;
        tileConsumedBorderMasksOut[application.tileIndex] |= application.borderBit;
        if (!tileReceivedExternalInputOut.empty()) {
            tileReceivedExternalInputOut[application.tileIndex] = 1U;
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
