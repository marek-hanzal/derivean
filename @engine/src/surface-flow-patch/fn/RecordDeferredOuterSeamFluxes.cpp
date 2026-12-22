#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"

#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/CommitSeamFluxHistoryBatch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <map>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {
namespace {

constexpr std::array<TileBorderSide, 4> allCardinalBorders{
    TileBorderSide::West,
    TileBorderSide::East,
    TileBorderSide::North,
    TileBorderSide::South,
};

} // namespace

std::expected<void, std::string> appendSeamFluxRecordChecked(SurfaceFlowSeamFluxHistoryChannel& channel,
                                                             const SurfaceFlowSeamFluxRecord& record) {
    return channel.appendChecked(record);
}

std::expected<void, std::string> mergeSeamFluxHistoryChannel(SurfaceFlowSeamFluxHistoryChannel& destination,
                                                             const SurfaceFlowSeamFluxHistoryChannel& source) {
    return destination.mergeFrom(source);
}

std::expected<std::map<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxHistoryChannel>, std::string>
stageValidatedSeamFluxHistoryMerges(
    const PersistentSurfaceFlowStore& store,
    const std::map<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxHistoryChannel>& incomingHistories) {
    std::map<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxHistoryChannel> stagedHistories;
    for (const auto& [seamKey, incomingChannel] : incomingHistories) {
        if (incomingChannel.sourceRunIdentity() != 0U && store.sourceRunIdentity != 0U &&
            incomingChannel.sourceRunIdentity() != store.sourceRunIdentity) {
            return std::unexpected("Incoming surface-flow seam flux history belongs to a stale planet run");
        }
        if (incomingChannel.sourceMatterRevision() != 0U && store.sourceMatterRevision != 0U &&
            incomingChannel.sourceMatterRevision() != store.sourceMatterRevision) {
            return std::unexpected("Incoming surface-flow seam flux history belongs to a stale matter revision");
        }
        const auto existingIterator = store.seamFluxHistories.find(seamKey);
        if (existingIterator == store.seamFluxHistories.end()) {
            SurfaceFlowSeamFluxHistoryChannel staged(incomingChannel);
            if (staged.sourceRunIdentity() == 0U && store.sourceRunIdentity != 0U) {
                staged.setSessionIdentity(store.sourceRunIdentity, store.sourceMatterRevision);
            }
            stagedHistories.emplace(seamKey, std::move(staged));
        } else {
            SurfaceFlowSeamFluxHistoryChannel staged(existingIterator->second);
            if (staged.sourceRunIdentity() == 0U && store.sourceRunIdentity != 0U) {
                staged.setSessionIdentity(store.sourceRunIdentity, store.sourceMatterRevision);
            }
            if (auto merged = staged.mergeFrom(incomingChannel); !merged) {
                return std::unexpected(std::move(merged.error()));
            }
            stagedHistories.emplace(seamKey, std::move(staged));
        }
    }
    return stagedHistories;
}

void collectOutgoingDeferredOuterSeamFluxesForSubstep(
    const PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const CoupledSurfaceFlowDomainLayout& layout, const PreStepThermalSkinSnapshot& preStepSnapshot,
    const simulation::surfaceFlow::SurfaceFlowWorkspace& workspace,
    std::span<const std::uint8_t> tileConsumedBorderMasks, std::uint64_t runningCanonicalSubstep,
    bool useCoupledRadiativeSkin,
    std::vector<std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>>& pendingRecordsOut) {
    if (coupledTiles.empty() || runningCanonicalSubstep == 0U) {
        return;
    }
    const std::uint32_t side = layout.gridSideCells;
    const double radiusMeters = coupledTiles.front()->planetRadiusMeters;
    const double tileStrideMeters = static_cast<double>(side) * coupledTiles.front()->cellSpacingMeters;

    for (std::size_t tileIndex = 0U; tileIndex < coupledTiles.size(); ++tileIndex) {
        const auto& tile = *coupledTiles[tileIndex];
        if (!tile.hasExternalPhysicalInput || !tile.usesCubeFaceLattice) {
            continue;
        }
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        const std::uint8_t consumedMask =
            tileIndex < tileConsumedBorderMasks.size() ? tileConsumedBorderMasks[tileIndex] : 0U;
        for (const TileBorderSide borderSide : allCardinalBorders) {
            const std::uint8_t borderBit = tileBorderMaskBit(borderSide);
            if ((layout.tileCoupledBorderMasks[tileIndex] & borderBit) != 0U ||
                (tile.impermeableBorderMask & borderBit) != 0U || (consumedMask & borderBit) != 0U) {
                continue;
            }
            const WorldSurfaceFlowTileKey neighborKey =
                resolveCardinalNeighborTileKey(tile.tileKey, borderSide, radiusMeters, tileStrideMeters);
            if (const auto hotIterator = store.tiles.find(neighborKey); hotIterator != store.tiles.end()) {
                const auto& neighborPatch = hotIterator->second.patch;
                if (!tilesSharePermeableWetSeam(tile, neighborPatch) ||
                    neighborPatch.completedCanonicalSubsteps >= runningCanonicalSubstep) {
                    continue;
                }
            }
            const WorldSurfaceFlowTileKey firstKey = (tile.tileKey < neighborKey) ? tile.tileKey : neighborKey;
            const WorldSurfaceFlowTileKey secondKey = (tile.tileKey < neighborKey) ? neighborKey : tile.tileKey;
            const auto descriptor =
                resolveSharedTileSeamDescriptor(firstKey, secondKey, radiusMeters, tileStrideMeters);
            if (!descriptor) {
                continue;
            }

            SurfaceFlowSeamFluxRecord record{};
            record.canonicalSubstepIndex = runningCanonicalSubstep;
            record.edgeSlotCount = side;
            record.isExplicitZero = true;

            const bool isFirstSide = (tile.tileKey == firstKey);
            const double outwardToSeamSign = isFirstSide ? 1.0 : -1.0;
            const bool reverseSlots = !isFirstSide && descriptor->reverseSecondTileSlotOrder;
            bool anyOpenBorderFace = false;
            for (std::uint32_t slot = 0U; slot < side; ++slot) {
                const std::uint32_t tileSlot = reverseSlots ? (side - 1U - slot) : slot;
                std::uint32_t row = 0U;
                std::uint32_t column = 0U;
                borderCellRowColumn(borderSide, tileSlot, side, row, column);
                const std::size_t globalIndex = cellOffset + static_cast<std::size_t>(row) * side + column;
                const std::uint8_t openSides = layout.cellOpenSidesMasks[globalIndex];
                const double totalOpenLength = layout.cellOpenFaceLengthsMeters[globalIndex];
                if ((openSides & borderBit) == 0U || !(totalOpenLength > 0.0)) {
                    continue;
                }
                const double sideOpenLength =
                    computeTileRimOpenFaceLengthMeters(*tile.sharedGraph, row, column, side, borderBit);
                if (!(sideOpenLength > 0.0)) {
                    continue;
                }
                anyOpenBorderFace = true;
                const double sideFraction = std::clamp(sideOpenLength / totalOpenLength, 0.0, 1.0);
                const double sideBoundaryVolume = sideFraction * workspace.boundaryVolumeFluxesCubicMeters[globalIndex];
                const double seamVolume = outwardToSeamSign * (-sideBoundaryVolume);
                const double seamMass = seamVolume * preStepSnapshot.densitiesKilogramsPerCubicMeter[globalIndex];
                const double seamBulkEnthalpy =
                    seamMass * workspace.initialSpecificEnergiesJoulesPerKilogram[globalIndex];
                const double seamSkinEnthalpy =
                    (useCoupledRadiativeSkin && globalIndex < preStepSnapshot.cellBoundarySkinEnergyDeltasJoules.size())
                        ? (outwardToSeamSign *
                           (-sideFraction * preStepSnapshot.cellBoundarySkinEnergyDeltasJoules[globalIndex]))
                        : 0.0;
                if (seamVolume != 0.0 || seamMass != 0.0 || seamBulkEnthalpy != 0.0 || seamSkinEnthalpy != 0.0) {
                    if (record.isExplicitZero) {
                        record.isExplicitZero = false;
                        record.edgeVolumeFluxesCubicMeters.assign(side, 0.0);
                        record.edgeMassFluxesKilograms.assign(side, 0.0);
                        record.edgeBulkEnthalpyFluxesJoules.assign(side, 0.0);
                        record.edgeSkinEnthalpyFluxesJoules.assign(side, 0.0);
                    }
                    record.edgeVolumeFluxesCubicMeters[slot] = seamVolume;
                    record.edgeMassFluxesKilograms[slot] = seamMass;
                    record.edgeBulkEnthalpyFluxesJoules[slot] = seamBulkEnthalpy;
                    record.edgeSkinEnthalpyFluxesJoules[slot] = seamSkinEnthalpy;
                }
            }
            if (anyOpenBorderFace) {
                pendingRecordsOut.emplace_back(descriptor->seamKey, std::move(record));
            }
        }
    }
}

std::expected<void, std::string> commitOutgoingDeferredOuterSeamFluxRecords(
    PersistentSurfaceFlowStore& store,
    std::span<const std::pair<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxRecord>> pendingRecords) {
    if (pendingRecords.empty()) {
        return {};
    }
    StagedSeamFluxHistoryBatch stagedHistories;
    if (auto staged = stageDeferredOuterSeamFluxRecords(store, pendingRecords, stagedHistories); !staged) {
        return staged;
    }
    commitStagedSeamFluxHistoryBatch(store, stagedHistories);
    commitDeferredOuterSeamObligations(store, pendingRecords, true);
    return {};
}

void mergeDeferredSeamMetadataIntoStore(PersistentSurfaceFlowStore& store,
                                        const SurfaceFlowSeamObligationState& obligations) {
    store.deferredOuterSeamKeys.insert(obligations.deferredOuterSeamKeys.begin(),
                                       obligations.deferredOuterSeamKeys.end());
    for (const auto& [seamKey, firstSubstep] : obligations.seamFirstMandatorySubsteps) {
        if (firstSubstep == 0U) {
            continue;
        }
        auto [iterator, inserted] = store.seamFirstMandatorySubsteps.try_emplace(seamKey, firstSubstep);
        if (!inserted && firstSubstep < iterator->second) {
            iterator->second = firstSubstep;
        }
    }
    for (const auto& [seamKey, mask] : obligations.seamPendingReceiverMasks) {
        store.seamPendingReceiverMasks[seamKey] |= mask;
    }
    for (const auto& [applicationKey, appliedSubstep] : obligations.seamLastPhysicallyAppliedSubsteps) {
        auto& existing = store.seamLastPhysicallyAppliedSubsteps[applicationKey];
        existing = std::max(existing, appliedSubstep);
    }
    for (const auto& [tileKey, completedSubstep] : obligations.tileLastKnownCompletedSubsteps) {
        auto& existing = store.tileLastKnownCompletedSubsteps[tileKey];
        existing = std::max(existing, completedSubstep);
    }
}

} // namespace derivean::engine::surfaceFlowPatch
