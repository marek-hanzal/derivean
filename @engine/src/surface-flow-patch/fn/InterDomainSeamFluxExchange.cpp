#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <format>

namespace derivean::engine::surfaceFlowPatch {
namespace {

using namespace simulation::surfaceFlow;

constexpr std::array<TileBorderSide, 4> allCardinalBorders{
    TileBorderSide::West,
    TileBorderSide::East,
    TileBorderSide::North,
    TileBorderSide::South,
};

[[nodiscard]] bool areAllFluxEntriesZero(std::span<const double> values) noexcept {
    return std::ranges::all_of(values, [](double value) noexcept {
        return value == 0.0;
    });
}

[[nodiscard]] bool isExplicitZeroSeamFluxRecord(const SurfaceFlowSeamFluxRecord& record) noexcept {
    return areAllFluxEntriesZero(record.edgeVolumeFluxesCubicMeters) &&
           areAllFluxEntriesZero(record.edgeMassFluxesKilograms) &&
           areAllFluxEntriesZero(record.edgeBulkEnthalpyFluxesJoules) &&
           areAllFluxEntriesZero(record.edgeSkinEnthalpyFluxesJoules);
}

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

} // namespace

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
    const std::size_t publishedCount = channel.publishedCount();
    const SurfaceFlowSeamFluxRecord* matchedRecord = nullptr;

    if (cursor.nextRecordIndex < publishedCount) {
        const auto& current = channel[cursor.nextRecordIndex];
        if (current.canonicalSubstepIndex == canonicalSubstepIndex) {
            matchedRecord = &current;
            ++cursor.nextRecordIndex;
            cursor.lastConsumedSubstep = canonicalSubstepIndex;
        } else if (cursor.nextRecordIndex > 0U &&
                   channel[cursor.nextRecordIndex - 1U].canonicalSubstepIndex == canonicalSubstepIndex) {
            matchedRecord = &channel[cursor.nextRecordIndex - 1U];
        } else if (current.canonicalSubstepIndex < canonicalSubstepIndex &&
                   cursor.nextRecordIndex + 1U < publishedCount &&
                   channel[cursor.nextRecordIndex + 1U].canonicalSubstepIndex == canonicalSubstepIndex) {
            matchedRecord = &channel[cursor.nextRecordIndex + 1U];
            cursor.nextRecordIndex += 2U;
            cursor.lastConsumedSubstep = canonicalSubstepIndex;
        }
    } else if (cursor.nextRecordIndex == publishedCount && publishedCount > 0U &&
               channel[publishedCount - 1U].canonicalSubstepIndex == canonicalSubstepIndex) {
        matchedRecord = &channel[publishedCount - 1U];
    }

    if (matchedRecord == nullptr) {
        const std::size_t seekIndex = channel.lowerBoundByKeyPublished(
            canonicalSubstepIndex,
            [](const SurfaceFlowSeamFluxRecord& candidate) noexcept {
                return candidate.canonicalSubstepIndex;
            },
            publishedCount);
        if (seekIndex < publishedCount && channel[seekIndex].canonicalSubstepIndex == canonicalSubstepIndex) {
            matchedRecord = &channel[seekIndex];
            cursor.nextRecordIndex = seekIndex + 1U;
            cursor.lastConsumedSubstep = canonicalSubstepIndex;
        }
    }

    if (matchedRecord != nullptr) {
        return SeamFluxLookupResult{
            .status = isExplicitZeroSeamFluxRecord(*matchedRecord) ? SeamFluxLookupStatus::ExplicitZeroFlux
                                                                   : SeamFluxLookupStatus::AvailableFlux,
            .record = matchedRecord,
        };
    }

    const std::uint64_t earliestSubstep = channel[0U].canonicalSubstepIndex;
    const std::uint64_t latestSubstep = channel[publishedCount - 1U].canonicalSubstepIndex;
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

std::expected<void, std::string> applyCommittedDeferredOuterSeamFluxesForSubstep(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const CoupledSurfaceFlowDomainLayout& layout, const SurfaceFlowGraph& coupledGraph, SurfaceFlowState& coupledState,
    std::span<double> coupledSkinTemperaturesKelvin, std::uint64_t runningCanonicalSubstep,
    std::vector<std::uint8_t>& tileConsumedBorderMasksOut, std::vector<double>& tileDeferredBoundaryVolumesOut) {
    const std::size_t tileCount = coupledTiles.size();
    tileConsumedBorderMasksOut.assign(tileCount, 0U);
    tileDeferredBoundaryVolumesOut.assign(tileCount, 0.0);
    if (store.deferredOuterSeamKeys.empty() || tileCount == 0U || runningCanonicalSubstep == 0U) {
        return {};
    }

    const std::uint32_t side = layout.gridSideCells;
    const double radiusMeters = coupledTiles.front()->planetRadiusMeters;
    const double tileStrideMeters = static_cast<double>(side) * coupledTiles.front()->cellSpacingMeters;
    for (std::size_t tileIndex = 0U; tileIndex < tileCount; ++tileIndex) {
        auto& tile = *coupledTiles[tileIndex];
        if (!tile.usesCubeFaceLattice) {
            continue;
        }
        const std::size_t cellOffset = tileIndex * layout.cellsPerTile;
        world::CompensatedSum deferredVolumeSum{};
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
            auto& consumerCursor = store.seamConsumerCursors[{tile.tileKey, seamKey}];
            const SeamFluxLookupResult lookup =
                lookupSeamFluxRecordWithCursor(store, seamKey, runningCanonicalSubstep, consumerCursor);
            if (lookup.status == SeamFluxLookupStatus::CoverageError) {
                return std::unexpected(lookup.errorMessage);
            }
            if (lookup.record == nullptr || lookup.record->edgeVolumeFluxesCubicMeters.size() != side) {
                continue;
            }
            const auto descriptor =
                resolveSharedTileSeamDescriptor(firstKey, secondKey, radiusMeters, tileStrideMeters);
            if (!descriptor) {
                continue;
            }

            tileConsumedBorderMasksOut[tileIndex] |= borderBit;
            tile.hasExternalPhysicalInput = true;
            const bool isSecondSide = (tile.tileKey == secondKey);
            const double directionSign = isSecondSide ? 1.0 : -1.0;
            const bool reverseSlots = isSecondSide && descriptor->reverseSecondTileSlotOrder;
            for (std::uint32_t slot = 0U; slot < side; ++slot) {
                const std::uint32_t tileSlot = reverseSlots ? (side - 1U - slot) : slot;
                std::uint32_t row = 0U;
                std::uint32_t column = 0U;
                borderCellRowColumn(borderSide, tileSlot, side, row, column);
                const std::size_t globalIndex = cellOffset + static_cast<std::size_t>(row) * side + column;
                auto& cell = coupledState.cells[globalIndex];
                const double area = coupledGraph.cellAreasSquareMeters[globalIndex];
                const double deltaVolume = directionSign * lookup.record->edgeVolumeFluxesCubicMeters[slot];
                const double deltaMass = directionSign * lookup.record->edgeMassFluxesKilograms[slot];
                const double deltaBulkEnthalpy = directionSign * lookup.record->edgeBulkEnthalpyFluxesJoules[slot];
                const double deltaSkinEnthalpy = directionSign * lookup.record->edgeSkinEnthalpyFluxesJoules[slot];
                world::accumulate(deferredVolumeSum, deltaVolume);

                applyConservativeSeamFluxDeltaToCell(cell, area, &coupledSkinTemperaturesKelvin[globalIndex],
                                                     deltaVolume, deltaMass, deltaBulkEnthalpy, deltaSkinEnthalpy);
            }
        }
        tileDeferredBoundaryVolumesOut[tileIndex] = world::combined(deferredVolumeSum);
    }
    return {};
}

} // namespace derivean::engine::surfaceFlowPatch
