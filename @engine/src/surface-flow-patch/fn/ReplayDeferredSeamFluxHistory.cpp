// Cohesive deferred seam-flux replay and coupled seam-history recording (~285 lines): validates all four flux arrays
// and reverse seam orientation before mutating any cell or advancing consumer cursors, skips explicit-zero RLE
// intervals in O(1), and stages coupled seam-history appends atomically before commit.
#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <utility>

namespace derivean::engine::surfaceFlowPatch {

using namespace simulation::surfaceFlow;

void applyConservativeSeamFluxDeltaToCell(SurfaceFlowCellState& cell, double cellAreaSquareMeters,
                                          double* skinTemperatureKelvinInOut, double deltaVolumeCubicMeters,
                                          double deltaMassKilograms, double deltaBulkEnthalpyJoules,
                                          double deltaSkinEnthalpyJoules) noexcept {
    const double initialVolume = cell.mobileDepthMeters * cellAreaSquareMeters;
    const double initialMass = cell.densityKilogramsPerCubicMeter * initialVolume;
    const double initialBulkSpecific = computeCellSpecificInternalEnergyJoulesPerKilogram(cell, cell.temperatureKelvin);
    const double initialSkinThickness = computeRadiativeSkinThicknessMeters(cell.mobileDepthMeters);
    const double initialSkinMass = cell.densityKilogramsPerCubicMeter * initialSkinThickness * cellAreaSquareMeters;
    const double initialSkinTemperature =
        skinTemperatureKelvinInOut != nullptr ? *skinTemperatureKelvinInOut : cell.temperatureKelvin;
    const double initialSkinAnomaly =
        initialSkinMass *
        (computeCellSpecificInternalEnergyJoulesPerKilogram(cell, initialSkinTemperature) - initialBulkSpecific);

    const double nextVolume = std::max(0.0, initialVolume + deltaVolumeCubicMeters);
    const double nextMass = std::max(0.0, initialMass + deltaMassKilograms);
    cell.mobileDepthMeters = nextVolume / cellAreaSquareMeters;
    if (nextVolume > 0.0 && nextMass > 0.0) {
        cell.densityKilogramsPerCubicMeter = nextMass / nextVolume;
        const double nextBulkSpecific = (initialMass * initialBulkSpecific + deltaBulkEnthalpyJoules) / nextMass;
        recoverCellTemperatureAndLiquidFraction(cell, nextBulkSpecific, cell.temperatureKelvin,
                                                cell.liquidMassFraction);
        if (skinTemperatureKelvinInOut != nullptr) {
            const double nextSkinThickness = computeRadiativeSkinThicknessMeters(cell.mobileDepthMeters);
            const double nextSkinMass = cell.densityKilogramsPerCubicMeter * nextSkinThickness * cellAreaSquareMeters;
            const double nextSkinSpecific =
                nextSkinMass > 0.0 ? (nextBulkSpecific + (initialSkinAnomaly + deltaSkinEnthalpyJoules) / nextSkinMass)
                                   : nextBulkSpecific;
            double unusedLiquid = 0.0;
            recoverCellTemperatureAndLiquidFraction(cell, nextSkinSpecific, *skinTemperatureKelvinInOut, unusedLiquid);
        }
    }
}

DeferredSeamReplayTotals applyOppositeSignSeamFluxHistoryToDeferredTile(
    LocalSurfaceFlowPatch& deferredTile, const WorldSurfaceFlowSeamDescriptor& descriptor,
    bool deferredTileIsSecondSide, const SurfaceFlowSeamFluxHistoryChannel& fluxHistory,
    simulation::history::HistoryConsumerCursor* consumerCursor, std::uint64_t maximumCanonicalSubstep) noexcept {
    DeferredSeamReplayTotals totals{};
    if (!deferredTile.sharedGraph || deferredTile.gridSideCells < 2U) {
        return totals;
    }
    const std::uint32_t side = deferredTile.gridSideCells;
    const std::size_t cellCount = deferredTile.state.cells.size();
    const double directionSign = deferredTileIsSecondSide ? 1.0 : -1.0;
    const TileBorderSide borderSide =
        deferredTileIsSecondSide ? descriptor.secondTileBorderSide : descriptor.firstTileBorderSide;
    const bool reverseSlots = deferredTileIsSecondSide && descriptor.reverseSecondTileSlotOrder;

    world::CompensatedSum volumeSum{};
    world::CompensatedSum massSum{};
    world::CompensatedSum bulkEnthalpySum{};
    world::CompensatedSum skinEnthalpySum{};

    std::size_t currentLogicalIndex = consumerCursor != nullptr ? consumerCursor->nextRecordIndex : 0U;
    const std::size_t totalPublishedCount = fluxHistory.publishedCount();
    const std::size_t totalPages = fluxHistory.pageCount();

    for (std::size_t pageIndex = 0U; pageIndex < totalPages && currentLogicalIndex < totalPublishedCount; ++pageIndex) {
        const SeamFluxHistoryPage* page = fluxHistory.pageAt(pageIndex);
        if (page == nullptr || page->entries.empty()) {
            continue;
        }
        const std::size_t pageStart = fluxHistory.pageStartLogicalIndex(pageIndex);
        const std::size_t pageEnd = pageStart + static_cast<std::size_t>(page->logicalSubstepCount);
        if (currentLogicalIndex >= pageEnd) {
            continue;
        }

        std::size_t entryStartLogical = pageStart;
        bool stopReplay = false;
        for (const SeamFluxHistoryEntry& entry : page->entries) {
            const std::size_t entrySpan = static_cast<std::size_t>(entry.substepSpanCount());
            const std::size_t entryEndLogical = entryStartLogical + entrySpan;
            if (currentLogicalIndex >= entryEndLogical) {
                entryStartLogical = entryEndLogical;
                continue;
            }
            const std::uint64_t offsetInEntry = static_cast<std::uint64_t>(currentLogicalIndex - entryStartLogical);
            const std::uint64_t substepBegin = entry.firstCanonicalSubstepIndex + offsetInEntry;
            if (maximumCanonicalSubstep > 0U && substepBegin > maximumCanonicalSubstep) {
                stopReplay = true;
                break;
            }

            // Validate edge slot count, all four flux arrays, finiteness, and mapped cell bounds BEFORE mutating any
            // cell or advancing consumerCursor (H07 atomic per-record replay validation).
            if (entry.edgeSlotCount != side) {
                totals.valid = false;
                totals.invalidCanonicalSubstepIndex = substepBegin;
                stopReplay = true;
                break;
            }

            if (entry.isExplicitZero) {
                const std::uint64_t substepEnd =
                    (maximumCanonicalSubstep > 0U) ? std::min(entry.lastCanonicalSubstepIndex, maximumCanonicalSubstep)
                                                   : entry.lastCanonicalSubstepIndex;
                const std::size_t consumedSubsteps = static_cast<std::size_t>(substepEnd - substepBegin + 1U);
                currentLogicalIndex += consumedSubsteps;
                if (consumerCursor != nullptr) {
                    consumerCursor->nextRecordIndex = currentLogicalIndex;
                    consumerCursor->lastConsumedSubstep = substepEnd;
                }
                if (maximumCanonicalSubstep > 0U && substepEnd >= maximumCanonicalSubstep) {
                    stopReplay = true;
                    break;
                }
                entryStartLogical = entryEndLogical;
                continue;
            }

            const std::size_t slotCount = entry.edgeSlotCount;
            const std::size_t baseOffset = entry.payloadDoubleOffset;
            if (baseOffset + 4U * slotCount > page->payloadDoubles.size()) {
                totals.valid = false;
                totals.invalidCanonicalSubstepIndex = substepBegin;
                stopReplay = true;
                break;
            }
            const double* volumeData = page->payloadDoubles.data() + baseOffset;
            const double* massData = volumeData + slotCount;
            const double* bulkData = massData + slotCount;
            const double* skinData = bulkData + slotCount;

            bool recordValid = true;
            for (std::uint32_t slot = 0U; slot < side; ++slot) {
                const std::uint32_t tileSlot = reverseSlots ? (side - 1U - slot) : slot;
                std::uint32_t row = 0U;
                std::uint32_t column = 0U;
                borderCellRowColumn(borderSide, tileSlot, side, row, column);
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                if (cellIndex >= cellCount || cellIndex >= deferredTile.sharedGraph->cellAreasSquareMeters.size() ||
                    !std::isfinite(volumeData[slot]) || !std::isfinite(massData[slot]) ||
                    !std::isfinite(bulkData[slot]) || !std::isfinite(skinData[slot])) {
                    recordValid = false;
                    break;
                }
            }
            if (!recordValid) {
                totals.valid = false;
                totals.invalidCanonicalSubstepIndex = substepBegin;
                stopReplay = true;
                break;
            }

            for (std::uint32_t slot = 0U; slot < side; ++slot) {
                const std::uint32_t tileSlot = reverseSlots ? (side - 1U - slot) : slot;
                std::uint32_t row = 0U;
                std::uint32_t column = 0U;
                borderCellRowColumn(borderSide, tileSlot, side, row, column);
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                auto& cell = deferredTile.state.cells[cellIndex];
                const double area = deferredTile.sharedGraph->cellAreasSquareMeters[cellIndex];

                const double deltaVolume = directionSign * volumeData[slot];
                const double deltaMass = directionSign * massData[slot];
                const double deltaBulkEnthalpy = directionSign * bulkData[slot];
                const double deltaSkinEnthalpy = directionSign * skinData[slot];
                world::accumulate(volumeSum, deltaVolume);
                world::accumulate(massSum, deltaMass);
                world::accumulate(bulkEnthalpySum, deltaBulkEnthalpy);
                world::accumulate(skinEnthalpySum, deltaSkinEnthalpy);

                double* skinTemperaturePointer = cellIndex < deferredTile.cellSkinTemperaturesKelvin.size()
                                                     ? &deferredTile.cellSkinTemperaturesKelvin[cellIndex]
                                                     : nullptr;
                applyConservativeSeamFluxDeltaToCell(cell, area, skinTemperaturePointer, deltaVolume, deltaMass,
                                                     deltaBulkEnthalpy, deltaSkinEnthalpy);
            }

            ++currentLogicalIndex;
            if (consumerCursor != nullptr) {
                consumerCursor->nextRecordIndex = currentLogicalIndex;
                consumerCursor->lastConsumedSubstep = substepBegin;
            }
            entryStartLogical = entryEndLogical;
        }
        if (stopReplay) {
            break;
        }
    }

    totals.appliedVolumeCubicMeters = world::combined(volumeSum);
    totals.appliedMassKilograms = world::combined(massSum);
    totals.appliedBulkEnthalpyJoules = world::combined(bulkEnthalpySum);
    totals.appliedSkinEnthalpyJoules = world::combined(skinEnthalpySum);
    deferredTile.cumulativeLedger.boundaryVolumeFluxCubicMeters += totals.appliedVolumeCubicMeters;
    return totals;
}

simulation::surfaceFlow::SurfaceFlowLedger aggregateSpatialTileLedgers(
    std::span<const simulation::surfaceFlow::SurfaceFlowLedger> tileLedgers,
    std::uint32_t linearSolverIterations) noexcept {
    if (tileLedgers.empty()) {
        return {};
    }
    world::CompensatedSum initialMobileSum{};
    world::CompensatedSum finalMobileSum{};
    world::CompensatedSum initialTotalSum{};
    world::CompensatedSum finalTotalSum{};
    world::CompensatedSum boundarySum{};
    world::CompensatedSum solidifiedSum{};
    world::CompensatedSum viscousSum{};
    world::CompensatedSum radiatedSum{};
    world::CompensatedSum solarSum{};
    world::CompensatedSum conductionSum{};
    world::CompensatedSum availableDepthSum{};
    double maximumUnitDischarge = 0.0;
    for (const auto& ledger : tileLedgers) {
        world::accumulate(initialMobileSum, ledger.initialMobileVolumeCubicMeters);
        world::accumulate(finalMobileSum, ledger.finalMobileVolumeCubicMeters);
        world::accumulate(initialTotalSum, ledger.initialTotalVolumeCubicMeters);
        world::accumulate(finalTotalSum, ledger.finalTotalVolumeCubicMeters);
        world::accumulate(boundarySum, ledger.boundaryVolumeFluxCubicMeters);
        world::accumulate(solidifiedSum, ledger.netSolidifiedVolumeCubicMeters);
        world::accumulate(viscousSum, ledger.viscousDissipationEnergyJoules);
        world::accumulate(radiatedSum, ledger.radiatedEnergyJoules);
        world::accumulate(solarSum, ledger.absorbedSolarEnergyJoules);
        world::accumulate(conductionSum, ledger.substrateConductionEnergyJoules);
        world::accumulate(availableDepthSum, ledger.availableLiquidDepthMeters);
        maximumUnitDischarge = std::max(maximumUnitDischarge, ledger.maximumUnitDischargeSquareMetersPerSecond);
    }
    const double initialTotal = world::combined(initialTotalSum);
    const double finalTotal = world::combined(finalTotalSum);
    const double totalBoundary = world::combined(boundarySum);
    const double volumeResidual = (finalTotal - initialTotal) - totalBoundary;
    const double volumeScale = std::max({std::abs(initialTotal), std::abs(finalTotal), std::abs(totalBoundary), 1.0});
    return simulation::surfaceFlow::SurfaceFlowLedger{
        .initialMobileVolumeCubicMeters = world::combined(initialMobileSum),
        .finalMobileVolumeCubicMeters = world::combined(finalMobileSum),
        .initialTotalVolumeCubicMeters = initialTotal,
        .finalTotalVolumeCubicMeters = finalTotal,
        .boundaryVolumeFluxCubicMeters = totalBoundary,
        .volumeConservationResidualCubicMeters = volumeResidual,
        .relativeVolumeConservationError = std::abs(volumeResidual) / volumeScale,
        .maximumSubstepVolumeResidualCubicMeters = std::abs(volumeResidual),
        .availableLiquidDepthMeters = world::combined(availableDepthSum) / static_cast<double>(tileLedgers.size()),
        .netSolidifiedVolumeCubicMeters = world::combined(solidifiedSum),
        .viscousDissipationEnergyJoules = world::combined(viscousSum),
        .radiatedEnergyJoules = world::combined(radiatedSum),
        .absorbedSolarEnergyJoules = world::combined(solarSum),
        .substrateConductionEnergyJoules = world::combined(conductionSum),
        .maximumUnitDischargeSquareMetersPerSecond = maximumUnitDischarge,
        .substepCount = 1U,
        .linearSolverIterations = linearSolverIterations,
    };
}

std::expected<void, std::string> recordCoupledSeamFluxHistory(
    PersistentSurfaceFlowStore& store, const CoupledSurfaceFlowDomainLayout& layout,
    std::span<const std::vector<SurfaceFlowSeamFluxRecord>> substepSeamRecords) {
    // Phase 1: Stage and validate all seam history appends on COW forks before mutating store.
    std::map<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxHistoryChannel> stagedHistories;
    for (std::size_t bindingIndex = 0U; bindingIndex < layout.seamBindings.size(); ++bindingIndex) {
        const auto& binding = layout.seamBindings[bindingIndex];
        auto stagedIterator = stagedHistories.find(binding.descriptor.seamKey);
        if (stagedIterator == stagedHistories.end()) {
            const auto existingIterator = store.seamFluxHistories.find(binding.descriptor.seamKey);
            SurfaceFlowSeamFluxHistoryChannel staged = existingIterator != store.seamFluxHistories.end()
                                                           ? existingIterator->second
                                                           : SurfaceFlowSeamFluxHistoryChannel{};
            if (staged.sourceRunIdentity() == 0U && store.sourceRunIdentity != 0U) {
                staged.setSessionIdentity(store.sourceRunIdentity, store.sourceMatterRevision);
            }
            stagedIterator = stagedHistories.emplace(binding.descriptor.seamKey, std::move(staged)).first;
        }
        for (const auto& stepRecords : substepSeamRecords) {
            if (bindingIndex < stepRecords.size()) {
                if (auto appended = appendSeamFluxRecordChecked(stagedIterator->second, stepRecords[bindingIndex]);
                    !appended) {
                    return appended;
                }
            }
        }
    }

    // Phase 2: Commit validated discharges and seam histories atomically.
    for (std::size_t bindingIndex = 0U; bindingIndex < layout.seamBindings.size(); ++bindingIndex) {
        const auto& binding = layout.seamBindings[bindingIndex];
        auto& seamDischarges = store.seamEdgeDischargesSquareMetersPerSecond[binding.descriptor.seamKey];
        seamDischarges.resize(binding.edgeCount);
        std::copy_n(store.coupledStateBuffer.edgeUnitDischargesSquareMetersPerSecond.begin() +
                        static_cast<std::ptrdiff_t>(binding.edgeOffset),
                    binding.edgeCount, seamDischarges.begin());
    }
    for (auto& [seamKey, stagedHistory] : stagedHistories) {
        store.seamFluxHistories.insert_or_assign(seamKey, std::move(stagedHistory));
    }
    return {};
}

} // namespace derivean::engine::surfaceFlowPatch
