#include "surface-flow-patch/fn/AdvanceCoupledDomainThermalSkin.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-flow-patch/fn/CommitSeamFluxHistoryBatch.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/SolveTwoLayerThermalCell.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow/fn/CellSurfaceThermodynamics.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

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

std::expected<void, std::string> recordCoupledSeamFluxHistory(
    PersistentSurfaceFlowStore& store, const CoupledSurfaceFlowDomainLayout& layout,
    std::span<const std::vector<SurfaceFlowSeamFluxRecord>> substepSeamRecords) {
    StagedSeamFluxHistoryBatch stagedHistories;
    if (auto staged = stageCoupledSeamFluxRecords(store, layout, substepSeamRecords, stagedHistories); !staged) {
        return staged;
    }
    commitCoupledSeamEdgeDischarges(store, layout);
    commitStagedSeamFluxHistoryBatch(store, stagedHistories);
    return {};
}

} // namespace derivean::engine::surfaceFlowPatch
