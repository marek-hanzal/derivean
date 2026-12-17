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
    const double directionSign = deferredTileIsSecondSide ? 1.0 : -1.0;
    const TileBorderSide borderSide =
        deferredTileIsSecondSide ? descriptor.secondTileBorderSide : descriptor.firstTileBorderSide;
    const bool reverseSlots = deferredTileIsSecondSide && descriptor.reverseSecondTileSlotOrder;

    world::CompensatedSum volumeSum{};
    world::CompensatedSum massSum{};
    world::CompensatedSum bulkEnthalpySum{};
    world::CompensatedSum skinEnthalpySum{};

    const std::size_t startIndex = consumerCursor != nullptr ? consumerCursor->nextRecordIndex : 0U;
    const std::size_t publishedCount = fluxHistory.publishedCount();
    for (std::size_t recordIndex = startIndex; recordIndex < publishedCount; ++recordIndex) {
        const auto& record = fluxHistory[recordIndex];
        if (maximumCanonicalSubstep > 0U && record.canonicalSubstepIndex > maximumCanonicalSubstep) {
            break;
        }
        if (consumerCursor != nullptr) {
            consumerCursor->nextRecordIndex = recordIndex + 1U;
            consumerCursor->lastConsumedSubstep = record.canonicalSubstepIndex;
        }
        if (record.edgeVolumeFluxesCubicMeters.size() != side || record.edgeMassFluxesKilograms.size() != side ||
            record.edgeBulkEnthalpyFluxesJoules.size() != side || record.edgeSkinEnthalpyFluxesJoules.size() != side) {
            continue;
        }
        for (std::uint32_t slot = 0U; slot < side; ++slot) {
            const std::uint32_t tileSlot = reverseSlots ? (side - 1U - slot) : slot;
            std::uint32_t row = 0U;
            std::uint32_t column = 0U;
            borderCellRowColumn(borderSide, tileSlot, side, row, column);
            const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
            auto& cell = deferredTile.state.cells[cellIndex];
            const double area = deferredTile.sharedGraph->cellAreasSquareMeters[cellIndex];

            const double deltaVolume = directionSign * record.edgeVolumeFluxesCubicMeters[slot];
            const double deltaMass = directionSign * record.edgeMassFluxesKilograms[slot];
            const double deltaBulkEnthalpy = directionSign * record.edgeBulkEnthalpyFluxesJoules[slot];
            const double deltaSkinEnthalpy = directionSign * record.edgeSkinEnthalpyFluxesJoules[slot];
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
    for (std::size_t bindingIndex = 0U; bindingIndex < layout.seamBindings.size(); ++bindingIndex) {
        const auto& binding = layout.seamBindings[bindingIndex];
        auto& seamDischarges = store.seamEdgeDischargesSquareMetersPerSecond[binding.descriptor.seamKey];
        seamDischarges.resize(binding.edgeCount);
        std::copy_n(store.coupledStateBuffer.edgeUnitDischargesSquareMetersPerSecond.begin() +
                        static_cast<std::ptrdiff_t>(binding.edgeOffset),
                    binding.edgeCount, seamDischarges.begin());

        auto& history = store.seamFluxHistories[binding.descriptor.seamKey];
        for (const auto& stepRecords : substepSeamRecords) {
            if (bindingIndex < stepRecords.size()) {
                if (auto appended = appendSeamFluxRecordChecked(history, stepRecords[bindingIndex]); !appended) {
                    return appended;
                }
            }
        }
    }
    return {};
}

} // namespace derivean::engine::surfaceFlowPatch
