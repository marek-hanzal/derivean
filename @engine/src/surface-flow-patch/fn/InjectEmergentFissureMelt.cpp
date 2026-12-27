#include "surface-flow-patch/fn/InjectSeismicFlowCoupling.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "surface-bolides/fn/DepositedBolideVoxelGrid.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/TransferSurfaceFlowCellMassAndEnthalpy.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/vec2.hpp>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

bool injectEmergentFissureMeltAcrossSurfaceFlowPatches(
    std::span<LocalSurfaceFlowPatch*> patches, const seismicMechanics::PersistentSeismicFissureEdit& fissure,
    const seismicMechanics::ConservedFissureMeltTransaction& transaction, double* transferredMassKilogramsOut,
    double* transferredEnthalpyJoulesOut,
    std::unordered_map<std::uint32_t, seismicMechanics::SubsurfaceMeltDonorReservoir>* donorLedgerForRollback) {
    if (transferredMassKilogramsOut != nullptr) {
        *transferredMassKilogramsOut = 0.0;
    }
    if (transferredEnthalpyJoulesOut != nullptr) {
        *transferredEnthalpyJoulesOut = 0.0;
    }
    if (fissure.meltTransferredToSurfaceFlow || !transaction.authorized ||
        !(transaction.withdrawnVolumeCubicMeters > 0.0) || !(transaction.withdrawnMassKilograms > 0.0)) {
        return false;
    }
    const auto rejectAndRollback = [&]() -> bool {
        if (donorLedgerForRollback != nullptr) {
            seismicMechanics::rollbackSubsurfaceMeltToDonorLedger(*donorLedgerForRollback, transaction);
        }
        return false;
    };
    if (!fissure.hasEmergentMelt || !(transaction.meltTemperatureKelvin >= transaction.solidusTemperatureKelvin)) {
        return rejectAndRollback();
    }
    const std::vector<LocalSurfaceFlowPatch*> candidatePatches = collectUniqueMeltReceivableSurfaceFlowPatches(patches);
    if (candidatePatches.empty()) {
        return rejectAndRollback();
    }

    struct FootprintCell {
        std::size_t patchIndex = 0U;
        std::size_t cellIndex = 0U;
        double weightedArea = 0.0;
    };

    std::vector<FootprintCell> footprintCells;
    world::CompensatedSum totalWeightedAreaSum{};
    for (std::size_t patchIndex = 0U; patchIndex < candidatePatches.size(); ++patchIndex) {
        LocalSurfaceFlowPatch& patch = *candidatePatches[patchIndex];
        // Never inject silicate fissure melt into a liquid-water tile (preserves seawater EOS and boiling cap).
        if (patch.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water) {
            continue;
        }
        const std::size_t cellCount = patch.state.cells.size();
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            glm::dvec2 localTangentMeters{0.0, 0.0};
            if (!surfaceBolides::projectDirectionToPatchChartMeters(
                    fissure.strikeAxisUnit, fissure.centerDirectionUnit, fissure.crossAxisUnit,
                    patch.cellDirectionsUnit[cellIndex], fissure.planetRadiusMeters, localTangentMeters)) {
                continue;
            }
            const double normalizedAlong = std::abs(localTangentMeters.x) / std::max(fissure.halfLengthMeters, 1.0);
            const double crossThreshold = std::max(fissure.maximumHalfWidthMeters, 0.65 * patch.cellSpacingMeters);
            if (normalizedAlong >= 1.0 || std::abs(localTangentMeters.y) > crossThreshold) {
                continue;
            }
            const double tipWeight = std::sqrt(std::max(0.0, 1.0 - normalizedAlong * normalizedAlong));
            const double weightedArea = tipWeight * patch.sharedGraph->cellAreasSquareMeters[cellIndex];
            if (weightedArea > 0.0) {
                world::accumulate(totalWeightedAreaSum, weightedArea);
                footprintCells.push_back({patchIndex, cellIndex, weightedArea});
            }
        }
    }

    double totalWeightedArea = world::combined(totalWeightedAreaSum);
    if (!(totalWeightedArea > 0.0) || footprintCells.empty()) {
        return rejectAndRollback();
    }

    // Verify before mutating any cell that at least one cell will exceed defaultWettingThresholdMeters so tiny
    // near-exhaustion melt withdrawals never strip static fissure fill while leaving the tile dormant.
    bool exceedsWettingThreshold = false;
    std::size_t strongestFootprintIndex = 0U;
    for (std::size_t entryIndex = 0U; entryIndex < footprintCells.size(); ++entryIndex) {
        const auto& entry = footprintCells[entryIndex];
        if (entry.weightedArea > footprintCells[strongestFootprintIndex].weightedArea) {
            strongestFootprintIndex = entryIndex;
        }
        const LocalSurfaceFlowPatch& patch = *candidatePatches[entry.patchIndex];
        const double cellArea = std::max(patch.sharedGraph->cellAreasSquareMeters[entry.cellIndex], 1.0e-9);
        const double projectedDepth =
            std::max(patch.state.cells[entry.cellIndex].mobileDepthMeters, 0.0) +
            (transaction.withdrawnVolumeCubicMeters * (entry.weightedArea / totalWeightedArea)) / cellArea;
        if (projectedDepth > simulation::surfaceFlow::defaultWettingThresholdMeters) {
            exceedsWettingThreshold = true;
        }
    }
    if (!exceedsWettingThreshold) {
        const FootprintCell concentratedCell = footprintCells[strongestFootprintIndex];
        const LocalSurfaceFlowPatch& patch = *candidatePatches[concentratedCell.patchIndex];
        const double cellArea = std::max(patch.sharedGraph->cellAreasSquareMeters[concentratedCell.cellIndex], 1.0e-9);
        const double concentratedDepth =
            std::max(patch.state.cells[concentratedCell.cellIndex].mobileDepthMeters, 0.0) +
            transaction.withdrawnVolumeCubicMeters / cellArea;
        if (!(concentratedDepth > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
            return rejectAndRollback();
        }
        footprintCells.assign(1U, concentratedCell);
        totalWeightedArea = concentratedCell.weightedArea;
    }

    std::vector<bool> patchWasInactive(candidatePatches.size(), false);
    for (std::size_t patchIndex = 0U; patchIndex < candidatePatches.size(); ++patchIndex) {
        patchWasInactive[patchIndex] = !candidatePatches[patchIndex]->hasActiveMobileFlow;
    }
    std::vector<bool> patchModified(candidatePatches.size(), false);
    world::CompensatedSum transferredMassCheck{};
    world::CompensatedSum transferredEnthalpyCheck{};
    for (const auto& entry : footprintCells) {
        LocalSurfaceFlowPatch& patch = *candidatePatches[entry.patchIndex];
        auto& cell = patch.state.cells[entry.cellIndex];
        const double share = entry.weightedArea / totalWeightedArea;
        const double preMass = computeSurfaceFlowCellMassKilograms(patch, entry.cellIndex);
        const double preEnthalpy = computeSurfaceFlowCellEnthalpyJoules(patch, entry.cellIndex);
        if (!(preMass > 0.0)) {
            cell.solidusTemperatureKelvin = transaction.solidusTemperatureKelvin;
            cell.liquidusTemperatureKelvin =
                std::max(transaction.liquidusTemperatureKelvin, transaction.solidusTemperatureKelvin + 50.0);
            cell.specificHeatCapacityJoulesPerKilogramKelvin = transaction.specificHeatJoulesPerKilogramKelvin;
            cell.latentHeatOfFusionJoulesPerKilogram = transaction.latentHeatOfFusionJoulesPerKilogram;
            cell.densityKilogramsPerCubicMeter = transaction.densityKilogramsPerCubicMeter;
        }
        depositConservedFluidMassAndEnthalpyIntoCell(
            patch, entry.cellIndex, transaction.withdrawnVolumeCubicMeters * share,
            transaction.withdrawnMassKilograms * share, transaction.withdrawnEnthalpyJoules * share);
        const double postMass = computeSurfaceFlowCellMassKilograms(patch, entry.cellIndex);
        const double postEnthalpy = computeSurfaceFlowCellEnthalpyJoules(patch, entry.cellIndex);
        world::accumulate(transferredMassCheck, postMass - preMass);
        world::accumulate(transferredEnthalpyCheck, postEnthalpy - preEnthalpy);
        patchModified[entry.patchIndex] = true;
    }

    for (std::size_t patchIndex = 0U; patchIndex < candidatePatches.size(); ++patchIndex) {
        if (!patchModified[patchIndex]) {
            continue;
        }
        LocalSurfaceFlowPatch& modifiedPatch = *candidatePatches[patchIndex];
        const double safeLiquidusKelvin =
            std::max(transaction.liquidusTemperatureKelvin, transaction.solidusTemperatureKelvin + 50.0);
        std::uint32_t wetCellCount = 0U;
        double maximumLiquidFraction = 0.0;
        for (auto& cell : modifiedPatch.state.cells) {
            if (patchWasInactive[patchIndex] && !(cell.mobileDepthMeters > 0.0) &&
                !(cell.accretedBedThicknessMeters > 0.0)) {
                // Prime empty dry cells on a newly activated dry-crust tile with the emergent melt EOS so sub-threshold
                // wetting fronts advancing across cell boundaries conserve mass exactly against the SWE solver check.
                cell.solidusTemperatureKelvin = transaction.solidusTemperatureKelvin;
                cell.liquidusTemperatureKelvin = safeLiquidusKelvin;
                cell.specificHeatCapacityJoulesPerKilogramKelvin = transaction.specificHeatJoulesPerKilogramKelvin;
                cell.latentHeatOfFusionJoulesPerKilogram = transaction.latentHeatOfFusionJoulesPerKilogram;
                cell.densityKilogramsPerCubicMeter = transaction.densityKilogramsPerCubicMeter;
            }
            if (cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) {
                ++wetCellCount;
                maximumLiquidFraction = std::max(maximumLiquidFraction, cell.liquidMassFraction);
            }
        }
        modifiedPatch.wetCellCount = wetCellCount;
        modifiedPatch.maximumLiquidFractionInPatch =
            std::max(modifiedPatch.maximumLiquidFractionInPatch, maximumLiquidFraction);
        if (wetCellCount > 0U) {
            modifiedPatch.fluidKind = surfaceExplorer::SurfaceFlowFluidKind::Magma;
            modifiedPatch.hasActiveMobileFlow = true;
            modifiedPatch.hasActiveNeighborhoodFlow = true;
            modifiedPatch.solverConfiguration.freeSurfaceImplicitnessTheta = 1.0;
            modifiedPatch.solverConfiguration.enableThermalEvolution = true;
            modifiedPatch.solverConfiguration.enablePhaseExchange = true;
            modifiedPatch.solverConfiguration.coolDryBedSurface = true;
        }
        modifiedPatch.hasExternalPhysicalInput = true;
        markCommittedTileStateDigest(modifiedPatch);
    }
    if (transferredMassKilogramsOut != nullptr) {
        *transferredMassKilogramsOut = world::combined(transferredMassCheck);
    }
    if (transferredEnthalpyJoulesOut != nullptr) {
        *transferredEnthalpyJoulesOut = world::combined(transferredEnthalpyCheck);
    }
    return true;
}

bool injectEmergentFissureMeltIntoSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const seismicMechanics::PersistentSeismicFissureEdit& fissure,
    const seismicMechanics::ConservedFissureMeltTransaction& transaction, double* transferredMassKilogramsOut,
    double* transferredEnthalpyJoulesOut,
    std::unordered_map<std::uint32_t, seismicMechanics::SubsurfaceMeltDonorReservoir>* donorLedgerForRollback) {
    LocalSurfaceFlowPatch* singlePatch = &patch;
    return injectEmergentFissureMeltAcrossSurfaceFlowPatches(std::span{&singlePatch, 1U}, fissure, transaction,
                                                             transferredMassKilogramsOut, transferredEnthalpyJoulesOut,
                                                             donorLedgerForRollback);
}

} // namespace derivean::engine::surfaceFlowPatch
