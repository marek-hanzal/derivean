#pragma once

#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvectionPointers.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-tectonics/fn/RecordSubductedAdvectionVolatiles.hpp"
#include "column-tectonics/schema/CellAdvectionTransferTotals.hpp"
#include "column-tectonics/schema/CellStratigraphyBatchState.hpp"
#include "column-tectonics/schema/CrustalAdvectionWorkspace.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnTectonics::detail {

struct ColumnStratigraphyTransferBudget {
    double baselineBasaltMassKilograms = 0.0;
    double baselineFelsicMassKilograms = 0.0;
    double baselineSurfaceIronMassKilograms = 0.0;
    double outgoingBasaltAdvectKilograms = 0.0;
    double outgoingFelsicAdvectKilograms = 0.0;
    double outgoingIronAdvectKilograms = 0.0;
    double outgoingSilicateAdvectKilograms = 0.0;
    double outgoingOffscrapedFelsicKilograms = 0.0;
    double outgoingSpreadFelsicKilograms = 0.0;
    double incomingSpreadFelsicKilograms = 0.0;
    double subductedBasaltKilograms = 0.0;
    double subductedVeneerFelsicKilograms = 0.0;
    double subductedSurfaceIronKilograms = 0.0;
    std::uint8_t constituentMask = 0U;
};

// Applies conservative lateral stratigraphy advection, subduction volatile accounting, and lower-crustal basal
// spreading for one column against an immutable pre-commit snapshot (shared by single-substep and batched flushes).
[[nodiscard]] inline bool applyColumnStratigraphyAdvectionAndSpreading(
    planetColumns::PlanetColumns& columns, std::uint32_t columnIndex, double cellArea, double inverseArea,
    float currentTimeGigayears, double safeCationEnthalpyPerKilogram, const CrustalAdvectionWorkspace& workspace,
    const columnStratigraphy::detail::StratigraphyAdvectionCommitPointers& commitPointers,
    const ColumnStratigraphyTransferBudget& budget,
    std::span<const columnStratigraphy::IncomingAdvectedStackContribution> incomingContributions,
    CellAdvectionTransferTotals& totals, world::CompensatedSum& localSubductedCarbonateCarbonDioxide,
    world::CompensatedSum& localSubductedEvaporiteSalt, world::CompensatedSum& localSubductedPoreFluid,
    planetColumns::CompensatedSurfaceFluidAndSoluteExchange& localSubductedSurfaceExchange,
    world::CompensatedSum& localSubductedDeltaVolatileEnergy, bool columnsAlreadyHoldPreCommitState = false) noexcept {
    const double totalSubductedSilicate = budget.subductedBasaltKilograms + budget.subductedVeneerFelsicKilograms;
    const double totalSubductedMass = totalSubductedSilicate + budget.subductedSurfaceIronKilograms;
    const bool hasStratigraphyLateralExchange =
        !incomingContributions.empty() || budget.outgoingBasaltAdvectKilograms > 0.0 ||
        budget.outgoingFelsicAdvectKilograms > 0.0 || budget.outgoingIronAdvectKilograms > 0.0 ||
        budget.outgoingOffscrapedFelsicKilograms > 0.0 || totalSubductedMass > 0.0;

    if (hasStratigraphyLateralExchange) {
        const double baselineBasalt = budget.baselineBasaltMassKilograms;
        const double baselineFelsic = budget.baselineFelsicMassKilograms;
        const double baselineIron = budget.baselineSurfaceIronMassKilograms;
        const double baselineSilicate = baselineBasalt + baselineFelsic;
        const double outBasaltTotal = budget.outgoingBasaltAdvectKilograms + budget.subductedBasaltKilograms;
        const double outFelsicTotal = budget.outgoingFelsicAdvectKilograms + budget.subductedVeneerFelsicKilograms +
                                      budget.outgoingOffscrapedFelsicKilograms;
        const double outIronTotal = budget.outgoingIronAdvectKilograms + budget.subductedSurfaceIronKilograms;
        const double outSilicateForVolatiles =
            budget.outgoingSilicateAdvectKilograms + budget.outgoingOffscrapedFelsicKilograms;
        const columnStratigraphy::SelfRetentionAdvectionFractions selfRetention{
            .retainedBasaltFraction =
                baselineBasalt > 0.0 ? std::clamp((baselineBasalt - outBasaltTotal) / baselineBasalt, 0.0, 1.0) : 1.0,
            .retainedFelsicFraction =
                baselineFelsic > 0.0 ? std::clamp((baselineFelsic - outFelsicTotal) / baselineFelsic, 0.0, 1.0) : 1.0,
            .retainedIronFraction =
                baselineIron > 0.0 ? std::clamp((baselineIron - outIronTotal) / baselineIron, 0.0, 1.0) : 1.0,
            .retainedVolatileAndCarbonateFraction =
                baselineSilicate > 0.0
                    ? std::clamp((baselineSilicate - outSilicateForVolatiles - totalSubductedSilicate) /
                                     baselineSilicate,
                                 0.0, 1.0)
                    : 1.0,
            .subductedCarbonateAndFluidFraction =
                baselineSilicate > 0.0 ? std::clamp(totalSubductedSilicate / baselineSilicate, 0.0, 1.0) : 0.0,
            .selfConstituentMask = budget.constituentMask,
        };
        const auto advectionResult = columnStratigraphy::applyConservativeStratigraphyAdvectionForColumnWithPointers(
            columns.stratigraphy, commitPointers.destinationLayers.data(), commitPointers.destinationLayerCount,
            workspace.preCommitStratigraphy, commitPointers.snapshotLayers.data(), commitPointers.snapshotLayerCount,
            columnIndex, selfRetention, incomingContributions);
        recordSubductedAdvectionVolatiles(columns, columnIndex, cellArea, safeCationEnthalpyPerKilogram,
                                          advectionResult, totals, localSubductedCarbonateCarbonDioxide,
                                          localSubductedEvaporiteSalt, localSubductedPoreFluid,
                                          localSubductedSurfaceExchange, localSubductedDeltaVolatileEnergy);
    } else if (!columnsAlreadyHoldPreCommitState) {
        columnStratigraphy::copyUnmutatedColumnStratigraphyWithPointers(
            workspace.preCommitStratigraphy, commitPointers.snapshotLayers.data(), commitPointers.snapshotLayerCount,
            columns.stratigraphy, commitPointers.destinationLayers.data(), commitPointers.destinationLayerCount,
            columnIndex);
    }

    if (budget.outgoingSpreadFelsicKilograms > 0.0) {
        columnStratigraphy::withdrawBasalFelsicFromColumnStratigraphy(
            columns.stratigraphy, columnIndex, budget.outgoingSpreadFelsicKilograms * inverseArea);
    }
    if (budget.incomingSpreadFelsicKilograms > 0.0) {
        columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(columns.stratigraphy, columnIndex, 0.0,
                                                                    budget.incomingSpreadFelsicKilograms * inverseArea,
                                                                    currentTimeGigayears, 0U);
    }
    return hasStratigraphyLateralExchange || budget.outgoingSpreadFelsicKilograms > 0.0 ||
           budget.incomingSpreadFelsicKilograms > 0.0;
}

// Flushes one column's donor-bounded accumulated lateral, offscraping, subduction, and basal-spreading transfers onto
// authoritative 16-layer stratigraphy once per batch, preserving exact (< 1e-15) conservation across all constituents.
[[nodiscard]] inline bool flushBatchedColumnStratigraphyTransfers(
    planetColumns::PlanetColumns& columns, const world::voronoiSphere::VoronoiSphereGrid& grid,
    std::uint32_t columnIndex, double cellArea, double inverseArea, float currentTimeGigayears,
    double safeCationEnthalpyPerKilogram, const CrustalAdvectionWorkspace& workspace,
    const columnStratigraphy::detail::StratigraphyAdvectionCommitPointers& commitPointers,
    CellAdvectionTransferTotals& totals, world::CompensatedSum& localSubductedCarbonateCarbonDioxide,
    world::CompensatedSum& localSubductedEvaporiteSalt, world::CompensatedSum& localSubductedPoreFluid,
    planetColumns::CompensatedSurfaceFluidAndSoluteExchange& localSubductedSurfaceExchange,
    world::CompensatedSum& localSubductedDeltaVolatileEnergy, bool columnsAlreadyHoldPreCommitState = false) noexcept {
    const auto* batchStatesPointer = workspace.cellStratigraphyBatchState.data();
    const auto& selfBatch = batchStatesPointer[columnIndex];
    const auto* preparedCommitPointer = workspace.preparedCommitEdges.data();

    std::array<columnStratigraphy::IncomingAdvectedStackContribution,
               CellAdvectionTransferTotals::maximumIncomingStratigraphyContributions>
        incomingContributions{};
    std::uint8_t incomingCount = 0U;

    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
    const auto& incidentEdges = grid.cellIncidentEdgeIndices[columnIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const double incomingBasalt = selfBatch.accumulatedIncomingBasaltKilograms[slot];
        const double incomingFelsic = selfBatch.accumulatedIncomingFelsicKilograms[slot];
        const double incomingIron = selfBatch.accumulatedIncomingIronKilograms[slot];
        const double incomingOffscraped = selfBatch.accumulatedIncomingOffscrapedFelsicKilograms[slot];
        if (!(incomingBasalt > 0.0) && !(incomingFelsic > 0.0) && !(incomingIron > 0.0) &&
            !(incomingOffscraped > 0.0)) {
            continue;
        }
        const auto& commitEdge = preparedCommitPointer[incidentEdges[slot]];
        const std::uint32_t neighborIndex =
            (commitEdge.firstCellIndex == columnIndex) ? commitEdge.secondCellIndex : commitEdge.firstCellIndex;
        const auto& donorBatch = batchStatesPointer[neighborIndex];
        const double donorBasalt = donorBatch.batchStartBasaltMassKilograms;
        const double donorFelsic = donorBatch.batchStartFelsicMassKilograms;
        const double donorIron = donorBatch.batchStartSurfaceIronMassKilograms;
        const double donorSilicate = donorBasalt + donorFelsic;
        const double donorArea = std::max(grid.cellAreasSquareMeters[neighborIndex], 1.0);
        const double areaRatio = donorArea * inverseArea;

        const double incomingAdvectSilicate = incomingBasalt + incomingFelsic;
        if ((incomingAdvectSilicate > 0.0 || incomingIron > 0.0) &&
            incomingCount < CellAdvectionTransferTotals::maximumIncomingStratigraphyContributions) {
            incomingContributions[incomingCount++] = columnStratigraphy::IncomingAdvectedStackContribution{
                .donorColumnIndex = neighborIndex,
                .areaRatioDonorToReceiver = areaRatio,
                .basaltFractionOfDonor = donorBasalt > 0.0 ? (incomingBasalt / donorBasalt) : 0.0,
                .felsicFractionOfDonor = donorFelsic > 0.0 ? (incomingFelsic / donorFelsic) : 0.0,
                .ironFractionOfDonor = donorIron > 0.0 ? (incomingIron / donorIron) : 0.0,
                .volatileAndCarbonateFractionOfDonor =
                    donorSilicate > 0.0 ? (incomingAdvectSilicate / donorSilicate) : 0.0,
                .accreteOntoTopAsOffscrapedVeneer = false,
                .donorConstituentMask = donorBatch.batchStartStratigraphyConstituentMask,
            };
        }
        if (incomingOffscraped > 0.0 &&
            incomingCount < CellAdvectionTransferTotals::maximumIncomingStratigraphyContributions) {
            incomingContributions[incomingCount++] = columnStratigraphy::IncomingAdvectedStackContribution{
                .donorColumnIndex = neighborIndex,
                .areaRatioDonorToReceiver = areaRatio,
                .basaltFractionOfDonor = 0.0,
                .felsicFractionOfDonor = donorFelsic > 0.0 ? (incomingOffscraped / donorFelsic) : 0.0,
                .ironFractionOfDonor = 0.0,
                .volatileAndCarbonateFractionOfDonor = donorSilicate > 0.0 ? (incomingOffscraped / donorSilicate) : 0.0,
                .accreteOntoTopAsOffscrapedVeneer = true,
                .donorConstituentMask = donorBatch.batchStartStratigraphyConstituentMask,
            };
        }
    }

    const ColumnStratigraphyTransferBudget budget{
        .baselineBasaltMassKilograms = selfBatch.batchStartBasaltMassKilograms,
        .baselineFelsicMassKilograms = selfBatch.batchStartFelsicMassKilograms,
        .baselineSurfaceIronMassKilograms = selfBatch.batchStartSurfaceIronMassKilograms,
        .outgoingBasaltAdvectKilograms = selfBatch.accumulatedOutgoingBasaltAdvectKilograms,
        .outgoingFelsicAdvectKilograms = selfBatch.accumulatedOutgoingFelsicAdvectKilograms,
        .outgoingIronAdvectKilograms = selfBatch.accumulatedOutgoingIronAdvectKilograms,
        .outgoingSilicateAdvectKilograms = selfBatch.accumulatedOutgoingSilicateAdvectKilograms,
        .outgoingOffscrapedFelsicKilograms = selfBatch.accumulatedOutgoingOffscrapedFelsicKilograms,
        .outgoingSpreadFelsicKilograms = selfBatch.accumulatedOutgoingSpreadFelsicKilograms,
        .incomingSpreadFelsicKilograms = selfBatch.accumulatedIncomingSpreadFelsicKilograms,
        .subductedBasaltKilograms = selfBatch.accumulatedSubductedBasaltKilograms,
        .subductedVeneerFelsicKilograms = selfBatch.accumulatedSubductedVeneerFelsicKilograms,
        .subductedSurfaceIronKilograms = selfBatch.accumulatedSubductedSurfaceIronKilograms,
        .constituentMask = selfBatch.batchStartStratigraphyConstituentMask,
    };
    const std::span<const columnStratigraphy::IncomingAdvectedStackContribution> incomingSpan(
        incomingContributions.data(), incomingCount);
    return applyColumnStratigraphyAdvectionAndSpreading(
        columns, columnIndex, cellArea, inverseArea, currentTimeGigayears, safeCationEnthalpyPerKilogram, workspace,
        commitPointers, budget, incomingSpan, totals, localSubductedCarbonateCarbonDioxide, localSubductedEvaporiteSalt,
        localSubductedPoreFluid, localSubductedSurfaceExchange, localSubductedDeltaVolatileEnergy,
        columnsAlreadyHoldPreCommitState);
}

} // namespace derivean::simulation::columnTectonics::detail
