#include "column-tectonics/fn/CrustalAdvectionStages.hpp"

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvectionPointers.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"
#include "column-tectonics/fn/ColumnPhaseEnthalpyBridge.hpp"
#include "column-tectonics/fn/CommitCrustalAdvectionBlock.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "column-tectonics/fn/GatherCrustalAdvectionTransfers.hpp"
#include "column-tectonics/fn/RecordSubductedAdvectionVolatiles.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DepositMetallicIronToCore.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnTectonics::detail {

void commitCrustalAdvectionSubstep(planetColumns::PlanetColumns& columns,
                                   const CrustalAdvectionSubstepFlags& substepFlags,
                                   std::uint8_t globalActiveLithologyMask, double substepDuration,
                                   std::size_t cellChunkSize, CrustalAdvectionWorkspace& workspace,
                                   ColumnTectonicsStepSummary& summary, core::WorkQueue* workQueue,
                                   ColumnSurfaceResurfacingOutput* surfaceResurfacingOut, double elapsedSeconds) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const auto* snapshotsPointer = workspace.cellSnapshots.data();
    const bool hasAnySurfaceIron = substepFlags.hasAnySurfaceIron;
    const double* cellAreasPointer = grid.cellAreasSquareMeters.data();
    const float currentTimeGigayears =
        static_cast<float>(std::max(0.0, elapsedSeconds / (1.0e9 * chronology::secondsPerJulianYear)));
    const double safeCationEnthalpyPerKilogram = computeSafeSubductionCationEnthalpyPerKilogram(columns);

    columnStratigraphy::reserveAdditionalStratigraphySlots(columns.stratigraphy, 2U);
    columnStratigraphy::preparePingPongStratigraphyBuffers(columns.stratigraphy, workspace.preCommitStratigraphy,
                                                           workspace.spareStratigraphyLayers);
    columnStratigraphy::swapActiveStratigraphyLayersWithPingPong(columns.stratigraphy, workspace.preCommitStratigraphy);
    const auto sharedDerivedOutputs = planetColumns::buildStratigraphyDerivedOutputBuffers(columns);
    const auto commitPointers = columnStratigraphy::detail::buildStratigraphyAdvectionCommitPointers(
        columns.stratigraphy, workspace.preCommitStratigraphy);

    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localSubductedVegetationCarbon{};
            world::CompensatedSum localSubductedCarbonateCarbonDioxide{};
            world::CompensatedSum localSubductedEvaporiteSalt{};
            world::CompensatedSum localSubductedPoreFluid{};
            planetColumns::CompensatedSurfaceFluidAndSoluteExchange localSubductedSurfaceExchange{};
            world::CompensatedSum localSubductedDeltaVolatileEnergy{};
            world::CompensatedSum localSubductedCoreIronMass{};
            world::CompensatedSum localSubductedCoreIronEnergy{};
            thread_local CrustalAdvectionCommitTileScratch tile{};

            for (std::size_t blockBegin = beginIndex; blockBegin < endIndex;
                 blockBegin += crustalAdvectionCommitTileColumnCount) {
                const std::size_t blockEnd = std::min(blockBegin + crustalAdvectionCommitTileColumnCount, endIndex);
                const std::size_t blockCount = blockEnd - blockBegin;
                std::uint64_t mutatedMask = 0ULL;

                for (std::size_t offset = 0U; offset < blockCount; ++offset) {
                    const std::uint32_t columnIndex = static_cast<std::uint32_t>(blockBegin + offset);
                    const auto& selfSnapshot = snapshotsPointer[columnIndex];
                    const double cellArea = std::max(cellAreasPointer[columnIndex], 1.0);
                    const double inverseArea = 1.0 / cellArea;
                    const double oldBasalt = selfSnapshot.basaltMassKilograms;
                    const double oldFelsic = selfSnapshot.felsicMassKilograms;
                    const double oldSurfaceIron = selfSnapshot.surfaceIronMassKilograms;
                    const double oldSilicate = oldBasalt + oldFelsic;
                    const double oldCrustMass = oldSilicate + oldSurfaceIron;
                    const double oldAgeMass = oldCrustMass * selfSnapshot.crustAgeSeconds;

                    CellAdvectionTransferTotals totals = gatherCellCrustalAdvectionTransfersInline(
                        grid, columnIndex, workspace, substepFlags, globalActiveLithologyMask);

                    const double totalEdgeSubductedSilicateMass =
                        totals.edgeSubductedBasaltMassKilograms + totals.edgeSubductedVeneerFelsicMassKilograms;
                    const double totalEdgeSubductedIronMass =
                        hasAnySurfaceIron ? totals.edgeSubductedSurfaceIronMassKilograms : 0.0;
                    const double totalEdgeSubductedMass = totalEdgeSubductedSilicateMass + totalEdgeSubductedIronMass;
                    const double preSubductionCrustMass =
                        oldCrustMass + totals.basaltDeltaKilograms + totals.felsicDeltaKilograms +
                        (hasAnySurfaceIron ? totals.surfaceIronDeltaKilograms : 0.0) + totalEdgeSubductedMass;
                    const double preSubductionCrustEnergy =
                        std::max(0.0, columns.crustInternalEnergyJoules[columnIndex] + totals.crustEnergyDeltaJoules);
                    double remainingCrustMassForSubduction = std::max(preSubductionCrustMass, totalEdgeSubductedMass);
                    double remainingCrustEnergyForSubduction = preSubductionCrustEnergy;
                    if (totalEdgeSubductedSilicateMass > 0.0) {
                        const double preSubductionSpecificEnergy =
                            remainingCrustEnergyForSubduction / remainingCrustMassForSubduction;
                        const double subductedEnergyJoules = computeConservativeCrustToMantleTransferEnergyJoules(
                            selfSnapshot.crustTemperatureKelvin, preSubductionSpecificEnergy,
                            remainingCrustMassForSubduction, remainingCrustEnergyForSubduction,
                            totalEdgeSubductedSilicateMass);
                        totals.crustEnergyDeltaJoules -= subductedEnergyJoules;
                        totals.mantleEnergyDeltaJoules += subductedEnergyJoules;
                        totals.ageMassDeltaKilogramSeconds -=
                            totalEdgeSubductedSilicateMass * selfSnapshot.crustAgeSeconds;
                        remainingCrustMassForSubduction =
                            std::max(0.0, remainingCrustMassForSubduction - totalEdgeSubductedSilicateMass);
                        remainingCrustEnergyForSubduction =
                            std::max(0.0, remainingCrustEnergyForSubduction - subductedEnergyJoules);
                    }
                    if (totalEdgeSubductedIronMass > 0.0) {
                        const double subductedIronEnergyJoules =
                            planetColumns::computeConservativeCrustMetallicIronTransferEnergyJoules(
                                selfSnapshot.crustTemperatureKelvin, columns.surfaceLiquidFraction[columnIndex],
                                std::max(remainingCrustMassForSubduction, totalEdgeSubductedIronMass),
                                remainingCrustEnergyForSubduction, totalEdgeSubductedIronMass);
                        totals.crustEnergyDeltaJoules -= subductedIronEnergyJoules;
                        totals.ageMassDeltaKilogramSeconds -= totalEdgeSubductedIronMass * selfSnapshot.crustAgeSeconds;
                        world::accumulate(localSubductedCoreIronMass, totalEdgeSubductedIronMass);
                        world::accumulate(localSubductedCoreIronEnergy, subductedIronEnergyJoules);
                    }
                    workspace.cellEdgeSubductedBasaltMassKilograms[columnIndex] =
                        totals.edgeSubductedBasaltMassKilograms;

                    const bool hasStratigraphyLateralExchange =
                        totals.incomingStratigraphyContributionCount > 0U ||
                        totals.outgoingBasaltAdvectKilograms > 0.0 || totals.outgoingFelsicAdvectKilograms > 0.0 ||
                        totals.outgoingIronAdvectKilograms > 0.0 || totals.outgoingOffscrapedFelsicKilograms > 0.0 ||
                        totalEdgeSubductedMass > 0.0;
                    if (hasStratigraphyLateralExchange) {
                        const double outBasaltTotal =
                            totals.outgoingBasaltAdvectKilograms + totals.edgeSubductedBasaltMassKilograms;
                        const double outFelsicTotal = totals.outgoingFelsicAdvectKilograms +
                                                      totals.edgeSubductedVeneerFelsicMassKilograms +
                                                      totals.outgoingOffscrapedFelsicKilograms;
                        const double outIronTotal = totals.outgoingIronAdvectKilograms + totalEdgeSubductedIronMass;
                        const double outSilicateForVolatiles =
                            totals.outgoingSilicateAdvectKilograms + totals.outgoingOffscrapedFelsicKilograms;
                        const columnStratigraphy::SelfRetentionAdvectionFractions selfRetention{
                            .retainedBasaltFraction =
                                oldBasalt > 0.0 ? std::clamp((oldBasalt - outBasaltTotal) / oldBasalt, 0.0, 1.0) : 1.0,
                            .retainedFelsicFraction =
                                oldFelsic > 0.0 ? std::clamp((oldFelsic - outFelsicTotal) / oldFelsic, 0.0, 1.0) : 1.0,
                            .retainedIronFraction =
                                oldSurfaceIron > 0.0
                                    ? std::clamp((oldSurfaceIron - outIronTotal) / oldSurfaceIron, 0.0, 1.0)
                                    : 1.0,
                            .retainedVolatileAndCarbonateFraction =
                                oldSilicate > 0.0 ? std::clamp((oldSilicate - outSilicateForVolatiles -
                                                                totalEdgeSubductedSilicateMass) /
                                                                   oldSilicate,
                                                               0.0, 1.0)
                                                  : 1.0,
                            .subductedCarbonateAndFluidFraction =
                                oldSilicate > 0.0 ? std::clamp(totalEdgeSubductedSilicateMass / oldSilicate, 0.0, 1.0)
                                                  : 0.0,
                            .selfConstituentMask = selfSnapshot.activeStratigraphyConstituentMask,
                        };
                        const std::span<const columnStratigraphy::IncomingAdvectedStackContribution> incomingSpan(
                            totals.incomingStratigraphyContributions.data(),
                            totals.incomingStratigraphyContributionCount);
                        const auto advectionResult =
                            columnStratigraphy::applyConservativeStratigraphyAdvectionForColumnWithPointers(
                                columns.stratigraphy, commitPointers.destinationLayers.data(),
                                commitPointers.destinationLayerCount, workspace.preCommitStratigraphy,
                                commitPointers.snapshotLayers.data(), commitPointers.snapshotLayerCount, columnIndex,
                                selfRetention, incomingSpan);
                        recordSubductedAdvectionVolatiles(
                            columns, columnIndex, cellArea, safeCationEnthalpyPerKilogram, advectionResult, totals,
                            localSubductedCarbonateCarbonDioxide, localSubductedEvaporiteSalt, localSubductedPoreFluid,
                            localSubductedSurfaceExchange, localSubductedDeltaVolatileEnergy);
                    } else {
                        columnStratigraphy::copyUnmutatedColumnStratigraphyWithPointers(
                            workspace.preCommitStratigraphy, commitPointers.snapshotLayers.data(),
                            commitPointers.snapshotLayerCount, columns.stratigraphy,
                            commitPointers.destinationLayers.data(), commitPointers.destinationLayerCount, columnIndex);
                    }
                    if (totals.outgoingSpreadFelsicKilograms > 0.0) {
                        columnStratigraphy::withdrawBasalFelsicFromColumnStratigraphy(
                            columns.stratigraphy, columnIndex, totals.outgoingSpreadFelsicKilograms * inverseArea);
                    }
                    if (totals.incomingSpreadFelsicKilograms > 0.0) {
                        columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(
                            columns.stratigraphy, columnIndex, 0.0, totals.incomingSpreadFelsicKilograms * inverseArea,
                            currentTimeGigayears, 0U);
                    }
                    if (hasStratigraphyLateralExchange || totals.outgoingSpreadFelsicKilograms > 0.0 ||
                        totals.incomingSpreadFelsicKilograms > 0.0) {
                        mutatedMask |= (1ULL << offset);
                    }
                    tile.totals[offset] = totals;
                    tile.totalEdgeSubductedMass[offset] = totalEdgeSubductedMass;
                    tile.preSubductionCrustMass[offset] = preSubductionCrustMass;
                    tile.oldAgeMass[offset] = oldAgeMass;
                    tile.cellAreas[offset] = cellArea;
                    tile.inverseAreas[offset] = inverseArea;
                }

                columnStratigraphy::evaluateAndWriteColumnStratigraphyDerivedMaskWithPointers(
                    columns.stratigraphy, commitPointers.destinationDerivedLayers.data(),
                    commitPointers.destinationLayerCount, blockBegin, mutatedMask, sharedDerivedOutputs);
                finalizeCrustalAdvectionCommitTileScalars(
                    columns, blockBegin, blockCount, globalActiveLithologyMask, substepDuration, tile, workspace,
                    commitPointers.destinationLayers.data(), commitPointers.destinationLayerCount,
                    surfaceResurfacingOut, localSubductedVegetationCarbon);
            }
            workspace.chunkSubductedVegetationCarbon[chunkIndex] = world::combined(localSubductedVegetationCarbon);
            workspace.chunkSubductedCarbonateCarbonDioxide[chunkIndex] =
                world::combined(localSubductedCarbonateCarbonDioxide);
            workspace.chunkSubductedEvaporiteSalt[chunkIndex] = world::combined(localSubductedEvaporiteSalt);
            workspace.chunkSubductedPoreFluid[chunkIndex] = world::combined(localSubductedPoreFluid);
            workspace.chunkSubductedSurfaceExchange[chunkIndex] = localSubductedSurfaceExchange.combined();
            workspace.chunkSubductedDeltaVolatileEnergy[chunkIndex] =
                world::combined(localSubductedDeltaVolatileEnergy);
            workspace.chunkSubductedCoreIronMass[chunkIndex] = world::combined(localSubductedCoreIronMass);
            workspace.chunkSubductedCoreIronEnergy[chunkIndex] = world::combined(localSubductedCoreIronEnergy);
        });

    const double totalSubductedVegetationCarbon =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSubductedVegetationCarbon);
    if (totalSubductedVegetationCarbon > 0.0) {
        reconcileTectonicDestroyedVegetationCarbon(columns, totalSubductedVegetationCarbon);
    }
    const double totalSubductedCarbonate =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSubductedCarbonateCarbonDioxide);
    const double totalSubductedPoreFluid =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSubductedPoreFluid);
    reconcileTectonicRecycledCarbonateAndPoreFluid(
        columns, totalSubductedCarbonate, totalSubductedPoreFluid,
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSubductedEvaporiteSalt),
        planetColumns::sumDeterministicSurfaceExchangeChunks(workspace.chunkSubductedSurfaceExchange),
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSubductedDeltaVolatileEnergy));
    summary.locallyRecycledCarbonateCarbonDioxideKilograms += totalSubductedCarbonate;
    summary.locallyRecycledPoreFluidMassKilograms += totalSubductedPoreFluid;
    const double totalSubductedCoreIronMass =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSubductedCoreIronMass);
    const double totalSubductedCoreIronEnergy =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSubductedCoreIronEnergy);
    if (totalSubductedCoreIronMass > 0.0 || totalSubductedCoreIronEnergy > 0.0) {
        planetColumns::depositMetallicIronIntoCoreReservoir(columns, totalSubductedCoreIronMass,
                                                            totalSubductedCoreIronEnergy, true);
        summary.segregatedCoreIronMassKilograms += totalSubductedCoreIronMass;
    }
}

} // namespace derivean::simulation::columnTectonics::detail
