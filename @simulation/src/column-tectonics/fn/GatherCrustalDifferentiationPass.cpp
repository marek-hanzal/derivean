#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-tectonics/fn/BuildCellDifferentiationCommitInputs.hpp"
#include "column-tectonics/fn/ColumnPhaseEnthalpyBridge.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DepositMetallicIronToCore.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

void gatherAndCommitCrustalDifferentiationPass(planetColumns::PlanetColumns& columns,
                                               const planetColumns::CompactColumnGridGeometry&, bool hasAnyActiveArc,
                                               CrustalDifferentiationWorkspace& workspace,
                                               ColumnTectonicsStepSummary& summary, core::WorkQueue* workQueue,
                                               ColumnSurfaceResurfacingOutput* surfaceResurfacingOut,
                                               double elapsedSeconds) {
    const std::uint32_t cellCount = columns.columnCount();
    const std::uint8_t* baseFlagsPointer = workspace.cellBaseActivityFlags.data();
    const double* incomingArcMassPointer = workspace.cellIncomingArcMass.data();
    const float emplacementTimeGigayears =
        static_cast<float>(std::max(0.0, elapsedSeconds / (1.0e9 * chronology::secondsPerJulianYear)));
    const double safeCationEnthalpyPerKilogram = computeSafeSubductionCationEnthalpyPerKilogram(columns);

    // Reserve two extra horizon slots before parallel Pass 3 so worker threads never resize stratigraphy.layers.
    columnStratigraphy::reserveAdditionalStratigraphySlots(columns.stratigraphy, 2U);

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localArcProduced{};
            world::CompensatedSum localArcheanCratonProduced{};
            world::CompensatedSum localOverflowRecycled{};
            world::CompensatedSum localDestroyedVegetationCarbon{};
            world::CompensatedSum localRecycledCarbonateCarbonDioxide{};
            world::CompensatedSum localRecycledEvaporiteSalt{};
            world::CompensatedSum localRecycledPoreFluid{};
            planetColumns::CompensatedSurfaceFluidAndSoluteExchange localRecycledSurfaceExchange{};
            world::CompensatedSum localDeltaVolatileEnergy{};
            world::CompensatedSum localSegregatedCoreIronMass{};
            world::CompensatedSum localSegregatedCoreIronEnergy{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t selfCell = static_cast<std::uint32_t>(cellIndex);
                const std::uint8_t baseFlag = baseFlagsPointer[selfCell];
                const double incomingArcMass = hasAnyActiveArc ? incomingArcMassPointer[selfCell] : 0.0;
                if (baseFlag == 0U && !(incomingArcMass > 0.0)) {
                    continue;
                }

                const CellDifferentiationCommitInputs commitInputs = buildCellDifferentiationCommitInputs(
                    columns, workspace, selfCell, baseFlag, incomingArcMass, emplacementTimeGigayears, localArcProduced,
                    localArcheanCratonProduced, localOverflowRecycled);

                if (commitInputs.basaltChangeKilograms == 0.0 && commitInputs.felsicChangeKilograms == 0.0 &&
                    commitInputs.mantleChangeKilograms == 0.0 && commitInputs.freshRidgeFraction == 0.0 &&
                    commitInputs.decompressionMeltMassKilograms == 0.0 && commitInputs.recycleFraction == 0.0 &&
                    commitInputs.delaminatedLithosphereMeters == 0.0 &&
                    commitInputs.localSubductedIronFraction == 0.0 &&
                    commitInputs.delaminatedSurfaceIronMassKilograms == 0.0) {
                    continue;
                }

                const CellDifferentiationCommitResult commitResult = commitCellDifferentiationColumnState(
                    columns, selfCell, commitInputs, safeCationEnthalpyPerKilogram, surfaceResurfacingOut);
                if (commitResult.destroyedVegetationCarbonKilograms > 0.0) {
                    world::accumulate(localDestroyedVegetationCarbon, commitResult.destroyedVegetationCarbonKilograms);
                }
                if (commitResult.recycledCarbonateCarbonDioxideKilograms > 0.0) {
                    world::accumulate(localRecycledCarbonateCarbonDioxide,
                                      commitResult.recycledCarbonateCarbonDioxideKilograms);
                }
                if (commitResult.recycledEvaporiteSaltKilograms > 0.0) {
                    world::accumulate(localRecycledEvaporiteSalt, commitResult.recycledEvaporiteSaltKilograms);
                }
                if (commitResult.recycledPoreFluidMassKilograms > 0.0) {
                    world::accumulate(localRecycledPoreFluid, commitResult.recycledPoreFluidMassKilograms);
                }
                localRecycledSurfaceExchange.accumulate(commitResult.surfaceSoluteExchange);
                if (commitResult.deltaVolatileInternalEnergyJoules != 0.0) {
                    world::accumulate(localDeltaVolatileEnergy, commitResult.deltaVolatileInternalEnergyJoules);
                }
                if (commitResult.segregatedCoreIronMassKilograms > 0.0) {
                    world::accumulate(localSegregatedCoreIronMass, commitResult.segregatedCoreIronMassKilograms);
                }
                if (commitResult.segregatedCoreIronEnergyJoules > 0.0) {
                    world::accumulate(localSegregatedCoreIronEnergy, commitResult.segregatedCoreIronEnergyJoules);
                }
            }
            workspace.chunkArcProduced[chunkIndex] = world::combined(localArcProduced);
            workspace.chunkArcheanTtgProduced[chunkIndex] = world::combined(localArcheanCratonProduced);
            workspace.chunkOverflowRecycled[chunkIndex] = world::combined(localOverflowRecycled);
            workspace.chunkBuriedVegetationCarbon[chunkIndex] = world::combined(localDestroyedVegetationCarbon);
            workspace.chunkRecycledCarbonateCarbonDioxide[chunkIndex] =
                world::combined(localRecycledCarbonateCarbonDioxide);
            workspace.chunkRecycledEvaporiteSalt[chunkIndex] = world::combined(localRecycledEvaporiteSalt);
            workspace.chunkRecycledPoreFluid[chunkIndex] = world::combined(localRecycledPoreFluid);
            workspace.chunkRecycledSurfaceExchange[chunkIndex] = localRecycledSurfaceExchange.combined();
            workspace.chunkDeltaVolatileEnergy[chunkIndex] = world::combined(localDeltaVolatileEnergy);
            workspace.chunkSegregatedCoreIronMass[chunkIndex] = world::combined(localSegregatedCoreIronMass);
            workspace.chunkSegregatedCoreIronEnergy[chunkIndex] = world::combined(localSegregatedCoreIronEnergy);
        });

    const double totalDestroyedVegetationCarbon =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkBuriedVegetationCarbon);
    if (totalDestroyedVegetationCarbon > 0.0) {
        reconcileTectonicDestroyedVegetationCarbon(columns, totalDestroyedVegetationCarbon);
    }
    const double totalRecycledCarbonate =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkRecycledCarbonateCarbonDioxide);
    const double totalRecycledEvaporiteSalt =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkRecycledEvaporiteSalt);
    const double totalRecycledPoreFluid = planetColumns::sumDeterministicChunkTotals(workspace.chunkRecycledPoreFluid);
    const auto totalRecycledSurfaceExchange =
        planetColumns::sumDeterministicSurfaceExchangeChunks(workspace.chunkRecycledSurfaceExchange);
    const double totalDeltaVolatileEnergy =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkDeltaVolatileEnergy);
    reconcileTectonicRecycledCarbonateAndPoreFluid(columns, totalRecycledCarbonate, totalRecycledPoreFluid,
                                                   totalRecycledEvaporiteSalt, totalRecycledSurfaceExchange,
                                                   totalDeltaVolatileEnergy);
    summary.locallyRecycledCarbonateCarbonDioxideKilograms += totalRecycledCarbonate;
    summary.locallyRecycledPoreFluidMassKilograms += totalRecycledPoreFluid;

    const double totalSegregatedCoreIronMass =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSegregatedCoreIronMass);
    const double totalSegregatedCoreIronEnergy =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSegregatedCoreIronEnergy);
    if (totalSegregatedCoreIronMass > 0.0 || totalSegregatedCoreIronEnergy > 0.0) {
        planetColumns::depositMetallicIronIntoCoreReservoir(columns, totalSegregatedCoreIronMass,
                                                            totalSegregatedCoreIronEnergy, true);
        summary.segregatedCoreIronMassKilograms += totalSegregatedCoreIronMass;
    }

    summary.ridgeBasaltEmplacedKilograms += planetColumns::sumDeterministicChunkTotals(workspace.chunkRidgeEmplaced);
    summary.decompressionMeltEmplacedKilograms +=
        planetColumns::sumDeterministicChunkTotals(workspace.chunkDecompressionMeltEmplaced);
    summary.subductedBasaltRecycledKilograms +=
        planetColumns::sumDeterministicChunkTotals(workspace.chunkBasaltRecycled) +
        planetColumns::sumDeterministicChunkTotals(workspace.chunkEdgeSubductedBasalt) +
        planetColumns::sumDeterministicChunkTotals(workspace.chunkOverflowRecycled);
    summary.arcFelsicProducedKilograms += planetColumns::sumDeterministicChunkTotals(workspace.chunkArcProduced);
    summary.archeanTtgFelsicProducedKilograms +=
        planetColumns::sumDeterministicChunkTotals(workspace.chunkArcheanTtgProduced);
}

} // namespace derivean::simulation::columnTectonics::detail
