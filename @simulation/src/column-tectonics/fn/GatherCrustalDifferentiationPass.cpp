// Cohesive sparse tectonic differentiation gather-and-commit driver (264 lines): combines overriding arc inflows,
// local anatectic recycling, volatile reconciliation, and deterministic subducted/delaminated core-iron segregation.
#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-tectonics/fn/ColumnPhaseEnthalpyBridge.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DepositMetallicIronToCore.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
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
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::uint8_t* baseFlagsPointer = workspace.cellBaseActivityFlags.data();
    const std::uint8_t* hasArcPointer = workspace.cellHasOverridingArc.data();
    const double* incomingArcMassPointer = workspace.cellIncomingArcMass.data();
    const float emplacementTimeGigayears =
        static_cast<float>(std::max(0.0, elapsedSeconds / (1.0e9 * chronology::secondsPerJulianYear)));

    // Reserve two extra horizon slots before parallel Pass 3 so worker threads never resize stratigraphy.layers.
    columnStratigraphy::reserveAdditionalStratigraphySlots(columns.stratigraphy, 2U);

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localArcProduced{};
            world::CompensatedSum localArcheanCratonProduced{};
            world::CompensatedSum localOverflowRecycled{};
            world::CompensatedSum localDestroyedVegetationCarbon{};
            world::CompensatedSum localRecycledCarbonateCarbonDioxide{};
            world::CompensatedSum localRecycledPoreFluid{};
            world::CompensatedSum localSegregatedCoreIronMass{};
            world::CompensatedSum localSegregatedCoreIronEnergy{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t selfCell = static_cast<std::uint32_t>(cellIndex);
                const std::uint8_t baseFlag = baseFlagsPointer[selfCell];
                const double incomingArcMass = hasAnyActiveArc ? incomingArcMassPointer[selfCell] : 0.0;
                if (baseFlag == 0U && !(incomingArcMass > 0.0)) {
                    continue;
                }

                CellDifferentiationCommitInputs commitInputs{};
                commitInputs.emplacementTimeGigayears = emplacementTimeGigayears;
                if (baseFlag != 0U) {
                    commitInputs.basaltChangeKilograms += workspace.baseBasaltDelta[selfCell];
                    commitInputs.felsicChangeKilograms += workspace.baseFelsicDelta[selfCell];
                    commitInputs.mantleChangeKilograms += workspace.baseMantleDelta[selfCell];
                    commitInputs.crustEnergyChangeJoules += workspace.baseCrustEnergyDelta[selfCell];
                    commitInputs.mantleEnergyChangeJoules += workspace.baseMantleEnergyDelta[selfCell];
                    if ((baseFlag & CrustalDifferentiationWorkspace::activityRidgeBit) != 0U) {
                        commitInputs.freshRidgeFraction = workspace.cellFreshRidgeFraction[selfCell];
                        commitInputs.ridgeEmplacedMassKilograms = workspace.cellRidgeEmplacedMass[selfCell];
                    }
                    if ((baseFlag & CrustalDifferentiationWorkspace::activityDecompressionMeltBit) != 0U) {
                        commitInputs.decompressionMeltMassKilograms = workspace.cellDecompressionMeltMass[selfCell];
                    }
                    if ((baseFlag & CrustalDifferentiationWorkspace::activityArcheanTtgBit) != 0U) {
                        commitInputs.archeanCratonMassKilograms = workspace.cellArcheanTtgMass[selfCell];
                        commitInputs.archeanCratonMeltedBasaltMassKilograms =
                            workspace.cellArcheanTtgMeltedBasaltMass[selfCell];
                        world::accumulate(localArcheanCratonProduced, commitInputs.archeanCratonMassKilograms);
                    }
                    if ((baseFlag & CrustalDifferentiationWorkspace::activityDelaminationBit) != 0U) {
                        commitInputs.delaminatedBasaltMassKilograms = workspace.cellDelaminatedBasaltMass[selfCell];
                        commitInputs.delaminatedSurfaceIronMassKilograms =
                            workspace.cellDelaminatedSurfaceIronMass[selfCell];
                        commitInputs.delaminatedLithosphereMeters =
                            workspace.cellDelaminatedLithosphereMeters[selfCell];
                    }
                    commitInputs.segregatedCoreIronEnergyJoules = workspace.cellSegregatedCoreIronEnergy[selfCell];
                }

                // Extract incoming overriding-plate subduction arc magma from overriding mantle wedge, accounting for
                // Katz et al. (2003) melting latent heat and c_{p,mantle} <-> c_{p,crust} enthalpy closure.
                if (incomingArcMass > 0.0) {
                    const double availableMantleEnergyJoules = std::max(
                        0.0, columns.mantleInternalEnergyJoules[selfCell] + commitInputs.mantleEnergyChangeJoules);
                    const double magmaticArcEnergyJoules = computeConservativeMantleToCrustMeltEnergyJoules(
                        columns.mantleTemperatureKelvin[selfCell], workspace.cellMantleSpecificEnergy[selfCell],
                        availableMantleEnergyJoules, incomingArcMass, 1.0);
                    commitInputs.incomingArcFelsicMassKilograms = incomingArcMass;
                    commitInputs.felsicChangeKilograms += incomingArcMass;
                    commitInputs.mantleChangeKilograms -= incomingArcMass;
                    commitInputs.crustEnergyChangeJoules += magmaticArcEnergyJoules;
                    commitInputs.mantleEnergyChangeJoules -= magmaticArcEnergyJoules;
                }

                if ((baseFlag & CrustalDifferentiationWorkspace::activitySubductionBit) != 0U) {
                    commitInputs.recycleFraction = workspace.cellSubductionFelsicRecycleFraction[selfCell];
                    commitInputs.surfaceRecycleFraction = workspace.cellSurfaceRecycleFraction[selfCell];
                    commitInputs.localSubductionVolatileRecycleFraction =
                        workspace.cellLocalSubductionVolatileRecycleFraction[selfCell];
                    commitInputs.localRecycledBasaltMassKilograms = workspace.cellLocalRecycledBasaltMass[selfCell];
                    commitInputs.localRecycledFelsicMassKilograms = workspace.cellLocalRecycledFelsicMass[selfCell];
                    commitInputs.localSubductedIronFraction = workspace.cellLocalSubductedIronFraction[selfCell];
                    const double totalArcFelsicMass = workspace.cellArcFelsicMass[selfCell];
                    const double localArcFelsicMass = workspace.cellLocalArcFelsicMass[selfCell];
                    if (totalArcFelsicMass > 0.0) {
                        double distributedMass = 0.0;
                        if (hasArcPointer[selfCell] != 0U) {
                            const std::uint8_t targetCount = workspace.cellArcTargetCount[selfCell];
                            const auto& targetCells = workspace.cellArcTargetCells[selfCell];
                            const auto& rawShares = workspace.cellArcRawShares[selfCell];
                            for (std::uint8_t slot = 0U; slot < targetCount; ++slot) {
                                const double rawShare = rawShares[slot];
                                if (!(rawShare > 0.0)) {
                                    continue;
                                }
                                const std::uint32_t targetCell = targetCells[slot];
                                const double share = rawShare * workspace.cellIncomingArcLimiter[targetCell];
                                if (share > 0.0) {
                                    distributedMass += share;
                                }
                            }
                        }

                        // Edge-subducted basalt already entered mantle[selfCell] during advection; only the
                        // localArcFelsicMass held out of Pass 1 local recycling must be closed on selfCell between
                        // deep-root local anatexis (felsic > 12 km) and return to mantle[selfCell].
                        double localFelsic = 0.0;
                        if (localArcFelsicMass > 0.0) {
                            const double localDistributed =
                                distributedMass * std::clamp(localArcFelsicMass / totalArcFelsicMass, 0.0, 1.0);
                            const double remainingLocalArc = std::max(0.0, localArcFelsicMass - localDistributed);
                            const double area = std::max(grid.cellAreasSquareMeters[selfCell], 1.0);
                            const double selfTotalCrust = std::max(columns.basaltThicknessMeters[selfCell] +
                                                                       columns.felsicThicknessMeters[selfCell],
                                                                   selfCell < columns.crustalTotalThicknessMeters.size()
                                                                       ? columns.crustalTotalThicknessMeters[selfCell]
                                                                       : 0.0);
                            const double selfArcCeilingMeters = workspace.cellSelfArcCeilingMeters[selfCell];
                            const double localCapacity =
                                std::max(0.0, selfArcCeilingMeters - selfTotalCrust) * felsicDensity * area;
                            const double remainingLocalCapacity =
                                std::max(0.0, localCapacity - commitInputs.incomingArcFelsicMassKilograms -
                                                  workspace.cellArcheanTtgMass[selfCell]);
                            const bool hasLocalAnatecticRoot = columns.felsicThicknessMeters[selfCell] > 12'000.0;
                            localFelsic =
                                hasLocalAnatecticRoot ? std::min(remainingLocalArc, remainingLocalCapacity) : 0.0;
                            const double localOverflow = std::max(0.0, remainingLocalArc - localFelsic);
                            const double localToMantleMass = std::max(0.0, localArcFelsicMass - localFelsic);

                            commitInputs.localAnatecticFelsicMassKilograms = localFelsic;
                            commitInputs.felsicChangeKilograms += localFelsic;
                            if (localToMantleMass > 0.0) {
                                const double currentCrustEnergyJoules =
                                    std::max(0.0, columns.crustInternalEnergyJoules[selfCell] +
                                                      commitInputs.crustEnergyChangeJoules);
                                const double currentCrustMassKilograms = std::max(
                                    localToMantleMass, columns.basaltMassKilograms[selfCell] +
                                                           columns.felsicMassKilograms[selfCell] +
                                                           columns.surfaceIronMassKilograms[selfCell] +
                                                           commitInputs.basaltChangeKilograms +
                                                           commitInputs.felsicChangeKilograms + localToMantleMass);
                                const double remainingCrustSpecificEnergy =
                                    currentCrustMassKilograms > 0.0
                                        ? (currentCrustEnergyJoules / currentCrustMassKilograms)
                                        : 0.0;
                                const double returnedSlabEnergyJoules =
                                    computeConservativeCrustToMantleTransferEnergyJoules(
                                        columns.crustTemperatureKelvin[selfCell], remainingCrustSpecificEnergy,
                                        currentCrustMassKilograms, currentCrustEnergyJoules, localToMantleMass);
                                commitInputs.mantleChangeKilograms += localToMantleMass;
                                commitInputs.crustEnergyChangeJoules -= returnedSlabEnergyJoules;
                                commitInputs.mantleEnergyChangeJoules += returnedSlabEnergyJoules;
                            }
                            if (localOverflow > 0.0) {
                                world::accumulate(localOverflowRecycled, localOverflow);
                            }
                        }
                        world::accumulate(localArcProduced, distributedMass + localFelsic);
                    }
                }

                if (commitInputs.basaltChangeKilograms == 0.0 && commitInputs.felsicChangeKilograms == 0.0 &&
                    commitInputs.mantleChangeKilograms == 0.0 && commitInputs.freshRidgeFraction == 0.0 &&
                    commitInputs.decompressionMeltMassKilograms == 0.0 && commitInputs.recycleFraction == 0.0 &&
                    commitInputs.delaminatedLithosphereMeters == 0.0 &&
                    commitInputs.localSubductedIronFraction == 0.0 &&
                    commitInputs.delaminatedSurfaceIronMassKilograms == 0.0) {
                    continue;
                }

                const CellDifferentiationCommitResult commitResult =
                    commitCellDifferentiationColumnState(columns, selfCell, commitInputs, surfaceResurfacingOut);
                if (commitResult.destroyedVegetationCarbonKilograms > 0.0) {
                    world::accumulate(localDestroyedVegetationCarbon, commitResult.destroyedVegetationCarbonKilograms);
                }
                if (commitResult.recycledCarbonateCarbonDioxideKilograms > 0.0) {
                    world::accumulate(localRecycledCarbonateCarbonDioxide,
                                      commitResult.recycledCarbonateCarbonDioxideKilograms);
                }
                if (commitResult.recycledPoreFluidMassKilograms > 0.0) {
                    world::accumulate(localRecycledPoreFluid, commitResult.recycledPoreFluidMassKilograms);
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
            workspace.chunkRecycledPoreFluid[chunkIndex] = world::combined(localRecycledPoreFluid);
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
    const double totalRecycledPoreFluid = planetColumns::sumDeterministicChunkTotals(workspace.chunkRecycledPoreFluid);
    if (totalRecycledCarbonate > 0.0 || totalRecycledPoreFluid > 0.0) {
        reconcileTectonicRecycledCarbonateAndPoreFluid(columns, totalRecycledCarbonate, totalRecycledPoreFluid);
        summary.locallyRecycledCarbonateCarbonDioxideKilograms += totalRecycledCarbonate;
        summary.locallyRecycledPoreFluidMassKilograms += totalRecycledPoreFluid;
    }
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
