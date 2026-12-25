#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

void gatherAndCommitCrustalDifferentiationPass(planetColumns::PlanetColumns& columns,
                                               const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                               bool hasAnyActiveArc, CrustalDifferentiationWorkspace& workspace,
                                               ColumnTectonicsStepSummary& summary, core::WorkQueue* workQueue,
                                               ColumnSurfaceResurfacingOutput* surfaceResurfacingOut) {
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::uint32_t* incidentNeighbors = compactGeometry.cellIncidentNeighbors.data();
    const std::uint8_t* incidentReverseSlots = compactGeometry.cellIncidentReverseSlots.data();
    const std::uint8_t* baseFlagsPointer = workspace.cellBaseActivityFlags.data();
    const std::uint8_t* hasArcPointer = workspace.cellHasOverridingArc.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localArcProduced{};
            world::CompensatedSum localArcheanCratonProduced{};
            world::CompensatedSum localOverflowRecycled{};
            world::CompensatedSum localBuriedVegetationCarbon{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t selfCell = static_cast<std::uint32_t>(cellIndex);
                const std::uint8_t baseFlag = baseFlagsPointer[selfCell];

                CellDifferentiationCommitInputs commitInputs{};
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[selfCell];
                const std::size_t baseSlot = cellIndex * 6U;

                // Gather finalized incoming overriding arc shares FIRST so local anatexis shares the same remaining
                // magmatic ceiling capacity without double-counting receiverCapacity.
                if (hasAnyActiveArc) {
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t sender = incidentNeighbors[baseSlot + slot];
                        if (hasArcPointer[sender] == 0U) {
                            continue;
                        }
                        const std::uint8_t reverseSlot = incidentReverseSlots[baseSlot + slot];
                        const double rawShare = workspace.cellRawOverridingShare[sender][reverseSlot];
                        if (!(rawShare > 0.0)) {
                            continue;
                        }
                        const double share = rawShare * workspace.cellIncomingArcLimiter[selfCell];
                        if (share > 0.0) {
                            // Credit overriding-plate volcanic arc felsic magma with hot mantle-wedge magmatic
                            // enthalpy (drawn conservatively from receiver's mantle reservoir: deltaCrustE +
                            // deltaMantleE == 0 identically) rather than cold ~400 K subducted slab crust enthalpy.
                            const double magmaticArcEnergyJoules = share * workspace.cellMantleSpecificEnergy[selfCell];
                            commitInputs.incomingArcFelsicMassKilograms += share;
                            commitInputs.felsicChangeKilograms += share;
                            commitInputs.mantleChangeKilograms -= share;
                            commitInputs.crustEnergyChangeJoules += magmaticArcEnergyJoules;
                            commitInputs.mantleEnergyChangeJoules -= magmaticArcEnergyJoules;
                        }
                    }
                }

                if (baseFlag != 0U) {
                    commitInputs.basaltChangeKilograms += workspace.baseBasaltDelta[selfCell];
                    commitInputs.felsicChangeKilograms += workspace.baseFelsicDelta[selfCell];
                    commitInputs.mantleChangeKilograms += workspace.baseMantleDelta[selfCell];
                    commitInputs.crustEnergyChangeJoules += workspace.baseCrustEnergyDelta[selfCell];
                    commitInputs.mantleEnergyChangeJoules += workspace.baseMantleEnergyDelta[selfCell];
                    if ((baseFlag & CrustalDifferentiationWorkspace::activityRidgeBit) != 0U) {
                        commitInputs.freshRidgeFraction = workspace.cellFreshRidgeFraction[selfCell];
                    }
                    if ((baseFlag & CrustalDifferentiationWorkspace::activityDecompressionMeltBit) != 0U) {
                        commitInputs.decompressionMeltMassKilograms = workspace.cellDecompressionMeltMass[selfCell];
                    }
                    if ((baseFlag & CrustalDifferentiationWorkspace::activityArcheanTtgBit) != 0U) {
                        commitInputs.archeanCratonMassKilograms = workspace.cellArcheanTtgMass[selfCell];
                        world::accumulate(localArcheanCratonProduced, commitInputs.archeanCratonMassKilograms);
                    }
                    if ((baseFlag & CrustalDifferentiationWorkspace::activitySubductionBit) != 0U) {
                        commitInputs.recycleFraction = workspace.cellSubductionFelsicRecycleFraction[selfCell];
                        commitInputs.surfaceRecycleFraction = workspace.cellSurfaceRecycleFraction[selfCell];
                        const double arcFelsicMass = workspace.cellArcFelsicMass[selfCell];
                        if (arcFelsicMass > 0.0) {
                            const double selfCrustSpecificEnergy = workspace.cellCrustSpecificEnergy[selfCell];
                            double distributedMass = 0.0;
                            if (hasArcPointer[selfCell] != 0U) {
                                const auto& rawShares = workspace.cellRawOverridingShare[selfCell];
                                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                                    const double rawShare = rawShares[slot];
                                    if (!(rawShare > 0.0)) {
                                        continue;
                                    }
                                    const std::uint32_t neighbor = incidentNeighbors[baseSlot + slot];
                                    const double share = rawShare * workspace.cellIncomingArcLimiter[neighbor];
                                    if (!(share > 0.0)) {
                                        continue;
                                    }
                                    // Cold subducted slab basalt sinks into sender's mantle carrying its own slab
                                    // enthalpy (exact cell-local energy conservation: deltaCrustE + deltaMantleE == 0).
                                    const double subductedSlabEnergyJoules = share * selfCrustSpecificEnergy;
                                    commitInputs.mantleChangeKilograms += share;
                                    commitInputs.crustEnergyChangeJoules -= subductedSlabEnergyJoules;
                                    commitInputs.mantleEnergyChangeJoules += subductedSlabEnergyJoules;
                                    distributedMass += share;
                                }
                            }
                            const double area = std::max(grid.cellAreasSquareMeters[selfCell], 1.0);
                            const double selfArcCeilingMeters = workspace.cellSelfArcCeilingMeters[selfCell];
                            const double localCapacity =
                                std::max(0.0, selfArcCeilingMeters - columns.felsicThicknessMeters[selfCell]) *
                                felsicDensity * area;
                            const double remainingLocalCapacity =
                                std::max(0.0, localCapacity - commitInputs.incomingArcFelsicMassKilograms -
                                                  workspace.cellArcheanTtgMass[selfCell]);
                            const double remainingArc = std::max(0.0, arcFelsicMass - distributedMass);
                            // Emplace local anatectic felsic melt ONLY inside already-thickened crust (> 12 km,
                            // lower-crustal delamination/anatexis; Moyen & Martin 2012); any un-routed trench excess
                            // on thin oceanic crust recycles cleanly into the mantle rather than painting a buoyant
                            // felsic veneer onto the subducting ocean floor (Stern 2002; Rapp & Watson 1995).
                            const bool hasLocalAnatecticRoot = columns.felsicThicknessMeters[selfCell] > 12'000.0;
                            const double localFelsic =
                                hasLocalAnatecticRoot ? std::min(remainingArc, remainingLocalCapacity) : 0.0;
                            const double overflowToMantle = remainingArc - localFelsic;
                            commitInputs.felsicChangeKilograms += localFelsic;
                            if (overflowToMantle > 0.0) {
                                const double overflowEnergy = overflowToMantle * selfCrustSpecificEnergy;
                                commitInputs.mantleChangeKilograms += overflowToMantle;
                                commitInputs.crustEnergyChangeJoules -= overflowEnergy;
                                commitInputs.mantleEnergyChangeJoules += overflowEnergy;
                                world::accumulate(localOverflowRecycled, overflowToMantle);
                            }
                            world::accumulate(localArcProduced, distributedMass + localFelsic);
                        }
                    }
                }

                if (commitInputs.basaltChangeKilograms == 0.0 && commitInputs.felsicChangeKilograms == 0.0 &&
                    commitInputs.mantleChangeKilograms == 0.0 && commitInputs.freshRidgeFraction == 0.0 &&
                    commitInputs.decompressionMeltMassKilograms == 0.0 && commitInputs.recycleFraction == 0.0) {
                    continue;
                }

                const double buriedVegetationCarbon =
                    commitCellDifferentiationColumnState(columns, selfCell, commitInputs, surfaceResurfacingOut);
                if (buriedVegetationCarbon > 0.0) {
                    world::accumulate(localBuriedVegetationCarbon, buriedVegetationCarbon);
                }
            }
            workspace.chunkArcProduced[chunkIndex] = world::combined(localArcProduced);
            workspace.chunkArcheanTtgProduced[chunkIndex] = world::combined(localArcheanCratonProduced);
            workspace.chunkOverflowRecycled[chunkIndex] = world::combined(localOverflowRecycled);
            workspace.chunkBuriedVegetationCarbon[chunkIndex] = world::combined(localBuriedVegetationCarbon);
        });

    const double totalBuriedVegetationCarbon =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkBuriedVegetationCarbon);
    if (totalBuriedVegetationCarbon > 0.0) {
        columns.atmosphere.buriedOrganicCarbonMassKilograms += totalBuriedVegetationCarbon;
    }

    summary.ridgeBasaltEmplacedKilograms += planetColumns::sumDeterministicChunkTotals(workspace.chunkRidgeEmplaced);
    summary.decompressionMeltEmplacedKilograms +=
        planetColumns::sumDeterministicChunkTotals(workspace.chunkDecompressionMeltEmplaced);
    summary.subductedBasaltRecycledKilograms +=
        planetColumns::sumDeterministicChunkTotals(workspace.chunkBasaltRecycled) +
        planetColumns::sumDeterministicChunkTotals(workspace.chunkOverflowRecycled);
    summary.arcFelsicProducedKilograms += planetColumns::sumDeterministicChunkTotals(workspace.chunkArcProduced);
    summary.archeanTtgFelsicProducedKilograms +=
        planetColumns::sumDeterministicChunkTotals(workspace.chunkArcheanTtgProduced);
}

} // namespace derivean::simulation::columnTectonics::detail
