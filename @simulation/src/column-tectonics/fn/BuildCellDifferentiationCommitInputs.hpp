#pragma once

#include "column-tectonics/fn/ColumnPhaseEnthalpyBridge.hpp"
#include "column-tectonics/schema/CellDifferentiationCommitInputs.hpp"
#include "column-tectonics/schema/CrustalDifferentiationWorkspace.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

[[nodiscard]] inline CellDifferentiationCommitInputs buildCellDifferentiationCommitInputs(
    const planetColumns::PlanetColumns& columns, const CrustalDifferentiationWorkspace& workspace,
    std::uint32_t selfCell, std::uint8_t baseFlag, double incomingArcMass, float emplacementTimeGigayears,
    world::CompensatedSum& localArcProduced, world::CompensatedSum& localArcheanCratonProduced,
    world::CompensatedSum& localOverflowRecycled) noexcept {
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const auto& grid = *columns.grid;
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
            commitInputs.archeanCratonMeltedBasaltMassKilograms = workspace.cellArcheanTtgMeltedBasaltMass[selfCell];
            world::accumulate(localArcheanCratonProduced, commitInputs.archeanCratonMassKilograms);
        }
        if ((baseFlag & CrustalDifferentiationWorkspace::activityDelaminationBit) != 0U) {
            commitInputs.delaminatedBasaltMassKilograms = workspace.cellDelaminatedBasaltMass[selfCell];
            commitInputs.delaminatedSurfaceIronMassKilograms = workspace.cellDelaminatedSurfaceIronMass[selfCell];
            commitInputs.delaminatedLithosphereMeters = workspace.cellDelaminatedLithosphereMeters[selfCell];
        }
        if ((baseFlag & (CrustalDifferentiationWorkspace::activitySubductionBit |
                         CrustalDifferentiationWorkspace::activityDelaminationBit)) != 0U) {
            commitInputs.segregatedCoreIronEnergyJoules = workspace.cellSegregatedCoreIronEnergy[selfCell];
        }
    }

    if (incomingArcMass > 0.0) {
        const double availableMantleEnergyJoules =
            std::max(0.0, columns.mantleInternalEnergyJoules[selfCell] + commitInputs.mantleEnergyChangeJoules);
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
            if (workspace.cellHasOverridingArc[selfCell] != 0U) {
                const std::uint8_t targetCount = workspace.cellArcTargetCount[selfCell];
                const auto& targetCells = workspace.cellArcTargetCells[selfCell];
                const auto& rawShares = workspace.cellArcRawShares[selfCell];
                for (std::uint8_t slot = 0U; slot < targetCount; ++slot) {
                    const double rawShare = rawShares[slot];
                    if (!(rawShare > 0.0)) {
                        continue;
                    }
                    const double share = rawShare * workspace.cellIncomingArcLimiter[targetCells[slot]];
                    if (share > 0.0) {
                        distributedMass += share;
                    }
                }
            }

            double localFelsic = 0.0;
            if (localArcFelsicMass > 0.0) {
                const double localDistributed =
                    distributedMass * std::clamp(localArcFelsicMass / totalArcFelsicMass, 0.0, 1.0);
                const double remainingLocalArc = std::max(0.0, localArcFelsicMass - localDistributed);
                const double area = std::max(grid.cellAreasSquareMeters[selfCell], 1.0);
                const double selfTotalCrust =
                    std::max(columns.basaltThicknessMeters[selfCell] + columns.felsicThicknessMeters[selfCell],
                             selfCell < columns.crustalTotalThicknessMeters.size()
                                 ? columns.crustalTotalThicknessMeters[selfCell]
                                 : 0.0);
                const double localCapacity =
                    std::max(0.0, workspace.cellSelfArcCeilingMeters[selfCell] - selfTotalCrust) * felsicDensity * area;
                const double remainingLocalCapacity =
                    std::max(0.0, localCapacity - commitInputs.incomingArcFelsicMassKilograms -
                                      commitInputs.archeanCratonMassKilograms);
                const bool hasLocalAnatecticRoot = columns.felsicThicknessMeters[selfCell] > 12'000.0;
                localFelsic = hasLocalAnatecticRoot ? std::min(remainingLocalArc, remainingLocalCapacity) : 0.0;
                const double localOverflow = std::max(0.0, remainingLocalArc - localFelsic);
                const double localToMantleMass = std::max(0.0, localArcFelsicMass - localFelsic);

                commitInputs.localAnatecticFelsicMassKilograms = localFelsic;
                commitInputs.felsicChangeKilograms += localFelsic;
                if (localToMantleMass > 0.0) {
                    const double currentCrustEnergyJoules = std::max(0.0, columns.crustInternalEnergyJoules[selfCell] +
                                                                              commitInputs.crustEnergyChangeJoules);
                    const double currentCrustMassKilograms =
                        std::max(localToMantleMass,
                                 columns.basaltMassKilograms[selfCell] + columns.felsicMassKilograms[selfCell] +
                                     columns.surfaceIronMassKilograms[selfCell] + commitInputs.basaltChangeKilograms +
                                     commitInputs.felsicChangeKilograms + localToMantleMass);
                    const double remainingCrustSpecificEnergy =
                        currentCrustMassKilograms > 0.0 ? (currentCrustEnergyJoules / currentCrustMassKilograms) : 0.0;
                    const double returnedSlabEnergyJoules = computeConservativeCrustToMantleTransferEnergyJoules(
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
    return commitInputs;
}

} // namespace derivean::simulation::columnTectonics::detail
