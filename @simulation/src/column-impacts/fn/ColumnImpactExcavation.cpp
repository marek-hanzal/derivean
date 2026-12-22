#include "column-impacts/fn/ColumnImpactExcavation.hpp"

#include "column-impacts/fn/ColumnImpactExcavationInternal.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnImpacts {

bool excavateResolvedColumnImpactBasin(
    planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
    const crustalImpacts::ImpactCraterRecord& freshCrater, const crustalImpacts::BolideImpactSurfaceResponse& response,
    const ProjectileMaterialComposition& projectileMaterial, double solidAccretedMassKilograms,
    double solidIncomingEnthalpyJoules, double surfaceGravityMetersPerSecondSquared,
    double characteristicCellSpacingMeters, ColumnImpactApplicationWorkspace& workspace,
    ColumnImpactStepSummary& summaryInOut, double& meltWeightSumOut, double& accretionWeightSumOut) {
    const BasinQuadratureSummary quadrature = detail::sampleResolvedBasinFootprintQuadrature(
        columns, hostCell, freshCrater, surfaceGravityMetersPerSecondSquared, characteristicCellSpacingMeters,
        workspace);
    if (!(quadrature.negativeVolumeCubicMeters > 0.0 && quadrature.positiveVolumeCubicMeters > 0.0)) {
        return false;
    }

    const double penetrationKeelFactor = std::clamp((response.lithosphericPenetrationRatio - 0.5) / 1.0, 0.0, 1.0) *
                                         maximumBasinCratonicKeelDisruptionFraction;
    world::CompensatedSum excavatedFelsicSum{};
    world::CompensatedSum excavatedBasaltSum{};
    world::CompensatedSum excavatedIronSum{};
    world::CompensatedSum excavatedEnergySum{};
    double positiveDepositWeightSum = 0.0;
    std::size_t lastPositiveIndex = workspace.quadratureCells.size();

    for (std::size_t entry = 0U; entry < workspace.quadratureCells.size(); ++entry) {
        const double deltaMeters = workspace.quadratureElevationDeltasMeters[entry];
        if (deltaMeters > 0.0) {
            positiveDepositWeightSum += deltaMeters * workspace.quadratureCellAreasSquareMeters[entry];
            lastPositiveIndex = entry;
        }
    }
    if (!(positiveDepositWeightSum > 0.0) || lastPositiveIndex >= workspace.quadratureCells.size()) {
        return false;
    }

    for (std::size_t entry = 0U; entry < workspace.quadratureCells.size(); ++entry) {
        const double deltaMeters = workspace.quadratureElevationDeltasMeters[entry];
        if (!(deltaMeters < 0.0)) {
            continue;
        }
        const std::uint32_t cellIndex = workspace.quadratureCells[entry];
        const double area = workspace.quadratureCellAreasSquareMeters[entry];
        const double availableFelsic = columns.felsicMassKilograms[cellIndex];
        const double availableBasalt = columns.basaltMassKilograms[cellIndex];
        const double availableIron = columns.surfaceIronMassKilograms[cellIndex];
        const double totalCrustMass = availableFelsic + availableBasalt + availableIron;
        if (!(totalCrustMass > 0.0)) {
            continue;
        }
        const double felsicThickness =
            availableFelsic / (planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * area);
        const double basaltThickness =
            availableBasalt / (planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * area);
        const double ironThickness = availableIron / (planetColumns::referenceIronDensityKilogramsPerCubicMeter * area);
        const double excavationDepth = std::min(-deltaMeters, maximumColumnExcavationCrustFraction *
                                                                  (felsicThickness + basaltThickness + ironThickness));
        if (!(excavationDepth > 0.0)) {
            continue;
        }

        const double felsicDepth = std::min(excavationDepth, felsicThickness);
        const double basaltDepth = std::min(std::max(0.0, excavationDepth - felsicDepth), basaltThickness);
        const double ironDepth = std::min(std::max(0.0, excavationDepth - felsicDepth - basaltDepth), ironThickness);
        const double felsicRemoved =
            std::min(availableFelsic, felsicDepth * area * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter);
        const double basaltRemoved =
            std::min(availableBasalt, basaltDepth * area * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter);
        const double ironRemoved =
            std::min(availableIron, ironDepth * area * planetColumns::referenceIronDensityKilogramsPerCubicMeter);
        const double removedMass = felsicRemoved + basaltRemoved + ironRemoved;
        if (!(removedMass > 0.0)) {
            continue;
        }
        const double removedFraction = std::clamp(removedMass / totalCrustMass, 0.0, 1.0);
        const double removedEnergy = std::min(columns.crustInternalEnergyJoules[cellIndex],
                                              columns.crustInternalEnergyJoules[cellIndex] * removedFraction);

        columns.felsicMassKilograms[cellIndex] -= felsicRemoved;
        columns.basaltMassKilograms[cellIndex] -= basaltRemoved;
        columns.surfaceIronMassKilograms[cellIndex] -= ironRemoved;
        columns.crustInternalEnergyJoules[cellIndex] -= removedEnergy;
        if (penetrationKeelFactor > 0.0 && columns.cratonicKeelThicknessMeters[cellIndex] > 0.0) {
            columns.cratonicKeelThicknessMeters[cellIndex] *=
                std::max(0.0, 1.0 - penetrationKeelFactor * removedFraction);
        }

        world::accumulate(excavatedFelsicSum, felsicRemoved);
        world::accumulate(excavatedBasaltSum, basaltRemoved);
        world::accumulate(excavatedIronSum, ironRemoved);
        world::accumulate(excavatedEnergySum, removedEnergy);
        refreshColumnThermalStateAfterImpact(columns, cellIndex, 0.0, 0.0);
    }

    const double totalExcavatedFelsic = world::combined(excavatedFelsicSum);
    const double totalExcavatedBasalt = world::combined(excavatedBasaltSum);
    const double totalExcavatedIron = world::combined(excavatedIronSum);
    const double totalExcavatedEnergy = world::combined(excavatedEnergySum);
    const double totalExcavatedMass = totalExcavatedFelsic + totalExcavatedBasalt + totalExcavatedIron;
    if (!(totalExcavatedMass > 0.0)) {
        return false;
    }
    summaryInOut.excavatedCrustMassKilograms += totalExcavatedMass;

    double remainingFelsic = totalExcavatedFelsic;
    double remainingBasalt = totalExcavatedBasalt;
    double remainingIron = totalExcavatedIron;
    double remainingEnergy = totalExcavatedEnergy;
    for (std::size_t entry = 0U; entry < workspace.quadratureCells.size(); ++entry) {
        const double deltaMeters = workspace.quadratureElevationDeltasMeters[entry];
        if (!(deltaMeters > 0.0)) {
            continue;
        }
        const std::uint32_t cellIndex = workspace.quadratureCells[entry];
        const bool isLast = (entry == lastPositiveIndex);
        const double share =
            (deltaMeters * workspace.quadratureCellAreasSquareMeters[entry]) / positiveDepositWeightSum;
        const double addFelsic = isLast ? remainingFelsic : std::min(remainingFelsic, totalExcavatedFelsic * share);
        const double addBasalt = isLast ? remainingBasalt : std::min(remainingBasalt, totalExcavatedBasalt * share);
        const double addIron = isLast ? remainingIron : std::min(remainingIron, totalExcavatedIron * share);
        const double addEnergy = isLast ? remainingEnergy : std::min(remainingEnergy, totalExcavatedEnergy * share);
        remainingFelsic -= addFelsic;
        remainingBasalt -= addBasalt;
        remainingIron -= addIron;
        remainingEnergy -= addEnergy;

        columns.felsicMassKilograms[cellIndex] += addFelsic;
        columns.basaltMassKilograms[cellIndex] += addBasalt;
        columns.surfaceIronMassKilograms[cellIndex] += addIron;
        columns.crustInternalEnergyJoules[cellIndex] += addEnergy;
        refreshColumnThermalStateAfterImpact(columns, cellIndex, 0.0, 0.0);
    }

    // Distribute accreted solid projectile mass + incoming enthalpy conservatively across proximal basin footprint.
    if (workspace.accretionCells.empty() || !(quadrature.accretionWeightSum > 0.0)) {
        depositAccretedProjectileMassOnCell(columns, hostCell, projectileMaterial, solidAccretedMassKilograms,
                                            solidIncomingEnthalpyJoules);
    } else {
        double remainingMass = solidAccretedMassKilograms;
        double remainingEnthalpy = solidIncomingEnthalpyJoules;
        const std::size_t lastIndex = workspace.accretionCells.size() - 1U;
        for (std::size_t slot = 0U; slot <= lastIndex; ++slot) {
            const std::uint32_t cellIndex = workspace.accretionCells[slot];
            const double share = workspace.accretionWeights[slot] / quadrature.accretionWeightSum;
            const double massShare =
                (slot == lastIndex) ? remainingMass : std::min(remainingMass, solidAccretedMassKilograms * share);
            const double enthalpyShare = (slot == lastIndex)
                                             ? remainingEnthalpy
                                             : std::min(remainingEnthalpy, solidIncomingEnthalpyJoules * share);
            remainingMass -= massShare;
            remainingEnthalpy -= enthalpyShare;
            depositAccretedProjectileMassOnCell(columns, cellIndex, projectileMaterial, massShare, enthalpyShare);
        }
    }

    meltWeightSumOut = quadrature.meltWeightSum;
    accretionWeightSumOut = quadrature.accretionWeightSum;
    return true;
}

} // namespace derivean::simulation::columnImpacts
