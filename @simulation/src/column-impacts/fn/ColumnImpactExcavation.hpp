// Cohesive resolved impact-basin crustal excavation and thermal refresh owner (~391 lines): computes post-impact
// column enthalpy inversion with smooth melt-mobility skin blending, and executes mass- and enthalpy-conserving
// basalt/felsic/surface-iron bowl excavation, rim/ejecta redistribution, and cratonic keel disruption across columns.
#pragma once

#include "column-impacts/constant/ColumnImpactConstants.hpp"
#include "column-impacts/schema/ColumnImpactApplicationWorkspace.hpp"
#include "column-impacts/schema/ColumnImpactStepSummary.hpp"
#include "column-impacts/schema/ProjectileMaterialComposition.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/fn/CollectImpactFootprintCells.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnImpacts {

inline void refreshColumnThermalStateAfterImpact(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                                 double crustShockHeatAddedJoules,
                                                 double mantleShockHeatAddedJoules) noexcept {
    const double basaltMass = columns.basaltMassKilograms[cellIndex];
    const double felsicMass = columns.felsicMassKilograms[cellIndex];
    const double surfaceIronMass = columns.surfaceIronMassKilograms[cellIndex];
    const double totalCrustMass = basaltMass + felsicMass + surfaceIronMass;
    if (totalCrustMass > 0.0) {
        const double felsicFraction = std::clamp(felsicMass / totalCrustMass, 0.0, 1.0);
        const double ironFraction = std::clamp(surfaceIronMass / totalCrustMass, 0.0, 1.0);
        const double specificEnthalpy = std::max(0.0, columns.crustInternalEnergyJoules[cellIndex] / totalCrustMass);
        const auto inverted =
            planetColumns::invertCrustSpecificEnthalpy(specificEnthalpy, felsicFraction, ironFraction);
        columns.crustTemperatureKelvin[cellIndex] = std::max(inverted.temperatureKelvin, 1.0);
        columns.surfaceLiquidFraction[cellIndex] = inverted.liquidFraction;
        // C-infinity smooth Costa et al. (2009) melt-mobility blend raises surface skin temperature continuously
        // toward crustal melt temperature only as the column remelts above lock-up, eliminating discontinuous cliffs
        // at phi = 0.40 while keeping cold sub-solidus columns free of false Pratt thermal uplift.
        if (crustShockHeatAddedJoules > 0.0) {
            const double meltMobility = columnThermal::smoothMeltMobilityFactor(inverted.liquidFraction);
            const double currentSkin = columns.surfaceTemperatureKelvin[cellIndex];
            const double targetSkin =
                currentSkin + meltMobility * std::max(0.0, columns.crustTemperatureKelvin[cellIndex] - currentSkin);
            columns.surfaceTemperatureKelvin[cellIndex] = std::max(currentSkin, targetSkin);
        }
    }
    if (mantleShockHeatAddedJoules > 0.0) {
        const double mantleHeatCapacity =
            columns.mantleMassKilograms[cellIndex] * planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
        if (mantleHeatCapacity > 0.0) {
            columns.mantleTemperatureKelvin[cellIndex] =
                std::max(1.0, columns.mantleInternalEnergyJoules[cellIndex] / mantleHeatCapacity);
        }
    }
}

[[nodiscard]] inline double computeCrustShockHeatShare(const planetColumns::PlanetColumns& columns,
                                                       std::uint32_t cellIndex,
                                                       double transientCraterDiameterMeters) noexcept {
    const double crustThicknessMeters =
        planetColumns::computeColumnCrustBulkProperties(columns, cellIndex).totalThicknessMeters;
    if (!(crustThicknessMeters > 0.0)) {
        return 0.0;
    }
    const double cavityDepthMeters =
        std::max(transientCraterDiameterMeters / (2.0 * std::numbers::sqrt2), crustThicknessMeters);
    return std::clamp(crustThicknessMeters / cavityDepthMeters, minimumThroughCrustShockHeatFraction, 1.0);
}

inline void depositShockHeatConservativelyOnCell(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                                 double shockThermalEnergyJoules,
                                                 double transientCraterDiameterMeters) noexcept {
    if (!(shockThermalEnergyJoules > 0.0)) {
        return;
    }
    const double crustShare = computeCrustShockHeatShare(columns, cellIndex, transientCraterDiameterMeters);
    const double crustHeatJoules = shockThermalEnergyJoules * crustShare;
    const double mantleHeatJoules = shockThermalEnergyJoules - crustHeatJoules;
    columns.crustInternalEnergyJoules[cellIndex] += crustHeatJoules;
    columns.mantleInternalEnergyJoules[cellIndex] += mantleHeatJoules;
    refreshColumnThermalStateAfterImpact(columns, cellIndex, crustHeatJoules, mantleHeatJoules);
}

inline void depositAccretedProjectileMassOnCell(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                                const ProjectileMaterialComposition& projectileMaterial,
                                                double massKilograms, double incomingEnthalpyJoules) noexcept {
    if (!(massKilograms > 0.0) && !(incomingEnthalpyJoules > 0.0)) {
        return;
    }
    const double ironMass = massKilograms * projectileMaterial.ironMassFraction;
    const double silicateMass = massKilograms - ironMass;
    columns.surfaceIronMassKilograms[cellIndex] += ironMass;
    columns.basaltMassKilograms[cellIndex] += silicateMass;
    columns.crustInternalEnergyJoules[cellIndex] += incomingEnthalpyJoules;
    refreshColumnThermalStateAfterImpact(columns, cellIndex, 0.0, 0.0);
}

// Performs exact polygon-quadrature volume- and enthalpy-conserving basin excavation and rim/ejecta redistribution on
// PlanetColumns. Returns false without modifying columns if quadrature yields zero resolvable negative/positive volume
// so the caller can fall back cleanly to analytical tracking in macroCraters with zero vanishing craters.
[[nodiscard]] inline bool excavateResolvedColumnImpactBasin(
    planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
    const crustalImpacts::ImpactCraterRecord& freshCrater, const crustalImpacts::BolideImpactSurfaceResponse& response,
    const ProjectileMaterialComposition& projectileMaterial, double solidAccretedMassKilograms,
    double solidIncomingEnthalpyJoules, double surfaceGravityMetersPerSecondSquared,
    double characteristicCellSpacingMeters, ColumnImpactApplicationWorkspace& workspace,
    ColumnImpactStepSummary& summaryInOut, double& meltWeightSumOut) {
    const auto& grid = *columns.grid;
    const double planetRadiusMeters = columns.parameters.referenceRadiusMeters;
    const auto preparedGeometry = crustalImpacts::prepareObliqueCraterGeometry(freshCrater);
    const double searchRadiusMeters =
        preparedGeometry.outerBoundingRadiusMeters + 1.5 * characteristicCellSpacingMeters;
    auto& footprintCells = workspace.footprintScratch.footprintCells;
    crustalImpacts::collectImpactFootprintCells(grid, preparedGeometry.centerDirection, hostCell, searchRadiusMeters,
                                                planetRadiusMeters, workspace.footprintScratch, footprintCells);

    workspace.quadratureCells.clear();
    workspace.quadratureCellAreasSquareMeters.clear();
    workspace.quadratureElevationDeltasMeters.clear();
    workspace.accretionCells.clear();
    workspace.accretionWeights.clear();
    workspace.meltCells.clear();
    workspace.meltWeights.clear();

    double negativeVolume = 0.0;
    double positiveVolume = 0.0;
    double accretionWeightSum = 0.0;
    double meltWeightSum = 0.0;
    const double rimRadiusMeters = std::max(preparedGeometry.rimRadiusMeters, 1.0);
    const double accretionCutoffMeters = 1.5 * rimRadiusMeters;

    for (const std::uint32_t cellIndex : footprintCells) {
        const auto& cellCenter = grid.cellDirections[cellIndex];
        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const std::uint8_t cornerCount = std::min<std::uint8_t>(grid.cellPolygonVertexCounts[cellIndex], 6U);
        double weightSum = 0.0;
        double elevationSum = 0.0;

        const auto samplePoint = [&](const core::Vector3Double& sampleDirection, double weight) noexcept {
            const auto profile = crustalImpacts::evaluatePreparedObliqueCraterAtDirection(
                freshCrater, preparedGeometry, sampleDirection, planetRadiusMeters, nullptr,
                surfaceGravityMetersPerSecondSquared, false);
            weightSum += weight;
            elevationSum += weight * profile.elevationDeltaMeters;
        };

        if (cornerCount >= 3U && cellIndex < grid.cellPolygonCornerDirections.size()) {
            const auto& corners = grid.cellPolygonCornerDirections[cellIndex];
            for (std::uint8_t slot = 0U; slot < cornerCount; ++slot) {
                const auto& firstCorner = corners[slot];
                const auto& secondCorner = corners[(slot + 1U) % cornerCount];
                const core::Vector3Double firstEdge = core::subtractVectors(firstCorner, cellCenter);
                const core::Vector3Double secondEdge = core::subtractVectors(secondCorner, cellCenter);
                const double fanArea =
                    0.5 * core::computeVectorLength(core::computeCrossProduct(firstEdge, secondEdge));
                if (!(fanArea > 0.0)) {
                    continue;
                }
                const core::Vector3Double outerCentroid = core::normalizeVector(
                    core::addVectors(core::scaleVector(cellCenter, 1.0 / 3.0),
                                     core::addVectors(core::scaleVector(firstCorner, 1.0 / 3.0),
                                                      core::scaleVector(secondCorner, 1.0 / 3.0))));
                const core::Vector3Double innerPoint = core::normalizeVector(core::addVectors(
                    core::scaleVector(cellCenter, 0.60),
                    core::addVectors(core::scaleVector(firstCorner, 0.20), core::scaleVector(secondCorner, 0.20))));
                samplePoint(outerCentroid, 0.65 * fanArea);
                samplePoint(innerPoint, 0.35 * fanArea);
            }
        }
        if (!(weightSum > 0.0)) {
            samplePoint(cellCenter, 1.0);
        }

        const double meanDeltaMeters = elevationSum / weightSum;
        if (meanDeltaMeters != 0.0) {
            workspace.quadratureCells.push_back(cellIndex);
            workspace.quadratureCellAreasSquareMeters.push_back(cellArea);
            workspace.quadratureElevationDeltasMeters.push_back(meanDeltaMeters);
            if (meanDeltaMeters < 0.0) {
                negativeVolume += (-meanDeltaMeters) * cellArea;
            } else {
                positiveVolume += meanDeltaMeters * cellArea;
            }
        }

        const double dotCenter =
            std::clamp(core::computeDotProduct(cellCenter, preparedGeometry.centerDirection), -1.0, 1.0);
        const double geodesicDistanceMeters = planetRadiusMeters * std::acos(dotCenter);
        if (geodesicDistanceMeters <= accretionCutoffMeters) {
            const double normalized = geodesicDistanceMeters / accretionCutoffMeters;
            const double weight = cellArea * std::max(1.0 - normalized * normalized, 0.05);
            workspace.accretionCells.push_back(cellIndex);
            workspace.accretionWeights.push_back(weight);
            accretionWeightSum += weight;
        }
        if (geodesicDistanceMeters <= rimRadiusMeters) {
            const double normalized = geodesicDistanceMeters / rimRadiusMeters;
            const double inner = std::max(1.0 - normalized * normalized, 0.05);
            const double weight = cellArea * inner * inner;
            workspace.meltCells.push_back(cellIndex);
            workspace.meltWeights.push_back(weight);
            meltWeightSum += weight;
        }
    }

    if (!(negativeVolume > 0.0 && positiveVolume > 0.0)) {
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
    if (workspace.accretionCells.empty() || !(accretionWeightSum > 0.0)) {
        depositAccretedProjectileMassOnCell(columns, hostCell, projectileMaterial, solidAccretedMassKilograms,
                                            solidIncomingEnthalpyJoules);
    } else {
        double remainingMass = solidAccretedMassKilograms;
        double remainingEnthalpy = solidIncomingEnthalpyJoules;
        const std::size_t lastIndex = workspace.accretionCells.size() - 1U;
        for (std::size_t slot = 0U; slot <= lastIndex; ++slot) {
            const std::uint32_t cellIndex = workspace.accretionCells[slot];
            const double share = workspace.accretionWeights[slot] / accretionWeightSum;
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

    meltWeightSumOut = meltWeightSum;
    return true;
}

// Distributes remaining shock thermal energy (after deducting atmospheric mechanical escape work) conservatively
// across the resolved crater interior melt sheet.
inline void depositResolvedBasinShockHeat(planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
                                          const crustalImpacts::BolideImpactSurfaceResponse& response,
                                          double shockThermalEnergyJoules,
                                          const ColumnImpactApplicationWorkspace& workspace,
                                          double meltWeightSum) noexcept {
    if (!(shockThermalEnergyJoules > 0.0)) {
        return;
    }
    if (workspace.meltCells.empty() || !(meltWeightSum > 0.0)) {
        depositShockHeatConservativelyOnCell(columns, hostCell, shockThermalEnergyJoules,
                                             response.transientCraterDiameterMeters);
    } else {
        double remainingShockHeat = shockThermalEnergyJoules;
        const std::size_t lastIndex = workspace.meltCells.size() - 1U;
        for (std::size_t slot = 0U; slot <= lastIndex; ++slot) {
            const std::uint32_t cellIndex = workspace.meltCells[slot];
            const double share = workspace.meltWeights[slot] / meltWeightSum;
            const double heatShare = (slot == lastIndex)
                                         ? remainingShockHeat
                                         : std::min(remainingShockHeat, shockThermalEnergyJoules * share);
            remainingShockHeat -= heatShare;
            depositShockHeatConservativelyOnCell(columns, cellIndex, heatShare, response.transientCraterDiameterMeters);
        }
    }
}

} // namespace derivean::simulation::columnImpacts
