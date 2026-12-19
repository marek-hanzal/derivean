// Cohesive 4-pass Jacobi crustal differentiation owner (~330 lines): mid-ocean ridge decompression basalt
// emplacement, convergent subduction basalt recycling, resolution-independent Stern (2002) overriding-plate arc melt
// routing, and symmetric ridge elastic-strain reset with exact per-column silicate mass and energy conservation.
#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics {

struct CrustalDifferentiationWorkspace {
    std::vector<double> basaltDelta;
    std::vector<double> felsicDelta;
    std::vector<double> mantleDelta;
    std::vector<double> crustEnergyDelta;
    std::vector<double> mantleEnergyDelta;
    std::vector<double> cellFreshRidgeFraction;
    std::vector<double> cellSubductionFelsicRecycleFraction;
    std::vector<double> cellIncomingArcFelsicMass;
    std::vector<double> cellArcFelsicMass;
    std::vector<double> cellCrustSpecificEnergy;
    std::vector<std::array<double, 6U>> cellRawOverridingShare;
    std::vector<std::array<std::uint32_t, 6U>> cellOverridingNeighbor;
};

inline void recomputeColumnCrustAndMantleTemperatures(planetColumns::PlanetColumns& columns,
                                                      std::uint32_t cellIndex) noexcept {
    const double mantleMass = columns.mantleMassKilograms[cellIndex];
    const double basaltMass = columns.basaltMassKilograms[cellIndex];
    const double felsicMass = columns.felsicMassKilograms[cellIndex];
    const double crustMass = basaltMass + felsicMass;
    const double area = std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);

    columns.mantleTemperatureKelvin[cellIndex] =
        columns.mantleInternalEnergyJoules[cellIndex] /
        std::max(mantleMass * planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin, 1.0);
    columns.basaltThicknessMeters[cellIndex] =
        basaltMass / (planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * area);
    columns.felsicThicknessMeters[cellIndex] =
        felsicMass / (planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * area);

    if (crustMass > 0.0) {
        const double felsicFraction = std::clamp(felsicMass / crustMass, 0.0, 1.0);
        const auto state = planetColumns::invertCrustSpecificEnthalpy(
            columns.crustInternalEnergyJoules[cellIndex] / crustMass, felsicFraction);
        columns.crustTemperatureKelvin[cellIndex] = state.temperatureKelvin;
        columns.surfaceLiquidFraction[cellIndex] = state.liquidFraction;
    }
}

// Order-independent Jacobi pass for mid-ocean ridge decompression basalt emplacement (White, McKenzie & O'Nions 1992)
// and convergent subduction basalt recycling + overriding-plate arc felsic differentiation (Rapp & Watson 1995; Moyen
// & Martin 2012; Ito & Kennedy 1971; Stern 2002; Cloos 1993; Clift & Vannucchi 2004; Stern & Scholl 2010), conserving
// exact silicate mass and internal energy across all columns.
inline void differentiateCrustalColumnsSubstep(planetColumns::PlanetColumns& columns, double ridgeRateFactor,
                                               double subductionRateFactor, CrustalDifferentiationWorkspace& workspace,
                                               ColumnTectonicsStepSummary& summary) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();

    workspace.basaltDelta.assign(cellCount, 0.0);
    workspace.felsicDelta.assign(cellCount, 0.0);
    workspace.mantleDelta.assign(cellCount, 0.0);
    workspace.crustEnergyDelta.assign(cellCount, 0.0);
    workspace.mantleEnergyDelta.assign(cellCount, 0.0);
    workspace.cellFreshRidgeFraction.assign(cellCount, 0.0);
    workspace.cellSubductionFelsicRecycleFraction.assign(cellCount, 0.0);
    workspace.cellIncomingArcFelsicMass.assign(cellCount, 0.0);
    workspace.cellArcFelsicMass.assign(cellCount, 0.0);
    workspace.cellCrustSpecificEnergy.assign(cellCount, 0.0);
    workspace.cellRawOverridingShare.assign(cellCount, std::array<double, 6U>{});
    workspace.cellOverridingNeighbor.assign(cellCount, std::array<std::uint32_t, 6U>{});

    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double minimumLithosphereMeters = planetColumns::minimumLithosphereThicknessMeters;
    constexpr double cratonicKeelMaturityFelsicScaleMeters = equilibriumRidgeBasaltThicknessMeters;

    // Pass 1: Read-only evaluation of ridge emplacement, subduction recycling, and overriding-plate arc melt shares.
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const double solidFraction =
            1.0 - columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[cellIndex]);

        // Mid-ocean ridge decompression basalt emplacement remains active even on hot/molten divergent rifts so
        // stretching axes replenish 7 km oceanic crust rather than tearing empty crustal holes.
        const double totalCrustThickness =
            columns.basaltThicknessMeters[cellIndex] + columns.felsicThicknessMeters[cellIndex];
        if (ridgeRateFactor > 0.0 && totalCrustThickness < equilibriumRidgeBasaltThicknessMeters &&
            columns.lithosphereThicknessMeters[cellIndex] > 1000.0) {
            const double missingThickness = equilibriumRidgeBasaltThicknessMeters - totalCrustThickness;
            const double emplacedMass = std::min(ridgeRateFactor * missingThickness * basaltDensity * area,
                                                 0.10 * columns.mantleMassKilograms[cellIndex]);
            if (emplacedMass > 0.0) {
                const double transferredEnergy = emplacedMass * (columns.mantleInternalEnergyJoules[cellIndex] /
                                                                 std::max(columns.mantleMassKilograms[cellIndex], 1.0));
                workspace.mantleDelta[cellIndex] -= emplacedMass;
                workspace.basaltDelta[cellIndex] += emplacedMass;
                workspace.mantleEnergyDelta[cellIndex] -= transferredEnergy;
                workspace.crustEnergyDelta[cellIndex] += transferredEnergy;
                summary.ridgeBasaltEmplacedKilograms += emplacedMass;

                const double updatedCrustMass =
                    columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex] + emplacedMass;
                workspace.cellFreshRidgeFraction[cellIndex] =
                    std::clamp(emplacedMass / std::max(updatedCrustMass, 1.0), 0.0, 1.0);
            }
            continue;
        }

        if (!(solidFraction > 0.05) || !(subductionRateFactor > 0.0)) {
            continue;
        }
        // Eclogite recycling threshold transitions strictly with smooth thermal lithospheric maturity (Ito & Kennedy
        // 1971; Cloos 1993; Moyen & Martin 2012): hot young Archean lids (H_L <= 25 km) thicken to ~16 km before deep
        // metabasalt sagduction/anatexis, while mature lithosphere (H_L > 25 km) recycles excess mafic crust above
        // ~9 km (both oceanic subduction and thickened continental lower-crustal eclogite delamination). Independent of
        // local H_b and H_f (dH_thresh/dH_b == 0, dH_thresh/dH_f == 0), preventing spinodal 9 km <-> 16 km checkering.
        const double eclogiteMaturityFraction =
            computeEclogitizationMaturityFraction(columns.lithosphereThicknessMeters[cellIndex]);
        const double effectiveThreshold = lowerCrustEclogiteAnatexisBasaltThresholdMeters +
                                          eclogiteMaturityFraction * (subductionRecyclingBasaltThresholdMeters -
                                                                      lowerCrustEclogiteAnatexisBasaltThresholdMeters);
        const double basaltThickness = columns.basaltThicknessMeters[cellIndex];
        if (!(basaltThickness > effectiveThreshold)) {
            continue;
        }

        const double excessThickness = basaltThickness - effectiveThreshold;
        const double totalSubductedBasalt =
            std::min(columns.basaltMassKilograms[cellIndex],
                     subductionRateFactor * solidFraction * excessThickness * basaltDensity * area);
        if (!(totalSubductedBasalt > 0.0)) {
            continue;
        }

        const double arcFelsicMass = subductionArcFelsicConversionFraction * totalSubductedBasalt;
        const double recycledToMantleMass = totalSubductedBasalt - arcFelsicMass;
        const double preSubductionBasaltMass = columns.basaltMassKilograms[cellIndex];
        const double preSubductionCrustMass = preSubductionBasaltMass + columns.felsicMassKilograms[cellIndex];
        const double crustSpecificEnergy = preSubductionCrustMass > 0.0
                                               ? (columns.crustInternalEnergyJoules[cellIndex] / preSubductionCrustMass)
                                               : 0.0;

        const double slabLoad = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
        const double subductedBasaltFraction = totalSubductedBasalt / std::max(preSubductionBasaltMass, 1.0);
        const double felsicSubductionCoupling = slabLoad > 0.0 ? (slabLoad / (slabLoad + 5.0e5)) : 0.0;
        const double recycledFelsicMass =
            columns.felsicMassKilograms[cellIndex] * subductedBasaltFraction * felsicSubductionCoupling;
        const double recycledEnergy = (recycledToMantleMass + recycledFelsicMass) * crustSpecificEnergy;

        workspace.basaltDelta[cellIndex] -= totalSubductedBasalt;
        workspace.felsicDelta[cellIndex] -= recycledFelsicMass;
        workspace.cellSubductionFelsicRecycleFraction[cellIndex] = subductedBasaltFraction * felsicSubductionCoupling;
        workspace.mantleDelta[cellIndex] += recycledToMantleMass + recycledFelsicMass;
        workspace.crustEnergyDelta[cellIndex] -= recycledEnergy;
        workspace.mantleEnergyDelta[cellIndex] += recycledEnergy;
        workspace.cellArcFelsicMass[cellIndex] = arcFelsicMass;
        workspace.cellCrustSpecificEnergy[cellIndex] = crustSpecificEnergy;
        summary.subductedBasaltRecycledKilograms += recycledToMantleMass;

        // Route arc felsic melt inboard onto overriding (less negatively buoyant / higher / continental) plate columns
        // according to the physical Stern (2002) slab-dehydration trench-arc offset d_arc = 140 km relative to local
        // grid spacing d_e (min(0.85, d_arc / d_e)), making magmatic arc placement resolution-independent across
        // L3..L7.
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        double overridingWeightSum = 0.0;
        double weightedOverridingDistanceSum = 0.0;
        std::array<double, 6U> overridingWeights{};
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const std::uint32_t neighborIndex =
                (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
            const double buoyancyAdvantage =
                std::max(0.0, slabLoad - columns.slabPullLoadKilogramsPerSquareMeter[neighborIndex]);
            const double elevationAdvantage =
                std::max(0.0, columns.elevationMeters[neighborIndex] - columns.elevationMeters[cellIndex]);
            const double overridingBaseWeight =
                buoyancyAdvantage / std::max(slabLoad, 1.0e5) + elevationAdvantage / 1000.0;
            const double continentalFocus =
                overridingBaseWeight > 0.0 ? (1.0 + columns.felsicThicknessMeters[neighborIndex] / 10'000.0) : 0.0;
            const double weight = overridingBaseWeight * continentalFocus;
            overridingWeights[slot] = weight;
            workspace.cellOverridingNeighbor[cellIndex][slot] = neighborIndex;
            overridingWeightSum += weight;
            weightedOverridingDistanceSum += weight * std::max(edge.centerDistanceMeters, 1.0);
        }
        if (overridingWeightSum > 0.0 && arcFelsicMass > 0.0) {
            const double meanOverridingDistanceMeters = weightedOverridingDistanceSum / overridingWeightSum;
            const double overridingArcFraction =
                std::clamp(subductionVolcanicArcOffsetMeters / std::max(meanOverridingDistanceMeters, 1.0), 0.0, 0.85);
            const double targetDistributed = overridingArcFraction * arcFelsicMass;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const double rawShare = targetDistributed * (overridingWeights[slot] / overridingWeightSum);
                workspace.cellRawOverridingShare[cellIndex][slot] = rawShare;
                workspace.cellIncomingArcFelsicMass[workspace.cellOverridingNeighbor[cellIndex][slot]] += rawShare;
            }
        }
    }

    // Pass 2: Capacity-limited overriding arc transfers and compensating mantle return flow.
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double arcFelsicMass = workspace.cellArcFelsicMass[cellIndex];
        if (!(arcFelsicMass > 0.0)) {
            continue;
        }
        const double crustSpecificEnergy = workspace.cellCrustSpecificEnergy[cellIndex];
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        double distributedMass = 0.0;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const double rawShare = workspace.cellRawOverridingShare[cellIndex][slot];
            if (!(rawShare > 0.0)) {
                continue;
            }
            const std::uint32_t neighbor = workspace.cellOverridingNeighbor[cellIndex][slot];
            const double neighborArea = std::max(grid.cellAreasSquareMeters[neighbor], 1.0);
            const double neighborCapacity =
                std::max(0.0, maximumFelsicCrustThicknessMeters - columns.felsicThicknessMeters[neighbor]) *
                felsicDensity * neighborArea;
            const double neighborMaxIncoming = std::min(neighborCapacity, 0.10 * columns.mantleMassKilograms[neighbor]);
            const double totalIncoming = workspace.cellIncomingArcFelsicMass[neighbor];
            const double limiter = totalIncoming > neighborMaxIncoming ? (neighborMaxIncoming / totalIncoming) : 1.0;
            const double share = rawShare * limiter;
            if (!(share > 0.0)) {
                continue;
            }
            const double movedCrustEnergy = share * crustSpecificEnergy;
            const double returnMantleEnergy = share * (columns.mantleInternalEnergyJoules[neighbor] /
                                                       std::max(columns.mantleMassKilograms[neighbor], 1.0));
            workspace.felsicDelta[neighbor] += share;
            workspace.mantleDelta[neighbor] -= share;
            workspace.mantleDelta[cellIndex] += share;
            workspace.crustEnergyDelta[cellIndex] -= movedCrustEnergy;
            workspace.crustEnergyDelta[neighbor] += movedCrustEnergy;
            workspace.mantleEnergyDelta[neighbor] -= returnMantleEnergy;
            workspace.mantleEnergyDelta[cellIndex] += returnMantleEnergy;
            distributedMass += share;
        }

        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const double localCapacity =
            std::max(0.0, maximumFelsicCrustThicknessMeters - columns.felsicThicknessMeters[cellIndex]) *
            felsicDensity * area;
        const double remainingArc = std::max(0.0, arcFelsicMass - distributedMass);
        const double localFelsic = std::min(remainingArc, localCapacity);
        const double overflowToMantle = remainingArc - localFelsic;
        workspace.felsicDelta[cellIndex] += localFelsic;
        if (overflowToMantle > 0.0) {
            const double overflowEnergy = overflowToMantle * crustSpecificEnergy;
            workspace.mantleDelta[cellIndex] += overflowToMantle;
            workspace.crustEnergyDelta[cellIndex] -= overflowEnergy;
            workspace.mantleEnergyDelta[cellIndex] += overflowEnergy;
            summary.subductedBasaltRecycledKilograms += overflowToMantle;
        }
        summary.arcFelsicProducedKilograms += distributedMass + localFelsic;
    }

    // Pass 3: Atomic commit for all columns with smooth maturity-weighted cratonic keel growth.
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double basaltChange = workspace.basaltDelta[cellIndex];
        const double felsicChange = workspace.felsicDelta[cellIndex];
        const double mantleChange = workspace.mantleDelta[cellIndex];
        const double freshRidgeFraction = workspace.cellFreshRidgeFraction[cellIndex];
        const double recycleFraction = workspace.cellSubductionFelsicRecycleFraction[cellIndex];
        if (basaltChange == 0.0 && felsicChange == 0.0 && mantleChange == 0.0 && freshRidgeFraction == 0.0 &&
            recycleFraction == 0.0) {
            continue;
        }

        columns.basaltMassKilograms[cellIndex] = std::max(0.0, columns.basaltMassKilograms[cellIndex] + basaltChange);
        columns.felsicMassKilograms[cellIndex] = std::max(0.0, columns.felsicMassKilograms[cellIndex] + felsicChange);
        columns.mantleMassKilograms[cellIndex] = std::max(1.0, columns.mantleMassKilograms[cellIndex] + mantleChange);
        columns.crustInternalEnergyJoules[cellIndex] =
            std::max(0.0, columns.crustInternalEnergyJoules[cellIndex] + workspace.crustEnergyDelta[cellIndex]);
        columns.mantleInternalEnergyJoules[cellIndex] =
            std::max(1.0, columns.mantleInternalEnergyJoules[cellIndex] + workspace.mantleEnergyDelta[cellIndex]);

        if (freshRidgeFraction > 0.0) {
            columns.crustAgeSeconds[cellIndex] *= (1.0 - freshRidgeFraction);
            columns.cratonicKeelThicknessMeters[cellIndex] *= (1.0 - freshRidgeFraction);
            columns.lithosphereThicknessMeters[cellIndex] = std::max(
                minimumLithosphereMeters, columns.lithosphereThicknessMeters[cellIndex] * (1.0 - freshRidgeFraction) +
                                              youngRidgeLithosphereThicknessMeters * freshRidgeFraction);
        }
        if (recycleFraction > 0.0) {
            columns.cratonicKeelThicknessMeters[cellIndex] *= (1.0 - recycleFraction);
        }
        if (felsicChange > 0.0) {
            const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
            const double addedFelsicMeters = felsicChange / (felsicDensity * area);
            const double newFelsicMeters = columns.felsicMassKilograms[cellIndex] / (felsicDensity * area);
            const double maturityRatio = newFelsicMeters / cratonicKeelMaturityFelsicScaleMeters;
            const double maturityWeight = (maturityRatio * maturityRatio) / (1.0 + maturityRatio * maturityRatio);
            columns.cratonicKeelThicknessMeters[cellIndex] =
                std::min(maximumCratonicKeelThicknessMeters,
                         columns.cratonicKeelThicknessMeters[cellIndex] +
                             cratonicKeelPerFelsicThicknessRatio * maturityWeight * addedFelsicMeters);
        }
        recomputeColumnCrustAndMantleTemperatures(columns, cellIndex);
    }

    // Pass 4: Symmetric elastic-strain reset across newly emplaced mid-ocean ridge crust.
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double freshRidge = 0.5 * (workspace.cellFreshRidgeFraction[edge.firstCellIndex] +
                                         workspace.cellFreshRidgeFraction[edge.secondCellIndex]);
        if (freshRidge > 0.0) {
            columns.edgeElasticStrain[edgeIndex] *= (1.0 - freshRidge);
        }
    }
}

} // namespace derivean::simulation::columnTectonics
