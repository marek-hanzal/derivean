#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnTectonics {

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

// Mid-ocean ridge decompression basalt emplacement (mantle -> basalt; White, McKenzie & O'Nions 1992) and convergent
// subduction basalt recycling + arc felsic continent differentiation (basalt -> mantle + felsic; Rapp & Watson 1995;
// Moyen & Martin 2012; Ito & Kennedy 1971), conserving exact silicate mass and internal energy per column.
inline void differentiateCrustalColumnSubstep(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                              double ridgeRateFactor, double subductionRateFactor,
                                              ColumnTectonicsStepSummary& summary) noexcept {
    const double area = std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    const double solidFraction =
        1.0 - columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[cellIndex]);
    if (!(solidFraction > 0.05)) {
        return;
    }

    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double minLith = planetColumns::minimumLithosphereThicknessMeters;

    // 1. Divergent mid-ocean ridge decompression melting where crust thinned below 7 km oceanic equilibrium.
    const double totalCrustThickness =
        columns.basaltThicknessMeters[cellIndex] + columns.felsicThicknessMeters[cellIndex];
    if (totalCrustThickness < equilibriumRidgeBasaltThicknessMeters) {
        const double missingThickness = equilibriumRidgeBasaltThicknessMeters - totalCrustThickness;
        const double emplacedMass = std::min(ridgeRateFactor * solidFraction * missingThickness * basaltDensity * area,
                                             0.10 * columns.mantleMassKilograms[cellIndex]);
        if (emplacedMass > 0.0) {
            const double transferredEnergy =
                emplacedMass * (columns.mantleInternalEnergyJoules[cellIndex] / columns.mantleMassKilograms[cellIndex]);
            columns.mantleMassKilograms[cellIndex] -= emplacedMass;
            columns.basaltMassKilograms[cellIndex] += emplacedMass;
            columns.mantleInternalEnergyJoules[cellIndex] -= transferredEnergy;
            columns.crustInternalEnergyJoules[cellIndex] += transferredEnergy;
            summary.ridgeBasaltEmplacedKilograms += emplacedMass;

            const double updatedCrustMass =
                columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex];
            const double freshFraction = std::clamp(emplacedMass / std::max(updatedCrustMass, 1.0), 0.0, 1.0);
            columns.crustAgeSeconds[cellIndex] *= (1.0 - freshFraction);
            columns.cratonicKeelThicknessMeters[cellIndex] *= (1.0 - freshFraction);
            columns.lithosphereThicknessMeters[cellIndex] =
                std::max(minLith, columns.lithosphereThicknessMeters[cellIndex] * (1.0 - freshFraction) +
                                      youngRidgeLithosphereThicknessMeters * freshFraction);
            recomputeColumnCrustAndMantleTemperatures(columns, cellIndex);
        }
    }

    // 2. Convergent subduction basalt recycling & arc felsic differentiation (smooth threshold from 16 km deep
    // anatexis under buoyant margins down to 9 km under negatively buoyant mature oceanic trenches).
    const double negativeBuoyancyFraction =
        std::clamp(columns.slabPullLoadKilogramsPerSquareMeter[cellIndex] / 5.0e5, 0.0, 1.0);
    const double effectiveThreshold = lowerCrustEclogiteAnatexisBasaltThresholdMeters +
                                      negativeBuoyancyFraction * (subductionRecyclingBasaltThresholdMeters -
                                                                  lowerCrustEclogiteAnatexisBasaltThresholdMeters);
    const double updatedBasaltThickness = columns.basaltThicknessMeters[cellIndex];
    if (updatedBasaltThickness > effectiveThreshold) {
        const double excessThickness = updatedBasaltThickness - effectiveThreshold;
        const double totalSubductedBasalt =
            std::min(columns.basaltMassKilograms[cellIndex],
                     subductionRateFactor * solidFraction * excessThickness * basaltDensity * area);
        if (totalSubductedBasalt > 0.0) {
            const double felsicCapacityMass =
                std::max(0.0, maximumFelsicCrustThicknessMeters - columns.felsicThicknessMeters[cellIndex]) *
                felsicDensity * area;
            const double arcFelsicMass =
                std::min(subductionArcFelsicConversionFraction * totalSubductedBasalt, felsicCapacityMass);
            const double recycledToMantleMass = totalSubductedBasalt - arcFelsicMass;

            const double preSubductionBasaltMass = columns.basaltMassKilograms[cellIndex];
            const double preSubductionCrustMass = preSubductionBasaltMass + columns.felsicMassKilograms[cellIndex];
            const double crustSpecificEnergy =
                preSubductionCrustMass > 0.0 ? (columns.crustInternalEnergyJoules[cellIndex] / preSubductionCrustMass)
                                             : 0.0;

            // Cloos (1993) / Clift & Vannucchi (2004) / Stern & Scholl (2010) subduction erosion & thin-veneer
            // recycling: negatively buoyant oceanic columns (B_slab > 0) drag any thin subductable felsic sediment or
            // rifted sliver down into the mantle with the descending basalt slab, conserving exact mass and energy;
            // buoyant continents have B_slab == 0 so felsicSubductionCoupling == 0 identically (never subduct).
            const double slabLoad = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
            const double subductedBasaltFraction = totalSubductedBasalt / std::max(preSubductionBasaltMass, 1.0);
            const double felsicSubductionCoupling = slabLoad > 0.0 ? (slabLoad / (slabLoad + 1.0e6)) : 0.0;
            const double recycledFelsicMass =
                columns.felsicMassKilograms[cellIndex] * subductedBasaltFraction * felsicSubductionCoupling;
            const double recycledEnergy = (recycledToMantleMass + recycledFelsicMass) * crustSpecificEnergy;

            columns.basaltMassKilograms[cellIndex] -= totalSubductedBasalt;
            columns.felsicMassKilograms[cellIndex] -= recycledFelsicMass;
            columns.cratonicKeelThicknessMeters[cellIndex] *=
                (1.0 - subductedBasaltFraction * felsicSubductionCoupling);
            columns.mantleMassKilograms[cellIndex] += recycledToMantleMass + recycledFelsicMass;
            columns.crustInternalEnergyJoules[cellIndex] -= recycledEnergy;
            columns.mantleInternalEnergyJoules[cellIndex] += recycledEnergy;

            // Emplace 60% of arc felsic melt locally and 40% across adjacent overriding (less negatively buoyant /
            // higher) neighbor columns to model the ~250-350 km magmatic arc belt width (Stern 2002; Rapp & Watson
            // 1995) with exact compensating mantle return flow & energy conservation.
            const auto& grid = *columns.grid;
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
            const double selfLoad = columns.slabPullLoadKilogramsPerSquareMeter[cellIndex];
            double overridingWeightSum = 0.0;
            std::array<double, 6U> overridingWeights{};
            std::array<std::uint32_t, 6U> overridingNeighbors{};
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t neighborIndex =
                    (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                const double buoyancyAdvantage =
                    std::max(0.0, selfLoad - columns.slabPullLoadKilogramsPerSquareMeter[neighborIndex]);
                const double elevationAdvantage =
                    std::max(0.0, columns.elevationMeters[neighborIndex] - columns.elevationMeters[cellIndex]);
                // Spread arc felsic melt strictly onto overriding (less negatively buoyant or higher) neighbors —
                // never backward onto the dense subducting oceanic plate.
                const double weight = buoyancyAdvantage / std::max(selfLoad, 1.0e5) + elevationAdvantage / 1000.0;
                overridingWeights[slot] = weight;
                overridingNeighbors[slot] = neighborIndex;
                overridingWeightSum += weight;
            }

            double distributedFelsicMass = 0.0;
            if (overridingWeightSum > 0.0 && arcFelsicMass > 0.0) {
                const double targetDistributed = 0.40 * arcFelsicMass;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighbor = overridingNeighbors[slot];
                    const double neighborArea = std::max(grid.cellAreasSquareMeters[neighbor], 1.0);
                    const double neighborCapacity =
                        std::max(0.0, maximumFelsicCrustThicknessMeters - columns.felsicThicknessMeters[neighbor]) *
                        felsicDensity * neighborArea;
                    const double share = std::min({targetDistributed * (overridingWeights[slot] / overridingWeightSum),
                                                   neighborCapacity, 0.05 * columns.mantleMassKilograms[neighbor]});
                    if (!(share > 0.0)) {
                        continue;
                    }
                    const double movedCrustEnergy = share * crustSpecificEnergy;
                    const double returnMantleEnergy = share * (columns.mantleInternalEnergyJoules[neighbor] /
                                                               std::max(columns.mantleMassKilograms[neighbor], 1.0));
                    columns.felsicMassKilograms[neighbor] += share;
                    columns.mantleMassKilograms[neighbor] -= share;
                    columns.mantleMassKilograms[cellIndex] += share;
                    columns.crustInternalEnergyJoules[cellIndex] -= movedCrustEnergy;
                    columns.crustInternalEnergyJoules[neighbor] += movedCrustEnergy;
                    columns.mantleInternalEnergyJoules[neighbor] -= returnMantleEnergy;
                    columns.mantleInternalEnergyJoules[cellIndex] += returnMantleEnergy;
                    columns.cratonicKeelThicknessMeters[neighbor] =
                        std::min(maximumCratonicKeelThicknessMeters,
                                 columns.cratonicKeelThicknessMeters[neighbor] +
                                     cratonicKeelPerFelsicThicknessRatio * (share / (felsicDensity * neighborArea)));
                    recomputeColumnCrustAndMantleTemperatures(columns, neighbor);
                    distributedFelsicMass += share;
                }
            }

            const double localFelsicMass = arcFelsicMass - distributedFelsicMass;
            columns.felsicMassKilograms[cellIndex] += localFelsicMass;
            const double addedFelsicThickness = localFelsicMass / (felsicDensity * area);
            columns.cratonicKeelThicknessMeters[cellIndex] = std::min(
                maximumCratonicKeelThicknessMeters, columns.cratonicKeelThicknessMeters[cellIndex] +
                                                        cratonicKeelPerFelsicThicknessRatio * addedFelsicThickness);

            summary.subductedBasaltRecycledKilograms += recycledToMantleMass;
            summary.arcFelsicProducedKilograms += arcFelsicMass;
            recomputeColumnCrustAndMantleTemperatures(columns, cellIndex);
        }
    }
}

} // namespace derivean::simulation::columnTectonics
