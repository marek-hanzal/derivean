#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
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

            const double preSubductionCrustMass =
                columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex];
            const double recycledEnergy =
                preSubductionCrustMass > 0.0
                    ? (recycledToMantleMass * (columns.crustInternalEnergyJoules[cellIndex] / preSubductionCrustMass))
                    : 0.0;

            columns.basaltMassKilograms[cellIndex] -= totalSubductedBasalt;
            columns.felsicMassKilograms[cellIndex] += arcFelsicMass;
            columns.mantleMassKilograms[cellIndex] += recycledToMantleMass;
            columns.crustInternalEnergyJoules[cellIndex] -= recycledEnergy;
            columns.mantleInternalEnergyJoules[cellIndex] += recycledEnergy;

            const double addedFelsicThickness = arcFelsicMass / (felsicDensity * area);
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
