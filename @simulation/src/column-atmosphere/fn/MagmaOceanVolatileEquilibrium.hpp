// Cohesive coupled Dalton magma-ocean volatile equilibrium owner (270 lines): solves multi-species Sieverts/Henry
// silicate-melt solubility jointly with Clausius-Clapeyron silicate saturation and initializes PlanetAtmosphereState.
#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-atmosphere/schema/InitialVolatileInventoryBudget.hpp"
#include "column-atmosphere/schema/PlanetAtmosphereState.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnAtmosphere {

// Exact closed-form equilibrium atmospheric mass [kg] for Sieverts-law H2O dissolution in molten silicate under
// coupled Dalton partial pressure p_i = (M_i * g / A) * (mu_mean / mu_i) (Bower et al. 2019 Eq. 2):
//   M_atm + M_melt * k_s * sqrt(M_atm * effectivePressurePerKilogram) = M_accessible.
[[nodiscard]] inline double solveWaterMagmaOceanAtmosphereMassKilograms(
    double accessibleWaterMassKilograms, double equilibratingMeltMassKilograms,
    double surfaceGravityMetersPerSecondSquared, double surfaceAreaSquareMeters,
    double mixtureMeanMolarMassKilogramsPerMole = waterMolarMassKilogramsPerMole) noexcept {
    if (!(accessibleWaterMassKilograms > 0.0)) {
        return 0.0;
    }
    if (!(equilibratingMeltMassKilograms > 0.0) || !(surfaceGravityMetersPerSecondSquared > 0.0) ||
        !(surfaceAreaSquareMeters > 0.0)) {
        return accessibleWaterMassKilograms;
    }
    const double molarRatio = std::max(mixtureMeanMolarMassKilogramsPerMole, 1.0e-4) / waterMolarMassKilogramsPerMole;
    const double linearCoefficient =
        equilibratingMeltMassKilograms * waterMeltSolubilityPerRootPascal *
        std::sqrt((surfaceGravityMetersPerSecondSquared / surfaceAreaSquareMeters) * molarRatio);
    const double discriminant = linearCoefficient * linearCoefficient + 4.0 * accessibleWaterMassKilograms;
    const double denominator = linearCoefficient + std::sqrt(std::max(discriminant, 0.0));
    const double rootAtmosphereMass = denominator > 0.0 ? ((2.0 * accessibleWaterMassKilograms) / denominator) : 0.0;
    return std::clamp(rootAtmosphereMass * rootAtmosphereMass, 0.0, accessibleWaterMassKilograms);
}

// Exact closed-form equilibrium atmospheric mass [kg] for linear Henry-law dissolution (CO2, N2) in molten silicate
// under coupled Dalton partial pressure p_i = (M_i * g / A) * (mu_mean / mu_i) (Bower et al. 2019 Eq. 2):
//   M_atm * (1 + M_melt * k_H * (g / A) * (mu_mean / mu_i)) = M_accessible.
[[nodiscard]] inline double solveLinearHenryMagmaOceanAtmosphereMassKilograms(
    double accessibleMassKilograms, double equilibratingMeltMassKilograms, double solubilityPerPascal,
    double surfaceGravityMetersPerSecondSquared, double surfaceAreaSquareMeters,
    double speciesMolarMassKilogramsPerMole = 1.0, double mixtureMeanMolarMassKilogramsPerMole = 1.0) noexcept {
    if (!(accessibleMassKilograms > 0.0)) {
        return 0.0;
    }
    if (!(equilibratingMeltMassKilograms > 0.0) || !(solubilityPerPascal > 0.0) ||
        !(surfaceGravityMetersPerSecondSquared > 0.0) || !(surfaceAreaSquareMeters > 0.0)) {
        return accessibleMassKilograms;
    }
    const double molarRatio =
        std::max(mixtureMeanMolarMassKilogramsPerMole, 1.0e-4) / std::max(speciesMolarMassKilogramsPerMole, 1.0e-4);
    const double partitionFactor = 1.0 + equilibratingMeltMassKilograms * solubilityPerPascal *
                                             (surfaceGravityMetersPerSecondSquared / surfaceAreaSquareMeters) *
                                             molarRatio;
    return std::clamp(accessibleMassKilograms / partitionFactor, 0.0, accessibleMassKilograms);
}

// Coupled multi-species Dalton magma-ocean equilibrium (H2O Sieverts + CO2 Henry + N2 Henry + optional silicate vapor
// saturation). Converges mean molar mass mu_mean via fixed-point iteration to < 1e-13 relative error (Bower et al.
// 2019 Eq. 2).
inline void solveCoupledDaltonMagmaOceanEquilibrium(
    double accessibleWaterMassKilograms, double accessibleCarbonDioxideMassKilograms,
    double accessibleNitrogenMassKilograms, double equilibratingMeltMassKilograms, double surfaceTemperatureKelvin,
    double maximumSilicateVaporMassKilograms, double fixedSilicateVaporMassKilograms, bool solveSilicateSaturation,
    double surfaceGravityMetersPerSecondSquared, double surfaceAreaSquareMeters, double& outAtmosphericWaterKilograms,
    double& outAtmosphericCarbonDioxideKilograms, double& outAtmosphericNitrogenKilograms,
    double& outAtmosphericSilicateKilograms) noexcept {
    double mixtureMeanMolarMass = carbonDioxideMolarMassKilogramsPerMole;
    const double silicateSaturationPressure =
        solveSilicateSaturation ? computeSilicateSaturationVaporPressurePascals(surfaceTemperatureKelvin) : 0.0;
    const double waterSaturationPressure = computeWaterSaturationVaporPressurePascals(surfaceTemperatureKelvin);

    double waterVaporMass = 0.0;
    double carbonDioxideMass = 0.0;
    double nitrogenMass = 0.0;
    double silicateMass = std::max(0.0, fixedSilicateVaporMassKilograms);

    for (int iteration = 0; iteration < 24; ++iteration) {
        const double totalEquilibriumWater = solveWaterMagmaOceanAtmosphereMassKilograms(
            accessibleWaterMassKilograms, equilibratingMeltMassKilograms, surfaceGravityMetersPerSecondSquared,
            surfaceAreaSquareMeters, mixtureMeanMolarMass);
        carbonDioxideMass = solveLinearHenryMagmaOceanAtmosphereMassKilograms(
            accessibleCarbonDioxideMassKilograms, equilibratingMeltMassKilograms, carbonDioxideMeltSolubilityPerPascal,
            surfaceGravityMetersPerSecondSquared, surfaceAreaSquareMeters, carbonDioxideMolarMassKilogramsPerMole,
            mixtureMeanMolarMass);
        nitrogenMass = solveLinearHenryMagmaOceanAtmosphereMassKilograms(
            accessibleNitrogenMassKilograms, equilibratingMeltMassKilograms, nitrogenMeltSolubilityPerPascal,
            surfaceGravityMetersPerSecondSquared, surfaceAreaSquareMeters, nitrogenMolarMassKilogramsPerMole,
            mixtureMeanMolarMass);

        if (std::isfinite(waterSaturationPressure)) {
            const double dryMass = carbonDioxideMass + nitrogenMass + silicateMass;
            const double dryMoles = (carbonDioxideMass / carbonDioxideMolarMassKilogramsPerMole) +
                                    (nitrogenMass / nitrogenMolarMassKilogramsPerMole) +
                                    (silicateMass / silicateVaporMolarMassKilogramsPerMole);
            const double dryPressurePascals =
                dryMass * (surfaceGravityMetersPerSecondSquared / std::max(surfaceAreaSquareMeters, 1.0));
            const double columnFactor =
                computeWaterVaporColumnCompressionFactor(dryPressurePascals, waterSaturationPressure);
            const double maximumVaporMass = solveDaltonSaturatedWaterVaporMassKilograms(
                dryMass, dryMoles, columnFactor * waterSaturationPressure, surfaceAreaSquareMeters,
                surfaceGravityMetersPerSecondSquared);
            waterVaporMass = std::min(totalEquilibriumWater, maximumVaporMass);
        } else {
            waterVaporMass = totalEquilibriumWater;
        }

        if (solveSilicateSaturation) {
            const double nonSilicateMass = waterVaporMass + carbonDioxideMass + nitrogenMass;
            const double nonSilicateMoles = (waterVaporMass / waterMolarMassKilogramsPerMole) +
                                            (carbonDioxideMass / carbonDioxideMolarMassKilogramsPerMole) +
                                            (nitrogenMass / nitrogenMolarMassKilogramsPerMole);
            const double desiredSilicateMass = solveDaltonSpeciesMassForPartialPressureKilograms(
                nonSilicateMass, nonSilicateMoles, silicateVaporMolarMassKilogramsPerMole, silicateSaturationPressure,
                surfaceAreaSquareMeters, surfaceGravityMetersPerSecondSquared);
            silicateMass = std::min(desiredSilicateMass, std::max(0.0, maximumSilicateVaporMassKilograms));
        }

        const double totalGasMass = waterVaporMass + carbonDioxideMass + nitrogenMass + silicateMass;
        const double totalMoles = (waterVaporMass / waterMolarMassKilogramsPerMole) +
                                  (carbonDioxideMass / carbonDioxideMolarMassKilogramsPerMole) +
                                  (nitrogenMass / nitrogenMolarMassKilogramsPerMole) +
                                  (silicateMass / silicateVaporMolarMassKilogramsPerMole);
        if (totalGasMass > 0.0 && totalMoles > 0.0) {
            const double nextMeanMolarMass = std::clamp(totalGasMass / totalMoles, 0.002, 0.10);
            const double relativeChange =
                std::abs(nextMeanMolarMass - mixtureMeanMolarMass) / std::max(nextMeanMolarMass, 1.0e-6);
            mixtureMeanMolarMass = nextMeanMolarMass;
            if (relativeChange < 1.0e-13) {
                break;
            }
        }
    }

    // Return total degassed H2O (vapor + any condensed surface phase if T < T_c) so callers split condensation cleanly.
    outAtmosphericWaterKilograms = solveWaterMagmaOceanAtmosphereMassKilograms(
        accessibleWaterMassKilograms, equilibratingMeltMassKilograms, surfaceGravityMetersPerSecondSquared,
        surfaceAreaSquareMeters, mixtureMeanMolarMass);
    outAtmosphericCarbonDioxideKilograms = carbonDioxideMass;
    outAtmosphericNitrogenKilograms = nitrogenMass;
    outAtmosphericSilicateKilograms = silicateMass;
}

// Smooth magma-ocean equilibrating mantle mass fraction in [0, maximumEquilibratingMagmaOceanMantleFraction] driven by
// bulk upper-mantle crystallization (3 GPa forsteriteEquationOfState solidus/liquidus & Costa et al. 2009 rheological
// lock-up at phi_c = 0.40, T_m ~ 1909 K; Elkins-Tanton 2008; Bower et al. 2019). Exsolves supercritical H2O steam into
// the atmosphere as the upper mantle crystallizes before surface basalt crust lock-up at 1520 K.
[[nodiscard]] inline double computeEquilibratingMagmaOceanFraction(double meanSurfaceLiquidFraction,
                                                                   double meanMantleTemperatureKelvin) noexcept {
    constexpr double mantleLockupTransitionWidth = 0.08;
    const double surfaceMeltWeight = std::clamp(meanSurfaceLiquidFraction, 0.0, 1.0);
    const double mantleLiquidFraction = planetColumns::mantleLiquidFractionFromTemperature(meanMantleTemperatureKelvin);
    static const double lockupBaselineAtZero =
        0.5 * (1.0 + std::erf(-planetColumns::crustMeltPercolationThreshold / mantleLockupTransitionWidth));
    static const double lockupBaselineAtOne =
        0.5 * (1.0 + std::erf((1.0 - planetColumns::crustMeltPercolationThreshold) / mantleLockupTransitionWidth));
    const double rawLockupMobility =
        0.5 * (1.0 + std::erf((mantleLiquidFraction - planetColumns::crustMeltPercolationThreshold) /
                              mantleLockupTransitionWidth));
    const double normalizedMantleLockup = std::clamp((rawLockupMobility - lockupBaselineAtZero) /
                                                         std::max(lockupBaselineAtOne - lockupBaselineAtZero, 1.0e-12),
                                                     0.0, 1.0);
    return maximumEquilibratingMagmaOceanMantleFraction * surfaceMeltWeight * mantleLiquidFraction *
           normalizedMantleLockup;
}

[[nodiscard]] inline InitialVolatileInventoryBudget computeInitialVolatileInventoryBudget(
    double nonCoreMassKilograms, bool enableAtmosphere, double volatileInventoryScale) noexcept {
    if (!enableAtmosphere || !(nonCoreMassKilograms > 0.0) || !(volatileInventoryScale > 0.0)) {
        return {};
    }
    const double clampedScale = std::clamp(volatileInventoryScale, 0.0, 10.0);
    return InitialVolatileInventoryBudget{
        .totalWaterMassKilograms = nonCoreMassKilograms * earthReferenceWaterMassFractionOfSilicate * clampedScale,
        .totalCarbonDioxideMassKilograms =
            nonCoreMassKilograms * earthReferenceCarbonDioxideMassFractionOfSilicate * clampedScale,
        .totalNitrogenMassKilograms =
            nonCoreMassKilograms * earthReferenceNitrogenMassFractionOfSilicate * clampedScale,
    };
}

// Populates initial PlanetAtmosphereState at t = 0 from exact magma-ocean solubility partitioning + Clausius-Clapeyron
// silicate vapor equilibrium (drawn conservatively out of initial primordial basalt crust mass).
[[nodiscard]] inline PlanetAtmosphereState initializePlanetAtmosphereState(
    const InitialVolatileInventoryBudget& budget, double totalMantleMassKilograms, double totalBasaltMassKilograms,
    double surfaceGravityMetersPerSecondSquared, double surfaceAreaSquareMeters, double meanSurfaceTemperatureKelvin,
    double meanMantleTemperatureKelvin, double meanSurfaceLiquidFraction,
    double& outInitialSilicateVaporMassKilograms) noexcept {
    PlanetAtmosphereState state{};
    outInitialSilicateVaporMassKilograms = 0.0;
    if (!(budget.totalVolatileMassKilograms() > 0.0) && !(totalBasaltMassKilograms > 0.0)) {
        return state;
    }

    const double magmaOceanFraction =
        computeEquilibratingMagmaOceanFraction(meanSurfaceLiquidFraction, meanMantleTemperatureKelvin);
    state.minimumObservedMagmaOceanFraction = magmaOceanFraction;
    const double equilibratingMeltMass = magmaOceanFraction * std::max(totalMantleMassKilograms, 0.0);

    // Deep-mantle solid/interstitial retention reserve stays dissolved in mantle; upper accessible reservoir partitions
    // strictly by coupled Dalton Sieverts/Henry solubility + Clausius-Clapeyron silicate equilibrium (Bower et al.
    // 2019).
    const double deepMantleWater = budget.totalWaterMassKilograms * deepMantleWaterRetentionFraction;
    const double accessibleWater = budget.totalWaterMassKilograms - deepMantleWater;
    const double deepMantleCarbonDioxide =
        budget.totalCarbonDioxideMassKilograms * deepMantleCarbonDioxideRetentionFraction;
    const double accessibleCarbonDioxide = budget.totalCarbonDioxideMassKilograms - deepMantleCarbonDioxide;
    const double deepMantleNitrogen = budget.totalNitrogenMassKilograms * deepMantleNitrogenRetentionFraction;
    const double accessibleNitrogen = budget.totalNitrogenMassKilograms - deepMantleNitrogen;
    const double maximumVaporizableSilicateMass =
        maximumSilicateVaporCrustMassFraction * std::max(totalBasaltMassKilograms, 0.0);

    double equilibriumAtmosphericWater = 0.0;
    double equilibriumAtmosphericCarbonDioxide = 0.0;
    double equilibriumAtmosphericNitrogen = 0.0;
    double equilibriumSilicateVaporMass = 0.0;
    solveCoupledDaltonMagmaOceanEquilibrium(
        accessibleWater, accessibleCarbonDioxide, accessibleNitrogen, equilibratingMeltMass,
        meanSurfaceTemperatureKelvin, maximumVaporizableSilicateMass, 0.0, true, surfaceGravityMetersPerSecondSquared,
        surfaceAreaSquareMeters, equilibriumAtmosphericWater, equilibriumAtmosphericCarbonDioxide,
        equilibriumAtmosphericNitrogen, equilibriumSilicateVaporMass);

    state.mantleWaterMassKilograms = budget.totalWaterMassKilograms - equilibriumAtmosphericWater;
    state.mantleCarbonDioxideMassKilograms =
        budget.totalCarbonDioxideMassKilograms - equilibriumAtmosphericCarbonDioxide;
    state.mantleNitrogenMassKilograms = budget.totalNitrogenMassKilograms - equilibriumAtmosphericNitrogen;

    state.atmosphericCarbonDioxideMassKilograms = equilibriumAtmosphericCarbonDioxide;
    state.atmosphericNitrogenMassKilograms = equilibriumAtmosphericNitrogen;
    outInitialSilicateVaporMassKilograms = equilibriumSilicateVaporMass;
    state.atmosphericSilicateVaporMassKilograms = equilibriumSilicateVaporMass;

    // Partition atmospheric H2O against saturation curve using exact Dalton closure if planet starts below critical T.
    const double dryMass =
        equilibriumAtmosphericCarbonDioxide + equilibriumAtmosphericNitrogen + equilibriumSilicateVaporMass;
    const double dryMoles = (equilibriumAtmosphericCarbonDioxide / carbonDioxideMolarMassKilogramsPerMole) +
                            (equilibriumAtmosphericNitrogen / nitrogenMolarMassKilogramsPerMole) +
                            (equilibriumSilicateVaporMass / silicateVaporMolarMassKilogramsPerMole);
    const double dryPressurePascals =
        dryMass * (surfaceGravityMetersPerSecondSquared / std::max(surfaceAreaSquareMeters, 1.0));
    const double waterSaturationPressure = computeWaterSaturationVaporPressurePascals(meanSurfaceTemperatureKelvin);
    if (std::isfinite(waterSaturationPressure)) {
        const double columnFactor =
            computeWaterVaporColumnCompressionFactor(dryPressurePascals, waterSaturationPressure);
        const double maximumVaporMass =
            solveDaltonSaturatedWaterVaporMassKilograms(dryMass, dryMoles, columnFactor * waterSaturationPressure,
                                                        surfaceAreaSquareMeters, surfaceGravityMetersPerSecondSquared);
        state.atmosphericWaterVaporMassKilograms = std::min(equilibriumAtmosphericWater, maximumVaporMass);
        state.condensedSurfaceWaterMassKilograms =
            std::max(0.0, equilibriumAtmosphericWater - state.atmosphericWaterVaporMassKilograms);
    } else {
        state.atmosphericWaterVaporMassKilograms = equilibriumAtmosphericWater;
        state.condensedSurfaceWaterMassKilograms = 0.0;
    }

    state.volatileAndAtmosphereInternalEnergyJoules =
        computeVolatileReservoirTargetEnergyJoules(state, meanSurfaceTemperatureKelvin, meanMantleTemperatureKelvin);
    state.lastEquilibratedMantleTemperatureKelvin = std::max(meanMantleTemperatureKelvin, 1.0);
    refreshDerivedAtmosphereState(state, surfaceGravityMetersPerSecondSquared, surfaceAreaSquareMeters,
                                  meanSurfaceTemperatureKelvin);
    return state;
}

} // namespace derivean::simulation::columnAtmosphere
