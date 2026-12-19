#pragma once

#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::columnThermal {

// Cosmic microwave background radiation temperature (Fixsen 2009, ApJ 707, 916-920).
inline constexpr double cosmicMicrowaveBackgroundTemperatureKelvin = 2.72548;

// Effective turbulent magma-ocean thermal boundary-layer skin thickness (Solomatov 2000; Elkins-Tanton 2008).
inline constexpr double moltenBoundaryLayerThicknessMeters = 0.05;

// Present-day asymptotic oceanic thermal lithosphere thickness at reference 1600 K upper mantle (Parsons & Sclater
// 1977; Stein & Stein 1992).
inline constexpr double referenceEquilibriumLithosphereThicknessMeters = 95'000.0;
inline constexpr double referenceConvectingMantleTemperatureKelvin =
    thermodynamics::forsteriteEquationOfState.solidReferenceTemperatureKelvin;

// Lower-mantle D'' core-mantle thermal boundary layer thickness and mantle adiabatic temperature jump (Lay et al. 2008;
// Turcotte & Schubert 2014).
inline constexpr double coreMantleBoundaryLayerThicknessMeters = 100'000.0;
inline constexpr double mantleAdiabaticTemperatureIncreaseKelvin = 1200.0;

// Lithospheric thermal diffusivity kappa = k / (rho * c_p) [m^2/s].
inline constexpr double lithosphereThermalDiffusivitySquareMetersPerSecond =
    planetColumns::crustThermalConductivityWattsPerMeterKelvin /
    (planetColumns::referenceMantleDensityKilogramsPerCubicMeter *
     planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin);

struct ImplicitTwoNodeParameters {
    double areaSquareMeters = 0.0;
    double coreBoundaryAreaSquareMeters = 0.0;
    double durationSeconds = 0.0;
    double mantleMassKilograms = 0.0;
    double crustMassKilograms = 0.0;
    double crustThicknessMeters = 0.0;
    double lithosphereThicknessMeters = 0.0;
    double crustConductivityWattsPerMeterKelvin = 0.0;
    double emissivity = 0.94;
    double absorbedSolarFluxWattsPerSquareMeter = 0.0;
    double coreTemperatureKelvin = 0.0;
    double mantleRadiogenicEnergyJoules = 0.0;
    double crustRadiogenicEnergyJoules = 0.0;
};

struct ImplicitTwoNodeResult {
    double mantleEnergyJoules = 0.0;
    double mantleTemperatureKelvin = 0.0;
    double crustEnergyJoules = 0.0;
    double crustTemperatureKelvin = 0.0;
    double liquidFraction = 0.0;
    double skinTemperatureKelvin = 0.0;
    double radiatedEnergyJoules = 0.0;
    double solarEnergyJoules = 0.0;
    double coreHeatExtractedJoules = 0.0;
    double mantleToCrustEnergyJoules = 0.0;
};

// Smooth rheological lock-up transition across Costa et al. (2009) percolation threshold (phi_c = 0.40).
[[nodiscard]] inline double smoothMeltMobilityFactor(double liquidFraction) noexcept {
    constexpr double lowerLockFraction = 0.25;
    constexpr double upperMobileFraction = 0.55;
    const double normalized =
        std::clamp((liquidFraction - lowerLockFraction) / (upperMobileFraction - lowerLockFraction), 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

// Parameterized mantle-convection equilibrium thermal lithosphere thickness from olivine Arrhenius creep:
//   delta_eq(T_m) = delta_ref * (eta(T_m) / eta(T_ref))^(1/3)
//                 = delta_ref * exp((E* / (3 R)) * (1 / T_m - 1 / T_ref))
// (Turcotte & Schubert 2014 Ch. 6; Karato & Wu 1993 E* = 300 kJ/mol).
[[nodiscard]] inline double computeEquilibriumLithosphereThicknessMeters(double mantleTemperatureKelvin) noexcept {
    constexpr double gasConstant = material::universalGasConstantJoulesPerMoleKelvin;
    constexpr double activationEnergy = thermodynamics::forsteriteEquationOfState.solidActivationEnergyJoulesPerMole;
    const double clampedTemperature = std::max(mantleTemperatureKelvin, 500.0);
    const double exponent =
        std::clamp((activationEnergy / (3.0 * gasConstant)) *
                       ((1.0 / clampedTemperature) - (1.0 / referenceConvectingMantleTemperatureKelvin)),
                   -2.5, 1.5);
    return std::clamp(referenceEquilibriumLithosphereThicknessMeters * std::exp(exponent), 8'000.0,
                      planetColumns::maximumLithosphereThicknessMeters);
}

// Unconditionally stable implicit Backward-Euler solver for a 1D column thermal circuit:
//   Core (T_core) --[G_cmb]--> Mantle (T_m) --[G_mc]--> Crust (T_c, E_c(T_c)) --[h_surf]--> Skin (T_skin) --> Space
// Eliminates T_m(T_c) analytically and solves the resulting strictly monotonic 1D equation F(T_c) = 0 by safeguarded
// bracketed Newton iteration to < 1e-13 relative residual. Energy conservation is exact to machine precision.
[[nodiscard]] inline ImplicitTwoNodeResult solveImplicitTwoNodeThermalStep(
    double initialMantleEnergyJoules, double initialCrustEnergyJoules, double initialLiquidFraction,
    const ImplicitTwoNodeParameters& parameters) noexcept {
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    const double area = parameters.areaSquareMeters;
    const double duration = parameters.durationSeconds;
    const double mantleCapacity =
        parameters.mantleMassKilograms * planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    const double crustMass = parameters.crustMassKilograms;
    const double crustSpecificHeat = planetColumns::crustSpecificHeatCapacityJoulesPerKilogramKelvin;
    const double solidusTemperature = planetColumns::crustSolidusTemperatureKelvin;
    const double liquidusTemperature = planetColumns::crustLiquidusTemperatureKelvin;
    const double latentSpan = std::max(liquidusTemperature - solidusTemperature, 1.0);
    const double meltingSpecificHeat =
        crustSpecificHeat + planetColumns::crustLatentHeatOfFusionJoulesPerKilogram / latentSpan;

    // 1. Series solid thermal resistances (crust midpoint to surface, mantle top to crust midpoint) and log-blended
    // turbulent magma-ocean boundary layer when liquid fraction exceeds rheological lock-up.
    const double crustHalfDepth =
        std::max(1.0, 0.5 * std::min(parameters.crustThicknessMeters, parameters.lithosphereThicknessMeters));
    const double subCrustLidDepth = std::max(crustHalfDepth, parameters.lithosphereThicknessMeters - crustHalfDepth);
    const double solidSurfaceConductance = parameters.crustConductivityWattsPerMeterKelvin / crustHalfDepth;
    const double solidMantleCrustConductance =
        planetColumns::mantleThermalConductivityWattsPerMeterKelvin / subCrustLidDepth;
    const double moltenSurfaceConductance =
        parameters.crustConductivityWattsPerMeterKelvin / moltenBoundaryLayerThicknessMeters;
    const double moltenMantleCrustConductance =
        planetColumns::mantleThermalConductivityWattsPerMeterKelvin / moltenBoundaryLayerThicknessMeters;

    const double meltMobility = smoothMeltMobilityFactor(initialLiquidFraction);
    const double surfaceConductance =
        solidSurfaceConductance *
        std::pow(std::max(1.0, moltenSurfaceConductance / solidSurfaceConductance), meltMobility);
    const double mantleCrustConductancePerArea =
        solidMantleCrustConductance *
        std::pow(std::max(1.0, moltenMantleCrustConductance / solidMantleCrustConductance), meltMobility);

    const double coreConductanceTime =
        (planetColumns::mantleThermalConductivityWattsPerMeterKelvin / coreMantleBoundaryLayerThicknessMeters) *
        parameters.coreBoundaryAreaSquareMeters * duration;
    const double mantleCrustConductanceTime = mantleCrustConductancePerArea * area * duration;
    const double mantleDenominator = mantleCapacity + coreConductanceTime + mantleCrustConductanceTime;
    const double mantleRightHandBase =
        initialMantleEnergyJoules + parameters.mantleRadiogenicEnergyJoules +
        coreConductanceTime * (parameters.coreTemperatureKelvin - mantleAdiabaticTemperatureIncreaseKelvin);
    const double mantleTemperatureSlope = mantleCrustConductanceTime / mantleDenominator;

    const double spaceFlux =
        parameters.emissivity * stefanBoltzmann * std::pow(cosmicMicrowaveBackgroundTemperatureKelvin, 4.0);
    const double totalDownwellingFlux = parameters.absorbedSolarFluxWattsPerSquareMeter + spaceFlux;
    const double solarEnergyJoules = parameters.absorbedSolarFluxWattsPerSquareMeter * area * duration;

    auto evaluateResidualAndDerivative = [&](double trialCrustTemperature, double& outSkinTemperature,
                                             double& outEmittedEnergy, double& outMantleTemperature,
                                             double& outDerivative) noexcept -> double {
        const double trialCrustEnergy =
            crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(trialCrustTemperature);
        const double crustCapacityAtTemperature =
            crustMass * ((trialCrustTemperature > solidusTemperature && trialCrustTemperature < liquidusTemperature)
                             ? meltingSpecificHeat
                             : crustSpecificHeat);

        outSkinTemperature = solveSurfaceSkinTemperatureKelvin(trialCrustTemperature, surfaceConductance,
                                                               totalDownwellingFlux, parameters.emissivity);
        const double skinThirdPower = outSkinTemperature * outSkinTemperature * outSkinTemperature;
        const double skinFourthPower = skinThirdPower * outSkinTemperature;
        const double netRadiationFlux = parameters.emissivity * stefanBoltzmann *
                                        (skinFourthPower - std::pow(cosmicMicrowaveBackgroundTemperatureKelvin, 4.0));
        outEmittedEnergy = netRadiationFlux * area * duration;

        const double linearizedRadiation = 4.0 * parameters.emissivity * stefanBoltzmann * skinThirdPower;
        const double emittedDerivative =
            (area * duration) *
            ((linearizedRadiation * surfaceConductance) / std::max(linearizedRadiation + surfaceConductance, 1.0e-30));

        outMantleTemperature =
            (mantleRightHandBase + mantleCrustConductanceTime * trialCrustTemperature) / mantleDenominator;
        const double mantleToCrustEnergy = mantleCrustConductanceTime * (outMantleTemperature - trialCrustTemperature);
        const double mantleToCrustDerivative = -mantleCrustConductanceTime * (1.0 - mantleTemperatureSlope);

        outDerivative = crustCapacityAtTemperature + emittedDerivative - mantleToCrustDerivative;
        return (trialCrustEnergy - initialCrustEnergyJoules) - parameters.crustRadiogenicEnergyJoules -
               solarEnergyJoules + outEmittedEnergy - mantleToCrustEnergy;
    };

    const double initialMantleTemperature = initialMantleEnergyJoules / std::max(mantleCapacity, 1.0);
    const double initialCrustTemperature =
        crustMass > 0.0
            ? planetColumns::invertCrustSpecificEnthalpy(initialCrustEnergyJoules / crustMass).temperatureKelvin
            : initialMantleTemperature;

    double lowTemperature = cosmicMicrowaveBackgroundTemperatureKelvin;
    double highTemperature =
        std::max({initialCrustTemperature, initialMantleTemperature, parameters.coreTemperatureKelvin, 3000.0}) + 500.0;
    double skinTemperature = initialCrustTemperature;
    double emittedEnergy = 0.0;
    double mantleTemperature = initialMantleTemperature;
    double derivative = 1.0;

    while (evaluateResidualAndDerivative(highTemperature, skinTemperature, emittedEnergy, mantleTemperature,
                                         derivative) < 0.0 &&
           highTemperature < 1.0e5) {
        highTemperature *= 2.0;
    }

    double crustTemperature = std::clamp(initialCrustTemperature, lowTemperature, highTemperature);
    const double energyScale = std::max({initialCrustEnergyJoules, initialMantleEnergyJoules * 1.0e-4, 1.0});
    for (int iteration = 0; iteration < 32; ++iteration) {
        const double residual = evaluateResidualAndDerivative(crustTemperature, skinTemperature, emittedEnergy,
                                                              mantleTemperature, derivative);
        if (residual < 0.0) {
            lowTemperature = crustTemperature;
        } else {
            highTemperature = crustTemperature;
        }
        if (std::abs(residual) <= 1.0e-13 * energyScale ||
            (highTemperature - lowTemperature) <= 1.0e-12 * std::max(1.0, crustTemperature)) {
            break;
        }
        double candidate = crustTemperature;
        if (derivative > 0.0) {
            candidate = crustTemperature - residual / derivative;
        }
        if (!(candidate > lowTemperature && candidate < highTemperature)) {
            candidate = 0.5 * (lowTemperature + highTemperature);
        }
        crustTemperature = candidate;
    }

    // Final exact evaluation at converged root so every returned flux and energy obeys conservation identically.
    (void)evaluateResidualAndDerivative(crustTemperature, skinTemperature, emittedEnergy, mantleTemperature,
                                        derivative);
    const double mantleToCrustEnergy = mantleCrustConductanceTime * (mantleTemperature - crustTemperature);
    const double coreHeatExtracted =
        coreConductanceTime *
        (parameters.coreTemperatureKelvin - (mantleTemperature + mantleAdiabaticTemperatureIncreaseKelvin));
    const double finalCrustEnergy = initialCrustEnergyJoules + parameters.crustRadiogenicEnergyJoules +
                                    solarEnergyJoules - emittedEnergy + mantleToCrustEnergy;
    const double finalMantleEnergy =
        initialMantleEnergyJoules + parameters.mantleRadiogenicEnergyJoules + coreHeatExtracted - mantleToCrustEnergy;
    const auto finalCrustState = crustMass > 0.0
                                     ? planetColumns::invertCrustSpecificEnthalpy(finalCrustEnergy / crustMass)
                                     : planetColumns::CrustThermalState{crustTemperature, 0.0};

    return ImplicitTwoNodeResult{
        .mantleEnergyJoules = finalMantleEnergy,
        .mantleTemperatureKelvin = finalMantleEnergy / std::max(mantleCapacity, 1.0),
        .crustEnergyJoules = finalCrustEnergy,
        .crustTemperatureKelvin = finalCrustState.temperatureKelvin,
        .liquidFraction = finalCrustState.liquidFraction,
        .skinTemperatureKelvin = skinTemperature,
        .radiatedEnergyJoules = emittedEnergy,
        .solarEnergyJoules = solarEnergyJoules,
        .coreHeatExtractedJoules = coreHeatExtracted,
        .mantleToCrustEnergyJoules = mantleToCrustEnergy,
    };
}

} // namespace derivean::simulation::columnThermal
