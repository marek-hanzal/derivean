// Cohesive 1D implicit two-node radiative-conductive-latent column thermal solver (~392 lines): solves exact coupled
// Stefan-Boltzmann surface radiation, crust-mantle conduction, CMB adiabatic exchange, and smooth lithosphere growth.
#pragma once

#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::columnThermal {

// Cosmic microwave background radiation temperature (Fixsen 2009, ApJ 707, 916-920; docs/credits.md).
inline constexpr double cosmicMicrowaveBackgroundTemperatureKelvin = 2.72548;

// Intentional simplification (replaces full turbulent Rayleigh-number skin scaling delta_TBL(Ra) of Solomatov 2000 /
// Lebrun et al. 2013): fixed 10 mm turbulent magma-ocean thermal boundary-layer skin reconciled with docs/credits.md.
inline constexpr double moltenBoundaryLayerThicknessMeters = 0.010;

// Rheological lock-up transition width for smooth erf mobility (Costa et al. 2009; docs/credits.md).
inline constexpr double meltMobilityTransitionWidth = 0.08;

// Present-day asymptotic oceanic thermal lithosphere thickness at reference 1600 K upper mantle (Parsons & Sclater
// 1977; Stein & Stein 1992). Intentional simplification: omits explicit (g * Delta T)^(-1/3) gravity/contrast factor in
// Ra.
inline constexpr double referenceEquilibriumLithosphereThicknessMeters = 95'000.0;
inline constexpr double referenceConvectingMantleTemperatureKelvin =
    thermodynamics::forsteriteEquationOfState.solidReferenceTemperatureKelvin;
inline constexpr double minimumEquilibriumLithosphereThicknessMeters = 8'000.0;

// Intentional simplification (replaces full spherical lower-mantle boundary-layer scaling): fixed 100 km Earth-scale
// D'' thermal boundary layer thickness (Lay, Hernlund & Buffett 2008; docs/credits.md). Valid for Earth-mass cores;
// clamped to <= 0.5 * coreRadiusMeters for small planetary cores.
inline constexpr double referenceCoreMantleBoundaryLayerThicknessMeters = 100'000.0;

// Mantle-lithosphere thermal diffusivity kappa = k_mantle / (rho_mantle * c_p,mantle) = 1.010e-6 m^2/s
// (reconciled with docs/credits.md and Turcotte & Schubert 2014 Ch. 4).
inline constexpr double lithosphereThermalDiffusivitySquareMetersPerSecond =
    planetColumns::mantleThermalConductivityWattsPerMeterKelvin /
    (planetColumns::referenceMantleDensityKilogramsPerCubicMeter *
     planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin);

// Thermal remelting timescale for smooth lithosphere thinning above rheological lock-up (~10 kyr convective erosion).
inline constexpr double moltenLithosphereErosionTimescaleSeconds = 1.0e4 * chronology::secondsPerJulianYear;

struct ImplicitTwoNodeParameters {
    double areaSquareMeters = 0.0;
    double coreBoundaryAreaSquareMeters = 0.0;
    double coreBoundaryLayerThicknessMeters = referenceCoreMantleBoundaryLayerThicknessMeters;
    double durationSeconds = 0.0;
    double mantleMassKilograms = 0.0;
    double crustMassKilograms = 0.0;
    double felsicMassFraction = 0.0;
    double ironMassFraction = 0.0;
    double crustThicknessMeters = 0.0;
    double lithosphereThicknessMeters = 0.0;
    double crustConductivityWattsPerMeterKelvin = 0.0;
    double emissivity = 0.94;
    // Effective outgoing longwave radiative emissivity after atmospheric greenhouse blanketing (equals emissivity in
    // vacuum when enableAtmosphere == false or tau_IR == 0).
    double effectiveRadiativeEmissivity = 0.0;
    double absorbedSolarFluxWattsPerSquareMeter = 0.0;
    double coreTemperatureKelvin = 0.0;
    double surfaceGravityMetersPerSecondSquared = 9.81;
    double mantleDepthMeters = 2.89e6;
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
    double endMeltMobility = 0.0;
};

// C-infinity smooth rheological solid-to-liquid mobility transition centered at Costa et al. (2009) percolation
// threshold (phi_c = 0.40, width 0.08; reconciled with docs/credits.md).
[[nodiscard]] inline double smoothMeltMobilityFactor(double liquidFraction) noexcept {
    if (liquidFraction == 0.0) {
        static const double mobilityAtZero =
            0.5 * (1.0 + std::erf(-planetColumns::crustMeltPercolationThreshold / meltMobilityTransitionWidth));
        return mobilityAtZero;
    }
    if (liquidFraction == 1.0) {
        static const double mobilityAtOne =
            0.5 * (1.0 + std::erf((1.0 - planetColumns::crustMeltPercolationThreshold) / meltMobilityTransitionWidth));
        return mobilityAtOne;
    }
    return 0.5 * (1.0 + std::erf((liquidFraction - planetColumns::crustMeltPercolationThreshold) /
                                 meltMobilityTransitionWidth));
}

// Parameterized mantle-convection equilibrium thermal lithosphere thickness from olivine Arrhenius creep:
//   delta_eq(T_m) = delta_ref * exp((E* / (3 R)) * (1 / T_m - 1 / T_ref))
// (Turcotte & Schubert 2014 Ch. 6; Karato & Wu 1993 E* = 300 kJ/mol).
[[nodiscard]] inline double computeEquilibriumLithosphereThicknessMeters(double mantleTemperatureKelvin) noexcept {
    constexpr double gasConstant = material::universalGasConstantJoulesPerMoleKelvin;
    constexpr double activationEnergy = thermodynamics::forsteriteEquationOfState.solidActivationEnergyJoulesPerMole;
    const double clampedTemperature = std::max(mantleTemperatureKelvin, 500.0);
    const double exponent =
        std::clamp((activationEnergy / (3.0 * gasConstant)) *
                       ((1.0 / clampedTemperature) - (1.0 / referenceConvectingMantleTemperatureKelvin)),
                   -2.5, 1.5);
    return std::clamp(referenceEquilibriumLithosphereThicknessMeters * std::exp(exponent),
                      minimumEquilibriumLithosphereThicknessMeters, planetColumns::maximumLithosphereThicknessMeters);
}

// Exact C-infinity smooth analytical plate-model evolution for H_L^2 (Turcotte & Schubert 2014 Ch. 4):
//   Solid regime:  d(H^2)/dt = pi * kappa * (1 - H^2 / H_eq^2)
//   Molten regime: smooth convective erosion toward minimumLithosphereThicknessMeters weighted by melt mobility.
// Eliminates both the H == H_eq slope kink and any discontinuous teleportation at phi == 0.40.
[[nodiscard]] inline double advanceLithosphereThicknessMetersSmoothWithMobility(double currentThicknessMeters,
                                                                                double equilibriumThicknessMeters,
                                                                                double mobility,
                                                                                double durationSeconds) noexcept {
    const double solidWeight = 1.0 - mobility;
    const double minimumSquared =
        planetColumns::minimumLithosphereThicknessMeters * planetColumns::minimumLithosphereThicknessMeters;
    const double equilibriumSquared = equilibriumThicknessMeters * equilibriumThicknessMeters;
    const double solidRatePerSecond =
        (std::numbers::pi * lithosphereThermalDiffusivitySquareMetersPerSecond) / std::max(equilibriumSquared, 1.0);
    const double moltenRatePerSecond = 1.0 / moltenLithosphereErosionTimescaleSeconds;

    const double totalRate = solidWeight * solidRatePerSecond + mobility * moltenRatePerSecond;
    const double targetSquared = totalRate > 0.0 ? ((solidWeight * solidRatePerSecond * equilibriumSquared +
                                                     mobility * moltenRatePerSecond * minimumSquared) /
                                                    totalRate)
                                                 : equilibriumSquared;
    const double decayFactor = std::exp(-totalRate * std::max(durationSeconds, 0.0));
    const double nextSquared =
        targetSquared + (currentThicknessMeters * currentThicknessMeters - targetSquared) * decayFactor;
    return std::clamp(std::sqrt(std::max(nextSquared, minimumSquared)),
                      planetColumns::minimumLithosphereThicknessMeters,
                      planetColumns::maximumLithosphereThicknessMeters);
}

[[nodiscard]] inline double advanceLithosphereThicknessMetersSmooth(double currentThicknessMeters,
                                                                    double equilibriumThicknessMeters,
                                                                    double liquidFraction,
                                                                    double durationSeconds) noexcept {
    return advanceLithosphereThicknessMetersSmoothWithMobility(
        currentThicknessMeters, equilibriumThicknessMeters, smoothMeltMobilityFactor(liquidFraction), durationSeconds);
}

namespace detail {

[[nodiscard]] inline ImplicitTwoNodeResult solveImplicitTwoNodeFixedMobility(
    double initialMantleEnergyJoules, double initialCrustEnergyJoules, double meltMobility,
    const ImplicitTwoNodeParameters& parameters) noexcept {
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    const double area = parameters.areaSquareMeters;
    const double duration = parameters.durationSeconds;
    const double mantleCapacity =
        parameters.mantleMassKilograms * planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    const double crustMass = parameters.crustMassKilograms;
    const auto phase =
        planetColumns::computeCrustPhaseProperties(parameters.felsicMassFraction, parameters.ironMassFraction);
    const double latentSpan = std::max(phase.liquidusTemperatureKelvin - phase.solidusTemperatureKelvin, 1.0);
    const double meltingSpecificHeat =
        phase.specificHeatJoulesPerKilogramKelvin + phase.latentHeatJoulesPerKilogram / latentSpan;

    // Exact two-layer series thermal resistance (upper half-crust k_c, lower half-crust k_c + mantle lid k_m),
    // smoothly log-blended toward the turbulent magma-ocean boundary layer when molten.
    const double crustHalfDepth =
        std::max(1.0, 0.5 * std::min(parameters.crustThicknessMeters, parameters.lithosphereThicknessMeters));
    const double lowerCrustLidDepth = std::max(
        0.0, std::min(parameters.crustThicknessMeters, parameters.lithosphereThicknessMeters) - crustHalfDepth);
    const double subCrustMantleLidDepth =
        std::max(0.0, parameters.lithosphereThicknessMeters - parameters.crustThicknessMeters);
    const double solidSurfaceResistance = crustHalfDepth / parameters.crustConductivityWattsPerMeterKelvin;
    const double solidMantleCrustResistance =
        std::max(solidSurfaceResistance,
                 (lowerCrustLidDepth / parameters.crustConductivityWattsPerMeterKelvin) +
                     (subCrustMantleLidDepth / planetColumns::mantleThermalConductivityWattsPerMeterKelvin));
    const double solidSurfaceConductance = 1.0 / solidSurfaceResistance;
    const double solidMantleCrustConductance = 1.0 / solidMantleCrustResistance;
    const double moltenSurfaceConductance =
        parameters.crustConductivityWattsPerMeterKelvin / moltenBoundaryLayerThicknessMeters;
    const double moltenMantleCrustConductance =
        planetColumns::mantleThermalConductivityWattsPerMeterKelvin / moltenBoundaryLayerThicknessMeters;

    const double initialMantleTemperatureForMobility = initialMantleEnergyJoules / std::max(mantleCapacity, 1.0);
    // Mantle rheological lock-up derived from catalog forsteriteEquationOfState solidus/liquidus at upper-mantle
    // pressure (3 GPa, ~90 km base of lithosphere; Katz et al. 2003) and Costa et al. (2009) smooth percolation
    // mobility (phi_c = 0.40): once bulk upper mantle solidifies into creeping peridotite (T_m < ~1900 K), turbulent
    // 10 mm magma-ocean coupling ceases even under a warm greenhouse blanket.
    static const double upperMantleSolidusKelvin =
        thermodynamics::solidusTemperatureKelvin(thermodynamics::forsteriteEquationOfState, 3.0e9);
    static const double upperMantleLiquidusKelvin =
        thermodynamics::liquidusTemperatureKelvin(thermodynamics::forsteriteEquationOfState, 3.0e9);
    const double mantleLiquidFraction =
        std::clamp((initialMantleTemperatureForMobility - upperMantleSolidusKelvin) /
                       std::max(upperMantleLiquidusKelvin - upperMantleSolidusKelvin, 1.0),
                   0.0, 1.0);
    const double mantleMeltMobility = smoothMeltMobilityFactor(mantleLiquidFraction);
    const double effectiveMantleCrustMobility = meltMobility * mantleMeltMobility;

    const double surfaceConductance =
        solidSurfaceConductance *
        std::pow(std::max(1.0, moltenSurfaceConductance / solidSurfaceConductance), meltMobility);
    const double mantleCrustConductancePerArea =
        solidMantleCrustConductance *
        std::pow(std::max(1.0, moltenMantleCrustConductance / solidMantleCrustConductance),
                 effectiveMantleCrustMobility);

    // Planet-scaled lower-mantle adiabat multiplier: T_lower_mantle = (1 + adiabatFactor) * T_m.
    const double adiabatExponent = std::clamp(planetColumns::mantleAdiabatCompressionReductionFactor *
                                                  planetColumns::mantleThermalExpansionCoefficientPerKelvin *
                                                  std::max(parameters.surfaceGravityMetersPerSecondSquared, 0.0) *
                                                  std::max(parameters.mantleDepthMeters, 0.0) /
                                                  planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin,
                                              0.0, 2.5);
    const double lowerMantleAdiabatMultiplier = std::exp(adiabatExponent);

    const double coreConductanceTime = (planetColumns::mantleThermalConductivityWattsPerMeterKelvin /
                                        std::max(parameters.coreBoundaryLayerThicknessMeters, 1.0)) *
                                       parameters.coreBoundaryAreaSquareMeters * duration;
    const double mantleCrustConductanceTime = mantleCrustConductancePerArea * area * duration;
    // Exact linear elimination of T_m(T_c) from Backward-Euler mantle energy balance:
    //   C_m T_m - E_m0 = Q_rad,m + G_cmb*dt*(T_core - lowerMantleAdiabatMultiplier*T_m) - G_mc*dt*(T_m - T_c)
    const double mantleDenominator =
        mantleCapacity + coreConductanceTime * lowerMantleAdiabatMultiplier + mantleCrustConductanceTime;
    const double mantleRightHandBase = initialMantleEnergyJoules + parameters.mantleRadiogenicEnergyJoules +
                                       coreConductanceTime * parameters.coreTemperatureKelvin;
    const double mantleTemperatureSlope = mantleCrustConductanceTime / mantleDenominator;

    constexpr double cosmicBackgroundFourthPower =
        cosmicMicrowaveBackgroundTemperatureKelvin * cosmicMicrowaveBackgroundTemperatureKelvin *
        cosmicMicrowaveBackgroundTemperatureKelvin * cosmicMicrowaveBackgroundTemperatureKelvin;
    const double effectiveEmissivity =
        parameters.effectiveRadiativeEmissivity > 0.0 ? parameters.effectiveRadiativeEmissivity : parameters.emissivity;
    const double spaceFlux = effectiveEmissivity * stefanBoltzmann * cosmicBackgroundFourthPower;
    const double totalDownwellingFlux = parameters.absorbedSolarFluxWattsPerSquareMeter + spaceFlux;
    const double solarEnergyJoules = parameters.absorbedSolarFluxWattsPerSquareMeter * area * duration;

    auto evaluateResidualAndDerivative = [&](double trialCrustTemperature, double& outSkinTemperature,
                                             double& outEmittedEnergy, double& outMantleTemperature,
                                             double& outDerivative) noexcept -> double {
        const double trialCrustEnergy =
            crustMass * planetColumns::crustSpecificEnthalpyWithProperties(trialCrustTemperature, phase);
        const double crustCapacityAtTemperature =
            crustMass * ((trialCrustTemperature > phase.solidusTemperatureKelvin &&
                          trialCrustTemperature < phase.liquidusTemperatureKelvin)
                             ? meltingSpecificHeat
                             : phase.specificHeatJoulesPerKilogramKelvin);

        outSkinTemperature = solveSurfaceSkinTemperatureKelvin(trialCrustTemperature, surfaceConductance,
                                                               totalDownwellingFlux, effectiveEmissivity);
        const double skinThirdPower = outSkinTemperature * outSkinTemperature * outSkinTemperature;
        const double skinFourthPower = skinThirdPower * outSkinTemperature;
        const double netRadiationFlux =
            effectiveEmissivity * stefanBoltzmann * (skinFourthPower - cosmicBackgroundFourthPower);
        outEmittedEnergy = netRadiationFlux * area * duration;

        const double linearizedRadiation = 4.0 * effectiveEmissivity * stefanBoltzmann * skinThirdPower;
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
            ? planetColumns::invertCrustSpecificEnthalpyWithProperties(initialCrustEnergyJoules / crustMass, phase)
                  .temperatureKelvin
            : initialMantleTemperature;

    double lowTemperature = cosmicMicrowaveBackgroundTemperatureKelvin;
    double highTemperature =
        std::max({initialCrustTemperature, initialMantleTemperature, parameters.coreTemperatureKelvin, 3000.0}) + 500.0;
    double skinTemperature = initialCrustTemperature;
    double emittedEnergy = 0.0;
    double mantleTemperature = initialMantleTemperature;
    double derivative = 1.0;

    double crustTemperature = std::clamp(initialCrustTemperature, lowTemperature, highTemperature);
    const double energyScale = std::max({initialCrustEnergyJoules, initialMantleEnergyJoules * 1.0e-4, 1.0});
    bool evaluatedAtCurrentTemperature = false;
    bool highBoundVerified = false;
    for (int iteration = 0; iteration < 32; ++iteration) {
        const double residual = evaluateResidualAndDerivative(crustTemperature, skinTemperature, emittedEnergy,
                                                              mantleTemperature, derivative);
        evaluatedAtCurrentTemperature = true;
        if (residual < 0.0) {
            lowTemperature = crustTemperature;
            if (!highBoundVerified) {
                double boundSkinTemperature = 0.0;
                double boundEmittedEnergy = 0.0;
                double boundMantleTemperature = 0.0;
                double boundDerivative = 1.0;
                while (evaluateResidualAndDerivative(highTemperature, boundSkinTemperature, boundEmittedEnergy,
                                                     boundMantleTemperature, boundDerivative) < 0.0 &&
                       highTemperature < 1.0e5) {
                    highTemperature *= 2.0;
                }
                highBoundVerified = true;
            }
        } else {
            highTemperature = crustTemperature;
            highBoundVerified = true;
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
        evaluatedAtCurrentTemperature = false;
    }

    if (!evaluatedAtCurrentTemperature) {
        (void)evaluateResidualAndDerivative(crustTemperature, skinTemperature, emittedEnergy, mantleTemperature,
                                            derivative);
    }
    const double coreHeatExtracted =
        coreConductanceTime * (parameters.coreTemperatureKelvin - lowerMantleAdiabatMultiplier * mantleTemperature);
    // Compute finalCrustEnergy directly from the converged implicit root to prevent catastrophic cancellation between
    // O(1e29 J) radiative/conductive fluxes when a stretched ridge column has very thin crust mass, then close
    // mantleToCrustEnergy algebraically from the exact crust balance so total energy is conserved to machine precision.
    const double finalCrustEnergy =
        crustMass > 0.0 ? crustMass * planetColumns::crustSpecificEnthalpyWithProperties(crustTemperature, phase) : 0.0;
    const double mantleToCrustEnergy = (finalCrustEnergy - initialCrustEnergyJoules) -
                                       parameters.crustRadiogenicEnergyJoules - solarEnergyJoules + emittedEnergy;
    const double finalMantleEnergy =
        initialMantleEnergyJoules + parameters.mantleRadiogenicEnergyJoules + coreHeatExtracted - mantleToCrustEnergy;
    const auto finalCrustState =
        crustMass > 0.0 ? planetColumns::invertCrustSpecificEnthalpyWithProperties(finalCrustEnergy / crustMass, phase)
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

} // namespace detail

// Unconditionally stable implicit Backward-Euler solver with midpoint Picard conductance update across melt lock-up.
// Guarantees exact energy conservation to machine precision and smooth transition through solidification.
[[nodiscard]] inline ImplicitTwoNodeResult solveImplicitTwoNodeThermalStep(
    double initialMantleEnergyJoules, double initialCrustEnergyJoules, double initialLiquidFraction,
    const ImplicitTwoNodeParameters& parameters) noexcept {
    const double startMobility = smoothMeltMobilityFactor(initialLiquidFraction);
    ImplicitTwoNodeResult solved = detail::solveImplicitTwoNodeFixedMobility(
        initialMantleEnergyJoules, initialCrustEnergyJoules, startMobility, parameters);
    const double endMobility = smoothMeltMobilityFactor(solved.liquidFraction);
    if (std::abs(endMobility - startMobility) > 1.0e-3) {
        // Midpoint mobility re-solve eliminates explicit conductance overshoot across rheological lock-up.
        const double midpointMobility = 0.5 * (startMobility + endMobility);
        solved = detail::solveImplicitTwoNodeFixedMobility(initialMantleEnergyJoules, initialCrustEnergyJoules,
                                                           midpointMobility, parameters);
        solved.endMeltMobility = smoothMeltMobilityFactor(solved.liquidFraction);
    } else {
        solved.endMeltMobility = endMobility;
    }
    return solved;
}

} // namespace derivean::simulation::columnThermal
