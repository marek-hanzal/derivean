// Cohesive 1D implicit two-node radiative-conductive-latent column thermal solver (551 lines): solves exact coupled
// Stefan-Boltzmann surface radiation, Solomatov/Lebrun turbulent magma-ocean boundary layers, mantle & crust fusion
// latent heat, crust-mantle conduction, CMB adiabatic exchange, and smooth lithosphere growth.
#pragma once

#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::columnThermal {

// Cosmic microwave background radiation temperature re-exported from canonical material constants.
inline constexpr double cosmicMicrowaveBackgroundTemperatureKelvin =
    material::cosmicMicrowaveBackgroundTemperatureKelvin;

// Solomatov (2000) / Lebrun et al. (2013) Eq. 8 turbulent soft-convection Nusselt prefactor (Nu = 0.089 * Ra^(1/3))
// and Karki & Stixrude (2010) / Lebrun et al. (2013) Eq. 12 Vogel-Fulcher-Tammann liquid silicate melt viscosity.
inline constexpr double turbulentMagmaConvectionNusseltPrefactor = 0.089;
inline constexpr double liquidSilicateViscosityPrefactorPascalSeconds = 0.00024;
inline constexpr double liquidSilicateViscosityActivationTemperatureKelvin = 4600.0;
inline constexpr double liquidSilicateViscosityOffsetTemperatureKelvin = 1000.0;
inline constexpr double minimumLiquidSilicateViscosityTemperatureKelvin = 1450.0;
inline constexpr double minimumTurbulentBoundaryTemperatureDropKelvin = 1.0;
inline constexpr double minimumMantleCrustTurbulentTemperatureDropKelvin = 10.0;

// Rheological lock-up transition width for smooth erf mobility (Costa et al. 2009; docs/credits.md).
inline constexpr double meltMobilityTransitionWidth = rheology::defaultRheologicalTransitionWidth;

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
inline constexpr double moltenLithosphereErosionTimescaleSeconds =
    planetColumns::moltenLithosphereErosionTimescaleSeconds;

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
    double endMantleLiquidFraction = 0.0;
};

// C-infinity smooth rheological solid-to-liquid mobility transition centered at Costa et al. (2009) percolation
// threshold (phi_c = 0.40, width 0.08; routed to canonical rheology::smoothMeltMobilityFactor).
[[nodiscard]] inline double smoothMeltMobilityFactor(double liquidFraction) noexcept {
    if (liquidFraction == 0.0) {
        static const double mobilityAtZero = rheology::smoothMeltMobilityFactor(
            0.0, planetColumns::crustMeltPercolationThreshold, meltMobilityTransitionWidth);
        return mobilityAtZero;
    }
    if (liquidFraction == 1.0) {
        static const double mobilityAtOne = rheology::smoothMeltMobilityFactor(
            1.0, planetColumns::crustMeltPercolationThreshold, meltMobilityTransitionWidth);
        return mobilityAtOne;
    }
    return rheology::smoothMeltMobilityFactor(liquidFraction, planetColumns::crustMeltPercolationThreshold,
                                              meltMobilityTransitionWidth);
}

// Karki & Stixrude (2010) / Lebrun et al. (2013) Eq. 12 liquid silicate melt viscosity [Pa*s] (~0.0011 Pa*s at 4000 K,
// ~0.0064 Pa*s at 2400 K, ~0.024 Pa*s at 2000 K, ~0.51 Pa*s at 1600 K).
[[nodiscard]] inline double computeLiquidSilicateViscosityPascalSeconds(double temperatureKelvin) noexcept {
    const double clampedTemperature = std::max(temperatureKelvin, minimumLiquidSilicateViscosityTemperatureKelvin);
    return liquidSilicateViscosityPrefactorPascalSeconds *
           std::exp(liquidSilicateViscosityActivationTemperatureKelvin /
                    (clampedTemperature - liquidSilicateViscosityOffsetTemperatureKelvin));
}

// Solomatov (2000) / Lebrun et al. (2013) Eq. 8 turbulent high-Rayleigh convective prefactor C_turb [W/(m^2*K^(4/3))]
// such that convective heat flux q_conv = C_turb * (Delta T)^(4/3) and conductance h_turb = C_turb * (Delta T)^(1/3).
[[nodiscard]] inline double computeTurbulentMagmaConvectivePrefactor(double thermalConductivityWattsPerMeterKelvin,
                                                                     double densityKilogramsPerCubicMeter,
                                                                     double specificHeatCapacityJoulesPerKilogramKelvin,
                                                                     double thermalExpansionCoefficientPerKelvin,
                                                                     double surfaceGravityMetersPerSecondSquared,
                                                                     double temperatureKelvin) noexcept {
    const double conductivity = std::max(thermalConductivityWattsPerMeterKelvin, 0.1);
    const double density = std::max(densityKilogramsPerCubicMeter, 100.0);
    const double specificHeat = std::max(specificHeatCapacityJoulesPerKilogramKelvin, 100.0);
    const double gravity = std::max(surfaceGravityMetersPerSecondSquared, 0.05);
    const double thermalDiffusivity = conductivity / (density * specificHeat);
    const double viscosity = computeLiquidSilicateViscosityPascalSeconds(temperatureKelvin);
    const double rayleighFactorPerKelvin =
        (density * gravity * std::max(thermalExpansionCoefficientPerKelvin, 1.0e-6)) /
        std::max(thermalDiffusivity * viscosity, 1.0e-30);
    return turbulentMagmaConvectionNusseltPrefactor * conductivity * std::cbrt(rayleighFactorPerKelvin);
}

// Self-consistent turbulent magma-ocean boundary-layer temperature drop Delta T = T_interior - T_skin [K] balancing
// outgoing radiation against Solomatov (2000) turbulent convection: eps_eff * sigma * T_skin^4 - q_down = C_turb *
// (T_interior - T_skin)^(4/3).
[[nodiscard]] inline double solveTurbulentMagmaBoundaryTemperatureDropKelvin(
    double interiorTemperatureKelvin, double turbulentConvectivePrefactor, double effectiveEmissivity,
    double downwellingFluxWattsPerSquareMeter) noexcept {
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    const double clampedInterior = std::max(interiorTemperatureKelvin, cosmicMicrowaveBackgroundTemperatureKelvin);
    const double radiationFactor = std::max(effectiveEmissivity, 1.0e-6) * stefanBoltzmann;
    const double interiorFourthPower = clampedInterior * clampedInterior * clampedInterior * clampedInterior;
    if (radiationFactor * interiorFourthPower <= downwellingFluxWattsPerSquareMeter ||
        !(turbulentConvectivePrefactor > 0.0)) {
        return minimumTurbulentBoundaryTemperatureDropKelvin;
    }

    double lowSkinTemperature = cosmicMicrowaveBackgroundTemperatureKelvin;
    double highSkinTemperature = clampedInterior;
    double skinTemperature = 0.85 * clampedInterior;
    for (int iteration = 0; iteration < 32; ++iteration) {
        const double temperatureDrop = std::max(clampedInterior - skinTemperature, 1.0e-12);
        const double cubeRootDrop = std::cbrt(temperatureDrop);
        const double convectiveFlux = turbulentConvectivePrefactor * temperatureDrop * cubeRootDrop;
        const double skinThirdPower = skinTemperature * skinTemperature * skinTemperature;
        const double radiativeNetFlux =
            radiationFactor * skinThirdPower * skinTemperature - downwellingFluxWattsPerSquareMeter;
        const double residual = radiativeNetFlux - convectiveFlux;
        if (residual > 0.0) {
            highSkinTemperature = skinTemperature;
        } else {
            lowSkinTemperature = skinTemperature;
        }
        const double derivative =
            4.0 * radiationFactor * skinThirdPower + (4.0 / 3.0) * turbulentConvectivePrefactor * cubeRootDrop;
        const double step = residual / std::max(derivative, 1.0e-30);
        if (std::abs(step) <= 1.0e-13 * std::max(1.0, clampedInterior) ||
            (highSkinTemperature - lowSkinTemperature) <= 1.0e-13 * std::max(1.0, clampedInterior)) {
            break;
        }
        double candidate = skinTemperature - step;
        if (!(candidate > lowSkinTemperature && candidate < highSkinTemperature)) {
            candidate = 0.5 * (lowSkinTemperature + highSkinTemperature);
        }
        skinTemperature = candidate;
    }
    return std::max(minimumTurbulentBoundaryTemperatureDropKelvin, clampedInterior - skinTemperature);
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
    double initialMantleEnergyJoules, double initialCrustEnergyJoules, double crustMeltMobility,
    double mantleMeltMobility, double referenceCrustTemperatureKelvin, double referenceMantleTemperatureKelvin,
    const ImplicitTwoNodeParameters& parameters) noexcept {
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    const double area = parameters.areaSquareMeters;
    const double duration = parameters.durationSeconds;
    const double mantleMass = parameters.mantleMassKilograms;
    const auto& mantlePhase = planetColumns::upperMantlePhaseProperties();
    const double mantleSolidCapacity = mantleMass * mantlePhase.specificHeatJoulesPerKilogramKelvin;
    const double mantleLatentSpan =
        std::max(mantlePhase.liquidusTemperatureKelvin - mantlePhase.solidusTemperatureKelvin, 1.0);
    const double mantleMeltingCapacity = mantleMass * (mantlePhase.specificHeatJoulesPerKilogramKelvin +
                                                       mantlePhase.latentHeatJoulesPerKilogram / mantleLatentSpan);

    const double crustMass = parameters.crustMassKilograms;
    const auto phase =
        planetColumns::computeCrustPhaseProperties(parameters.felsicMassFraction, parameters.ironMassFraction);
    const double latentSpan = std::max(phase.liquidusTemperatureKelvin - phase.solidusTemperatureKelvin, 1.0);
    const double meltingSpecificHeat =
        phase.specificHeatJoulesPerKilogramKelvin + phase.latentHeatJoulesPerKilogram / latentSpan;

    constexpr double cosmicBackgroundFourthPower =
        cosmicMicrowaveBackgroundTemperatureKelvin * cosmicMicrowaveBackgroundTemperatureKelvin *
        cosmicMicrowaveBackgroundTemperatureKelvin * cosmicMicrowaveBackgroundTemperatureKelvin;
    const double effectiveEmissivity =
        parameters.effectiveRadiativeEmissivity > 0.0 ? parameters.effectiveRadiativeEmissivity : parameters.emissivity;
    const double spaceFlux = effectiveEmissivity * stefanBoltzmann * cosmicBackgroundFourthPower;
    const double totalDownwellingFlux = parameters.absorbedSolarFluxWattsPerSquareMeter + spaceFlux;
    const double solarEnergyJoules = parameters.absorbedSolarFluxWattsPerSquareMeter * area * duration;

    // Exact two-layer series thermal resistance (upper half-crust k_c, lower half-crust k_c + mantle lid k_m),
    // smoothly log-blended toward Solomatov (2000) / Lebrun et al. (2013) turbulent high-Rayleigh magma-ocean
    // convective boundary-layer conductance when molten.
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

    const double effectiveMantleCrustMobility = crustMeltMobility * mantleMeltMobility;
    double surfaceConductance = solidSurfaceConductance;
    double mantleCrustConductancePerArea = solidMantleCrustConductance;
    if (crustMeltMobility > 1.0e-12) {
        const double surfaceTurbulentPrefactor = computeTurbulentMagmaConvectivePrefactor(
            parameters.crustConductivityWattsPerMeterKelvin,
            planetColumns::referenceBasaltDensityKilogramsPerCubicMeter, phase.specificHeatJoulesPerKilogramKelvin,
            planetColumns::mantleThermalExpansionCoefficientPerKelvin, parameters.surfaceGravityMetersPerSecondSquared,
            referenceCrustTemperatureKelvin);
        const double surfaceTurbulentDropKelvin = solveTurbulentMagmaBoundaryTemperatureDropKelvin(
            referenceCrustTemperatureKelvin, surfaceTurbulentPrefactor, effectiveEmissivity, totalDownwellingFlux);
        const double moltenSurfaceConductance = surfaceTurbulentPrefactor * std::cbrt(surfaceTurbulentDropKelvin);
        surfaceConductance =
            solidSurfaceConductance *
            std::pow(std::max(1.0, moltenSurfaceConductance / solidSurfaceConductance), crustMeltMobility);

        if (effectiveMantleCrustMobility > 1.0e-12) {
            const double mantleTurbulentPrefactor = computeTurbulentMagmaConvectivePrefactor(
                planetColumns::mantleThermalConductivityWattsPerMeterKelvin,
                planetColumns::referenceMantleDensityKilogramsPerCubicMeter,
                mantlePhase.specificHeatJoulesPerKilogramKelvin,
                planetColumns::mantleThermalExpansionCoefficientPerKelvin,
                parameters.surfaceGravityMetersPerSecondSquared, referenceMantleTemperatureKelvin);
            const double mantleCrustTemperatureDropKelvin =
                std::max({minimumMantleCrustTurbulentTemperatureDropKelvin,
                          std::abs(referenceMantleTemperatureKelvin - referenceCrustTemperatureKelvin),
                          surfaceTurbulentDropKelvin});
            const double moltenMantleCrustConductance =
                mantleTurbulentPrefactor * std::cbrt(mantleCrustTemperatureDropKelvin);
            mantleCrustConductancePerArea =
                solidMantleCrustConductance *
                std::pow(std::max(1.0, moltenMantleCrustConductance / solidMantleCrustConductance),
                         effectiveMantleCrustMobility);
        }
    }

    // Planet-scaled lower-mantle adiabat multiplier: T_lower_mantle = exp(adiabatExponent) * T_m.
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

    // Exact closed-form 3-segment piecewise-linear elimination of T_m(T_c) from Backward-Euler mantle energy balance
    // including 3 GPa peridotite fusion latent heat:
    //   E_m(T_m) + (G_cmb * dt * adiabatMultiplier + G_mc * dt) * T_m = E_m0 + Q_rad,m + G_cmb * dt * T_core + G_mc *
    //   dt
    //   * T_c.
    const double mantleLinearCoupling = coreConductanceTime * lowerMantleAdiabatMultiplier + mantleCrustConductanceTime;
    const double mantleSolidDenominator = std::max(mantleSolidCapacity + mantleLinearCoupling, 1.0);
    const double mantleMeltingDenominator = std::max(mantleMeltingCapacity + mantleLinearCoupling, 1.0);
    const double mantleLatentEnergyTotal = mantleMass * mantlePhase.latentHeatJoulesPerKilogram;
    const double mantleSolidusRightHandThreshold = mantleSolidDenominator * mantlePhase.solidusTemperatureKelvin;
    const double mantleLiquidusRightHandThreshold =
        mantleSolidDenominator * mantlePhase.liquidusTemperatureKelvin + mantleLatentEnergyTotal;
    const double mantleRightHandBase = initialMantleEnergyJoules + parameters.mantleRadiogenicEnergyJoules +
                                       coreConductanceTime * parameters.coreTemperatureKelvin;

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

        const double mantleRightHandSide = mantleRightHandBase + mantleCrustConductanceTime * trialCrustTemperature;
        double mantleTemperatureSlope = 0.0;
        if (mantleRightHandSide <= mantleSolidusRightHandThreshold) {
            outMantleTemperature = mantleRightHandSide / mantleSolidDenominator;
            mantleTemperatureSlope = mantleCrustConductanceTime / mantleSolidDenominator;
        } else if (mantleRightHandSide >= mantleLiquidusRightHandThreshold) {
            outMantleTemperature = (mantleRightHandSide - mantleLatentEnergyTotal) / mantleSolidDenominator;
            mantleTemperatureSlope = mantleCrustConductanceTime / mantleSolidDenominator;
        } else {
            outMantleTemperature = mantlePhase.solidusTemperatureKelvin +
                                   (mantleRightHandSide - mantleSolidusRightHandThreshold) / mantleMeltingDenominator;
            mantleTemperatureSlope = mantleCrustConductanceTime / mantleMeltingDenominator;
        }
        const double mantleToCrustEnergy = mantleCrustConductanceTime * (outMantleTemperature - trialCrustTemperature);
        const double mantleToCrustDerivative = -mantleCrustConductanceTime * (1.0 - mantleTemperatureSlope);

        outDerivative = crustCapacityAtTemperature + emittedDerivative - mantleToCrustDerivative;
        return (trialCrustEnergy - initialCrustEnergyJoules) - parameters.crustRadiogenicEnergyJoules -
               solarEnergyJoules + outEmittedEnergy - mantleToCrustEnergy;
    };

    const double initialMantleTemperature =
        mantleMass > 0.0
            ? planetColumns::invertMantleSpecificEnthalpy(initialMantleEnergyJoules / mantleMass).temperatureKelvin
            : referenceMantleTemperatureKelvin;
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
    for (int iteration = 0; iteration < 48; ++iteration) {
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
        if (std::abs(residual) <= 1.0e-15 * energyScale ||
            (highTemperature - lowTemperature) <= 1.0e-14 * std::max(1.0, crustTemperature)) {
            break;
        }
        double candidate = crustTemperature;
        if (derivative > 0.0) {
            const double step = residual / derivative;
            if (std::abs(step) <= 1.0e-14 * std::max(1.0, crustTemperature)) {
                break;
            }
            candidate = crustTemperature - step;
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
    const auto finalMantleState = mantleMass > 0.0
                                      ? planetColumns::invertMantleSpecificEnthalpy(finalMantleEnergy / mantleMass)
                                      : planetColumns::MantleThermalState{mantleTemperature, 0.0};

    return ImplicitTwoNodeResult{
        .mantleEnergyJoules = finalMantleEnergy,
        .mantleTemperatureKelvin = finalMantleState.temperatureKelvin,
        .crustEnergyJoules = finalCrustEnergy,
        .crustTemperatureKelvin = finalCrustState.temperatureKelvin,
        .liquidFraction = finalCrustState.liquidFraction,
        .skinTemperatureKelvin = skinTemperature,
        .radiatedEnergyJoules = emittedEnergy,
        .solarEnergyJoules = solarEnergyJoules,
        .coreHeatExtractedJoules = coreHeatExtracted,
        .mantleToCrustEnergyJoules = mantleToCrustEnergy,
        .endMantleLiquidFraction = finalMantleState.liquidFraction,
    };
}

} // namespace detail

// Unconditionally stable implicit Backward-Euler solver with midpoint Picard conductance update across both crust and
// upper-mantle melt lock-up and turbulent boundary-layer temperature evolution. Guarantees exact energy conservation to
// machine precision and smooth transition through solidification.
[[nodiscard]] inline ImplicitTwoNodeResult solveImplicitTwoNodeThermalStep(
    double initialMantleEnergyJoules, double initialCrustEnergyJoules, double initialLiquidFraction,
    const ImplicitTwoNodeParameters& parameters) noexcept {
    const auto startMantleState =
        parameters.mantleMassKilograms > 0.0
            ? planetColumns::invertMantleSpecificEnthalpy(initialMantleEnergyJoules / parameters.mantleMassKilograms)
            : planetColumns::MantleThermalState{referenceConvectingMantleTemperatureKelvin, 0.0};
    const auto phase =
        planetColumns::computeCrustPhaseProperties(parameters.felsicMassFraction, parameters.ironMassFraction);
    const double startCrustTemperature = parameters.crustMassKilograms > 0.0
                                             ? planetColumns::invertCrustSpecificEnthalpyWithProperties(
                                                   initialCrustEnergyJoules / parameters.crustMassKilograms, phase)
                                                   .temperatureKelvin
                                             : startMantleState.temperatureKelvin;
    const double startCrustMobility = smoothMeltMobilityFactor(initialLiquidFraction);
    const double startMantleMobility = smoothMeltMobilityFactor(startMantleState.liquidFraction);

    ImplicitTwoNodeResult solved = detail::solveImplicitTwoNodeFixedMobility(
        initialMantleEnergyJoules, initialCrustEnergyJoules, startCrustMobility, startMantleMobility,
        startCrustTemperature, startMantleState.temperatureKelvin, parameters);
    const double endCrustMobility = smoothMeltMobilityFactor(solved.liquidFraction);
    const double endMantleMobility = smoothMeltMobilityFactor(solved.endMantleLiquidFraction);
    if (std::max(startCrustMobility, endCrustMobility) > 1.0e-12 ||
        std::abs(endCrustMobility - startCrustMobility) > 1.0e-12 ||
        std::abs(endMantleMobility - startMantleMobility) > 1.0e-12) {
        // Midpoint Picard re-solve eliminates explicit conductance overshoot across crust & mantle rheological lock-up
        // and turbulent viscosity/Rayleigh shifts.
        const double midpointCrustMobility = 0.5 * (startCrustMobility + endCrustMobility);
        const double midpointMantleMobility = 0.5 * (startMantleMobility + endMantleMobility);
        const double midpointCrustTemperature = 0.5 * (startCrustTemperature + solved.crustTemperatureKelvin);
        const double midpointMantleTemperature =
            0.5 * (startMantleState.temperatureKelvin + solved.mantleTemperatureKelvin);
        solved = detail::solveImplicitTwoNodeFixedMobility(
            initialMantleEnergyJoules, initialCrustEnergyJoules, midpointCrustMobility, midpointMantleMobility,
            midpointCrustTemperature, midpointMantleTemperature, parameters);
        solved.endMeltMobility = smoothMeltMobilityFactor(solved.liquidFraction);
    } else {
        solved.endMeltMobility = endCrustMobility;
    }
    return solved;
}

} // namespace derivean::simulation::columnThermal
