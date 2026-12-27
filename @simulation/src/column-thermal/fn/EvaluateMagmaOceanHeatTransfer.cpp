#include "column-thermal/fn/ColumnThermalSolver.hpp"

#include "column-thermal/fn/ColumnThermalSolverInternal.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "rheology/fn/MeltMobility.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnThermal {

double smoothMeltMobilityFactor(double liquidFraction) noexcept {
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

double computeLiquidSilicateViscosityPascalSeconds(double temperatureKelvin) noexcept {
    const double clampedTemperature = std::max(temperatureKelvin, minimumLiquidSilicateViscosityTemperatureKelvin);
    return liquidSilicateViscosityPrefactorPascalSeconds *
           std::exp(liquidSilicateViscosityActivationTemperatureKelvin /
                    (clampedTemperature - liquidSilicateViscosityOffsetTemperatureKelvin));
}

double computeTurbulentMagmaConvectivePrefactor(double thermalConductivityWattsPerMeterKelvin,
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

double solveTurbulentMagmaBoundaryTemperatureDropKelvin(double interiorTemperatureKelvin,
                                                        double turbulentConvectivePrefactor, double effectiveEmissivity,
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

namespace detail {

CoupledColumnConductances evaluateCoupledColumnThermalConductances(
    const ImplicitTwoNodeParameters& parameters, double crustMeltMobility, double mantleMeltMobility,
    double referenceCrustTemperatureKelvin, double referenceMantleTemperatureKelvin,
    double crustSpecificHeatCapacityJoulesPerKilogramKelvin, double mantleSpecificHeatCapacityJoulesPerKilogramKelvin,
    double effectiveEmissivity, double totalDownwellingFluxWattsPerSquareMeter) noexcept {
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

    double surfaceConductance = solidSurfaceConductance;
    double mantleCrustConductancePerArea = solidMantleCrustConductance;
    if (crustMeltMobility > minimumTurbulentMagmaConvectionMobility) {
        const double activeCrustMobility = std::clamp((crustMeltMobility - minimumTurbulentMagmaConvectionMobility) /
                                                          (1.0 - minimumTurbulentMagmaConvectionMobility),
                                                      0.0, 1.0);
        const double surfaceTurbulentPrefactor = computeTurbulentMagmaConvectivePrefactor(
            parameters.crustConductivityWattsPerMeterKelvin,
            planetColumns::referenceBasaltDensityKilogramsPerCubicMeter,
            crustSpecificHeatCapacityJoulesPerKilogramKelvin, planetColumns::mantleThermalExpansionCoefficientPerKelvin,
            parameters.surfaceGravityMetersPerSecondSquared, referenceCrustTemperatureKelvin);
        const double surfaceTurbulentDropKelvin = solveTurbulentMagmaBoundaryTemperatureDropKelvin(
            referenceCrustTemperatureKelvin, surfaceTurbulentPrefactor, effectiveEmissivity,
            totalDownwellingFluxWattsPerSquareMeter);
        const double moltenSurfaceConductance = surfaceTurbulentPrefactor * std::cbrt(surfaceTurbulentDropKelvin);
        surfaceConductance =
            solidSurfaceConductance *
            std::pow(std::max(1.0, moltenSurfaceConductance / solidSurfaceConductance), activeCrustMobility);

        const double activeMantleCrustMobility = activeCrustMobility * mantleMeltMobility;
        if (activeMantleCrustMobility > minimumTurbulentMagmaConvectionMobility) {
            const double adjustedMantleCrustMobility =
                std::clamp((activeMantleCrustMobility - minimumTurbulentMagmaConvectionMobility) /
                               (1.0 - minimumTurbulentMagmaConvectionMobility),
                           0.0, 1.0);
            const double mantleTurbulentPrefactor = computeTurbulentMagmaConvectivePrefactor(
                planetColumns::mantleThermalConductivityWattsPerMeterKelvin,
                planetColumns::referenceMantleDensityKilogramsPerCubicMeter,
                mantleSpecificHeatCapacityJoulesPerKilogramKelvin,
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
                         adjustedMantleCrustMobility);
        }
    }

    return CoupledColumnConductances{
        .surfaceConductanceWattsPerSquareMeterKelvin = surfaceConductance,
        .mantleCrustConductanceWattsPerSquareMeterKelvin = mantleCrustConductancePerArea,
    };
}

} // namespace detail
} // namespace derivean::simulation::columnThermal
