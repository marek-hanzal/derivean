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

namespace {

[[nodiscard]] double evaluateTurbulentMagmaConvectivePrefactorFromBase(double basePrefactor,
                                                                       double temperatureKelvin) noexcept {
    constexpr double minusActivationOverThreeKelvin = -liquidSilicateViscosityActivationTemperatureKelvin / 3.0;
    const double clampedTemperature = std::max(temperatureKelvin, minimumLiquidSilicateViscosityTemperatureKelvin);
    return basePrefactor * std::exp(minusActivationOverThreeKelvin /
                                    (clampedTemperature - liquidSilicateViscosityOffsetTemperatureKelvin));
}

// Solves R*(T_int - u^3)^4 - F_down - P_turb*u^4 = 0 directly in u = (T_int - T_skin)^(1/3) >= 0 so every Newton
// iteration is purely algebraic (zero std::cbrt calls inside the loop) and uses the exact analytic upper bound
// u_upper = ((R*T_int^4 - F_down) / P_turb)^(1/4) for 2-4 iteration convergence.
[[nodiscard]] double solveTurbulentMagmaBoundaryCubeRootDrop(double interiorTemperatureKelvin,
                                                             double turbulentConvectivePrefactor,
                                                             double effectiveEmissivity,
                                                             double downwellingFluxWattsPerSquareMeter) noexcept {
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    const double clampedInterior = std::max(interiorTemperatureKelvin, cosmicMicrowaveBackgroundTemperatureKelvin);
    const double radiationFactor = std::max(effectiveEmissivity, 1.0e-6) * stefanBoltzmann;
    const double interiorSquared = clampedInterior * clampedInterior;
    const double excessInteriorRadiativeFlux =
        radiationFactor * (interiorSquared * interiorSquared) - downwellingFluxWattsPerSquareMeter;
    if (!(excessInteriorRadiativeFlux > 0.0) || !(turbulentConvectivePrefactor > 0.0)) {
        return 0.0;
    }

    const double maximumTemperatureDrop = std::max(0.0, clampedInterior - cosmicMicrowaveBackgroundTemperatureKelvin);
    const double analyticUpperCubeRoot =
        std::sqrt(std::sqrt(excessInteriorRadiativeFlux / turbulentConvectivePrefactor));
    double highCubeRoot = analyticUpperCubeRoot;
    if (analyticUpperCubeRoot * analyticUpperCubeRoot * analyticUpperCubeRoot >= maximumTemperatureDrop) {
        highCubeRoot = std::cbrt(maximumTemperatureDrop);
    }
    double lowCubeRoot = 0.0;
    double cubeRootDrop = highCubeRoot;
    for (int iteration = 0; iteration < 32; ++iteration) {
        const double cubeRootSquared = cubeRootDrop * cubeRootDrop;
        const double temperatureDrop = cubeRootSquared * cubeRootDrop;
        const double skinTemperature = clampedInterior - temperatureDrop;
        const double skinSquared = skinTemperature * skinTemperature;
        const double skinThirdPower = skinSquared * skinTemperature;
        const double residual = radiationFactor * (skinThirdPower * skinTemperature) -
                                downwellingFluxWattsPerSquareMeter -
                                turbulentConvectivePrefactor * (cubeRootSquared * cubeRootSquared);
        if (residual > 0.0) {
            lowCubeRoot = cubeRootDrop;
        } else {
            highCubeRoot = cubeRootDrop;
        }
        const double negativeDerivative =
            4.0 * cubeRootSquared *
            (3.0 * radiationFactor * skinThirdPower + turbulentConvectivePrefactor * cubeRootDrop);
        const double step = residual / std::max(negativeDerivative, 1.0e-30);
        const double scale = std::max(1.0, cubeRootDrop);
        if (std::abs(step) <= 1.0e-13 * scale || (highCubeRoot - lowCubeRoot) <= 1.0e-13 * scale) {
            break;
        }
        double candidate = cubeRootDrop + step;
        if (!(candidate > lowCubeRoot && candidate < highCubeRoot)) {
            candidate = 0.5 * (lowCubeRoot + highCubeRoot);
        }
        cubeRootDrop = candidate;
    }
    return cubeRootDrop;
}

[[nodiscard]] double blendSolidAndMoltenConductanceLogarithmically(double solidConductance, double moltenConductance,
                                                                   double activeMobility) noexcept {
    if (!(moltenConductance > solidConductance) || !(activeMobility > 0.0)) {
        return solidConductance;
    }
    if (activeMobility >= 1.0) {
        return moltenConductance;
    }
    return solidConductance * std::exp(activeMobility * std::log(moltenConductance / solidConductance));
}

} // namespace

double computeTurbulentMagmaConvectivePrefactor(double thermalConductivityWattsPerMeterKelvin,
                                                double densityKilogramsPerCubicMeter,
                                                double specificHeatCapacityJoulesPerKilogramKelvin,
                                                double thermalExpansionCoefficientPerKelvin,
                                                double surfaceGravityMetersPerSecondSquared,
                                                double temperatureKelvin) noexcept {
    const double basePrefactor = detail::computeTurbulentMagmaConvectiveBasePrefactor(
        thermalConductivityWattsPerMeterKelvin, densityKilogramsPerCubicMeter,
        specificHeatCapacityJoulesPerKilogramKelvin, thermalExpansionCoefficientPerKelvin,
        surfaceGravityMetersPerSecondSquared);
    return evaluateTurbulentMagmaConvectivePrefactorFromBase(basePrefactor, temperatureKelvin);
}

double solveTurbulentMagmaBoundaryTemperatureDropKelvin(double interiorTemperatureKelvin,
                                                        double turbulentConvectivePrefactor, double effectiveEmissivity,
                                                        double downwellingFluxWattsPerSquareMeter) noexcept {
    const double cubeRootDrop =
        solveTurbulentMagmaBoundaryCubeRootDrop(interiorTemperatureKelvin, turbulentConvectivePrefactor,
                                                effectiveEmissivity, downwellingFluxWattsPerSquareMeter);
    return std::max(minimumTurbulentBoundaryTemperatureDropKelvin, cubeRootDrop * cubeRootDrop * cubeRootDrop);
}

namespace detail {

CoupledColumnConductances evaluateCoupledColumnThermalConductancesPrepared(
    const ImplicitTwoNodeParameters& parameters, PreparedImplicitTwoNodeContext& contextInOut, double crustMeltMobility,
    double mantleMeltMobility, double referenceCrustTemperatureKelvin, double referenceMantleTemperatureKelvin,
    double totalDownwellingFluxWattsPerSquareMeter) noexcept {
    double surfaceConductance = contextInOut.solidSurfaceConductanceWattsPerSquareMeterKelvin;
    double mantleCrustConductancePerArea = contextInOut.solidMantleCrustConductanceWattsPerSquareMeterKelvin;
    if (crustMeltMobility > minimumTurbulentMagmaConvectionMobility) {
        ensureTurbulentConvectiveBasePrefactors(parameters, contextInOut);
        const double activeCrustMobility = std::clamp((crustMeltMobility - minimumTurbulentMagmaConvectionMobility) /
                                                          (1.0 - minimumTurbulentMagmaConvectionMobility),
                                                      0.0, 1.0);
        const double surfaceTurbulentPrefactor = evaluateTurbulentMagmaConvectivePrefactorFromBase(
            contextInOut.crustTurbulentConvectiveBasePrefactor, referenceCrustTemperatureKelvin);
        const double rawSurfaceCubeRootDrop = solveTurbulentMagmaBoundaryCubeRootDrop(
            referenceCrustTemperatureKelvin, surfaceTurbulentPrefactor, contextInOut.effectiveEmissivity,
            totalDownwellingFluxWattsPerSquareMeter);
        const double rawSurfaceDropKelvin = rawSurfaceCubeRootDrop * rawSurfaceCubeRootDrop * rawSurfaceCubeRootDrop;
        const bool clampedToMinimumDrop = rawSurfaceDropKelvin < minimumTurbulentBoundaryTemperatureDropKelvin;
        const double surfaceTurbulentDropKelvin =
            clampedToMinimumDrop ? minimumTurbulentBoundaryTemperatureDropKelvin : rawSurfaceDropKelvin;
        static const double minimumBoundaryCubeRootDrop = std::cbrt(minimumTurbulentBoundaryTemperatureDropKelvin);
        const double surfaceCubeRootDrop = clampedToMinimumDrop ? minimumBoundaryCubeRootDrop : rawSurfaceCubeRootDrop;
        const double moltenSurfaceConductance = surfaceTurbulentPrefactor * surfaceCubeRootDrop;
        surfaceConductance =
            blendSolidAndMoltenConductanceLogarithmically(contextInOut.solidSurfaceConductanceWattsPerSquareMeterKelvin,
                                                          moltenSurfaceConductance, activeCrustMobility);

        const double activeMantleCrustMobility = activeCrustMobility * mantleMeltMobility;
        if (activeMantleCrustMobility > minimumTurbulentMagmaConvectionMobility) {
            const double adjustedMantleCrustMobility =
                std::clamp((activeMantleCrustMobility - minimumTurbulentMagmaConvectionMobility) /
                               (1.0 - minimumTurbulentMagmaConvectionMobility),
                           0.0, 1.0);
            const double mantleTurbulentPrefactor = evaluateTurbulentMagmaConvectivePrefactorFromBase(
                contextInOut.mantleTurbulentConvectiveBasePrefactor, referenceMantleTemperatureKelvin);
            const double temperatureDifferenceKelvin =
                std::abs(referenceMantleTemperatureKelvin - referenceCrustTemperatureKelvin);
            double mantleCrustCubeRootDrop = surfaceCubeRootDrop;
            if (temperatureDifferenceKelvin > surfaceTurbulentDropKelvin ||
                minimumMantleCrustTurbulentTemperatureDropKelvin > surfaceTurbulentDropKelvin) {
                const double mantleCrustTemperatureDropKelvin =
                    std::max(minimumMantleCrustTurbulentTemperatureDropKelvin, temperatureDifferenceKelvin);
                mantleCrustCubeRootDrop = std::cbrt(mantleCrustTemperatureDropKelvin);
            }
            const double moltenMantleCrustConductance = mantleTurbulentPrefactor * mantleCrustCubeRootDrop;
            mantleCrustConductancePerArea = blendSolidAndMoltenConductanceLogarithmically(
                contextInOut.solidMantleCrustConductanceWattsPerSquareMeterKelvin, moltenMantleCrustConductance,
                adjustedMantleCrustMobility);
        }
    }

    return CoupledColumnConductances{
        .surfaceConductanceWattsPerSquareMeterKelvin = surfaceConductance,
        .mantleCrustConductanceWattsPerSquareMeterKelvin = mantleCrustConductancePerArea,
    };
}

CoupledColumnConductances evaluateCoupledColumnThermalConductances(
    const ImplicitTwoNodeParameters& parameters, double crustMeltMobility, double mantleMeltMobility,
    double referenceCrustTemperatureKelvin, double referenceMantleTemperatureKelvin,
    double crustSpecificHeatCapacityJoulesPerKilogramKelvin, double mantleSpecificHeatCapacityJoulesPerKilogramKelvin,
    double effectiveEmissivity, double totalDownwellingFluxWattsPerSquareMeter) noexcept {
    PreparedImplicitTwoNodeContext context = prepareImplicitTwoNodeContext(parameters, false);
    context.effectiveEmissivity = effectiveEmissivity;
    if (crustMeltMobility > minimumTurbulentMagmaConvectionMobility) {
        context.crustTurbulentConvectiveBasePrefactor = computeTurbulentMagmaConvectiveBasePrefactor(
            parameters.crustConductivityWattsPerMeterKelvin,
            planetColumns::referenceBasaltDensityKilogramsPerCubicMeter,
            crustSpecificHeatCapacityJoulesPerKilogramKelvin, planetColumns::mantleThermalExpansionCoefficientPerKelvin,
            parameters.surfaceGravityMetersPerSecondSquared);
        context.mantleTurbulentConvectiveBasePrefactor = computeTurbulentMagmaConvectiveBasePrefactor(
            planetColumns::mantleThermalConductivityWattsPerMeterKelvin,
            planetColumns::referenceMantleDensityKilogramsPerCubicMeter,
            mantleSpecificHeatCapacityJoulesPerKilogramKelvin,
            planetColumns::mantleThermalExpansionCoefficientPerKelvin, parameters.surfaceGravityMetersPerSecondSquared);
        context.hasTurbulentPrefactors = true;
    }
    return evaluateCoupledColumnThermalConductancesPrepared(
        parameters, context, crustMeltMobility, mantleMeltMobility, referenceCrustTemperatureKelvin,
        referenceMantleTemperatureKelvin, totalDownwellingFluxWattsPerSquareMeter);
}

} // namespace detail
} // namespace derivean::simulation::columnThermal
