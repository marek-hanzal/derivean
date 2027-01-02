#include "column-thermal/fn/ColumnThermalSolver.hpp"

#include "column-thermal/fn/ColumnThermalSolverInternal.hpp"
#include "column-thermal/fn/FastErrorFunction.hpp"
#include "column-thermal/fn/TurbulentMeltBoundaryChebyshevTable.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/fn/ChebyshevElementaryFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::columnThermal {

double smoothMeltMobilityFactor(double liquidFraction) noexcept {
    return detail::evaluateFastColumnSmoothMeltMobility(liquidFraction);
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
    return basePrefactor *
           detail::evaluateFastNegativeExponential(
               minusActivationOverThreeKelvin / (clampedTemperature - liquidSilicateViscosityOffsetTemperatureKelvin));
}

[[nodiscard]] double blendSolidAndMoltenConductanceLogarithmically(double solidConductance, double moltenConductance,
                                                                   double activeMobility) noexcept {
    if (!(moltenConductance > solidConductance) || !(activeMobility > 0.0)) {
        return solidConductance;
    }
    if (activeMobility >= 1.0) {
        return moltenConductance;
    }
    return solidConductance * thermodynamics::evaluateChebyshevExponential(
                                  activeMobility * thermodynamics::evaluateChebyshevNaturalLogarithm(moltenConductance /
                                                                                                     solidConductance));
}

} // namespace

namespace detail {

// Solves R*(T_int - u^3)^4 - F_down - P_turb*u^4 = 0 directly in u = (T_int - T_skin)^(1/3) >= 0 using a 1,024-byte
// zero-cbrt consteval 2D bicubic Chebyshev seed + safeguarded FMA Newton (converges in 1-2 steps, max 32 fallback).
double solveTurbulentMeltBoundaryCubeRootDrop(double interiorTemperatureKelvin, double turbulentConvectivePrefactor,
                                              double effectiveEmissivity,
                                              double downwellingFluxWattsPerSquareMeter) noexcept {
    if (!std::isfinite(interiorTemperatureKelvin) || !std::isfinite(turbulentConvectivePrefactor) ||
        !std::isfinite(effectiveEmissivity) || !std::isfinite(downwellingFluxWattsPerSquareMeter) ||
        !(turbulentConvectivePrefactor > 0.0)) {
        return 0.0;
    }
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    const double clampedInterior = std::max(interiorTemperatureKelvin, cosmicMicrowaveBackgroundTemperatureKelvin);
    const double maximumTemperatureDrop = std::max(0.0, clampedInterior - cosmicMicrowaveBackgroundTemperatureKelvin);
    const double radiationFactor = std::max(effectiveEmissivity, 1.0e-6) * stefanBoltzmann;
    const double interiorSquared = clampedInterior * clampedInterior;
    const double interiorRadiativeFlux = radiationFactor * (interiorSquared * interiorSquared);
    const double excessInteriorRadiativeFlux = interiorRadiativeFlux - downwellingFluxWattsPerSquareMeter;
    if (!std::isfinite(interiorRadiativeFlux) || !std::isfinite(excessInteriorRadiativeFlux)) {
        return (clampedInterior > cosmicMicrowaveBackgroundTemperatureKelvin) ? std::cbrt(maximumTemperatureDrop) : 0.0;
    }
    if (!(excessInteriorRadiativeFlux > 0.0)) {
        return 0.0;
    }

    const double fluxOverPrefactor = excessInteriorRadiativeFlux / turbulentConvectivePrefactor;
    const double analyticUpperCubeRoot = std::isfinite(fluxOverPrefactor) ? std::sqrt(std::sqrt(fluxOverPrefactor))
                                                                          : std::numeric_limits<double>::infinity();
    const double analyticUpperCube = std::isfinite(analyticUpperCubeRoot)
                                         ? (analyticUpperCubeRoot * analyticUpperCubeRoot * analyticUpperCubeRoot)
                                         : std::numeric_limits<double>::infinity();
    double highCubeRoot = analyticUpperCubeRoot;
    if (!std::isfinite(analyticUpperCube) || analyticUpperCube >= maximumTemperatureDrop) {
        highCubeRoot = std::cbrt(maximumTemperatureDrop);
    }
    double lowCubeRoot = 0.0;
    double cubeRootDrop = highCubeRoot;
    if (downwellingFluxWattsPerSquareMeter >= 0.0 && downwellingFluxWattsPerSquareMeter < interiorRadiativeFlux &&
        std::isfinite(analyticUpperCube)) {
        const double fluxFraction = downwellingFluxWattsPerSquareMeter / interiorRadiativeFlux;
        const double lambdaDenominator = clampedInterior + analyticUpperCube;
        const double compactLambda = (std::isfinite(lambdaDenominator) && lambdaDenominator > 0.0)
                                         ? (analyticUpperCube / lambdaDenominator)
                                         : 1.0;
        const double seedScale = (analyticUpperCube < clampedInterior) ? analyticUpperCubeRoot : highCubeRoot;
        const double seededCubeRoot =
            seedScale * thermodynamics::evaluateTiledBicubicChebyshevTensor(turbulentMeltBoundaryMultiplierTensor,
                                                                            fluxFraction, compactLambda);
        if (std::isfinite(seededCubeRoot) && seededCubeRoot > lowCubeRoot && seededCubeRoot < highCubeRoot) {
            cubeRootDrop = seededCubeRoot;
        }
    }
    for (int iteration = 0; iteration < 32; ++iteration) {
        const double cubeRootSquared = cubeRootDrop * cubeRootDrop;
        const double temperatureDrop = cubeRootSquared * cubeRootDrop;
        const double skinTemperature = clampedInterior - temperatureDrop;
        const double skinSquared = skinTemperature * skinTemperature;
        const double skinThirdPower = skinSquared * skinTemperature;
        const double residual = std::fma(radiationFactor * skinThirdPower, skinTemperature,
                                         std::fma(-turbulentConvectivePrefactor * cubeRootSquared, cubeRootSquared,
                                                  -downwellingFluxWattsPerSquareMeter));
        if (residual > 0.0) {
            lowCubeRoot = cubeRootDrop;
        } else {
            highCubeRoot = cubeRootDrop;
        }
        const double negativeDerivative =
            4.0 * cubeRootSquared *
            std::fma(3.0 * radiationFactor, skinThirdPower, turbulentConvectivePrefactor * cubeRootDrop);
        const double step = (std::isfinite(residual) && std::isfinite(negativeDerivative))
                                ? (residual / std::max(negativeDerivative, 1.0e-30))
                                : std::numeric_limits<double>::quiet_NaN();
        const double scale = std::max(1.0, cubeRootDrop);
        double candidate = cubeRootDrop + step;
        const bool candidateInsideBracket =
            std::isfinite(candidate) && candidate > lowCubeRoot && candidate < highCubeRoot;
        if ((std::isfinite(step) && std::abs(step) <= 1.0e-11 * scale) ||
            (highCubeRoot - lowCubeRoot) <= 1.0e-11 * scale) {
            return candidateInsideBracket ? candidate : cubeRootDrop;
        }
        if (candidateInsideBracket && std::abs(step) <= 1.0e-7 * cubeRootDrop &&
            skinTemperature > 0.1 * clampedInterior) {
            return candidate;
        }
        if (!candidateInsideBracket) {
            candidate = 0.5 * (lowCubeRoot + highCubeRoot);
        }
        cubeRootDrop = candidate;
    }
    return cubeRootDrop;
}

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
        const double rawSurfaceCubeRootDrop = solveTurbulentMeltBoundaryCubeRootDrop(
            referenceCrustTemperatureKelvin, surfaceTurbulentPrefactor, contextInOut.effectiveEmissivity,
            totalDownwellingFluxWattsPerSquareMeter);
        const double rawSurfaceDropKelvin = rawSurfaceCubeRootDrop * rawSurfaceCubeRootDrop * rawSurfaceCubeRootDrop;
        const bool clampedToMinimumDrop = rawSurfaceDropKelvin < minimumTurbulentBoundaryTemperatureDropKelvin;
        const double surfaceTurbulentDropKelvin =
            clampedToMinimumDrop ? minimumTurbulentBoundaryTemperatureDropKelvin : rawSurfaceDropKelvin;
        constexpr double minimumBoundaryCubeRootDrop =
            thermodynamics::compileTimePower(minimumTurbulentBoundaryTemperatureDropKelvin, 1.0 / 3.0);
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

} // namespace detail
} // namespace derivean::simulation::columnThermal
