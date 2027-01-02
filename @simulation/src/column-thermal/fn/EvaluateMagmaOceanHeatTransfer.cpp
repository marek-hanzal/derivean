#include "column-thermal/fn/ColumnThermalSolver.hpp"

#include "column-thermal/fn/ColumnThermalSolverInternal.hpp"
#include "column-thermal/fn/FastErrorFunction.hpp"
#include "column-thermal/fn/MagmaOceanBoundaryChebyshevTable.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/fn/ChebyshevElementaryFunctions.hpp"

#include <algorithm>
#include <cmath>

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
double solveTurbulentMagmaBoundaryCubeRootDrop(double interiorTemperatureKelvin, double turbulentConvectivePrefactor,
                                               double effectiveEmissivity,
                                               double downwellingFluxWattsPerSquareMeter) noexcept {
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    const double clampedInterior = std::max(interiorTemperatureKelvin, cosmicMicrowaveBackgroundTemperatureKelvin);
    const double radiationFactor = std::max(effectiveEmissivity, 1.0e-6) * stefanBoltzmann;
    const double interiorSquared = clampedInterior * clampedInterior;
    const double interiorRadiativeFlux = radiationFactor * (interiorSquared * interiorSquared);
    const double excessInteriorRadiativeFlux = interiorRadiativeFlux - downwellingFluxWattsPerSquareMeter;
    if (!(excessInteriorRadiativeFlux > 0.0) || !(turbulentConvectivePrefactor > 0.0)) {
        return 0.0;
    }

    const double maximumTemperatureDrop = std::max(0.0, clampedInterior - cosmicMicrowaveBackgroundTemperatureKelvin);
    const double analyticUpperCubeRoot =
        std::sqrt(std::sqrt(excessInteriorRadiativeFlux / turbulentConvectivePrefactor));
    const double analyticUpperCube = analyticUpperCubeRoot * analyticUpperCubeRoot * analyticUpperCubeRoot;
    double highCubeRoot = analyticUpperCubeRoot;
    if (analyticUpperCube >= maximumTemperatureDrop) {
        highCubeRoot = std::cbrt(maximumTemperatureDrop);
    }
    double lowCubeRoot = 0.0;
    double cubeRootDrop = highCubeRoot;
    if (downwellingFluxWattsPerSquareMeter >= 0.0 && downwellingFluxWattsPerSquareMeter < interiorRadiativeFlux) {
        const double fluxFraction = downwellingFluxWattsPerSquareMeter / interiorRadiativeFlux;
        const double compactLambda = analyticUpperCube / (clampedInterior + analyticUpperCube);
        const double seedScale = (analyticUpperCube < clampedInterior) ? analyticUpperCubeRoot : highCubeRoot;
        const double seededCubeRoot = seedScale * thermodynamics::evaluateTiledBicubicChebyshevTensor(
                                                      magmaOceanBoundaryMultiplierTensor, fluxFraction, compactLambda);
        if (seededCubeRoot > lowCubeRoot && seededCubeRoot < highCubeRoot) {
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
        const double step = residual / std::max(negativeDerivative, 1.0e-30);
        const double scale = std::max(1.0, cubeRootDrop);
        double candidate = cubeRootDrop + step;
        const bool candidateInsideBracket = (candidate > lowCubeRoot && candidate < highCubeRoot);
        if (std::abs(step) <= 1.0e-11 * scale || (highCubeRoot - lowCubeRoot) <= 1.0e-11 * scale) {
            return candidateInsideBracket ? candidate : cubeRootDrop;
        }
        if (candidateInsideBracket && std::abs(step) <= 1.0e-6 * cubeRootDrop &&
            skinTemperature > 0.01 * clampedInterior) {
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
        const double rawSurfaceCubeRootDrop = solveTurbulentMagmaBoundaryCubeRootDrop(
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
