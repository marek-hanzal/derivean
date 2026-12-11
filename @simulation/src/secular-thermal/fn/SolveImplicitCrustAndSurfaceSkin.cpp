#include "secular-thermal/fn/SolveImplicitCrustAndSurfaceSkin.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "gravity/constant/StandardGravity.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/SolveCoupledBareMantleSkin.hpp"
#include "secular-thermal/fn/SolveNonlinearMantleCrustPair.hpp"
#include "secular-thermal/fn/SolveSurfaceSkinNewtonKernel.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::secularThermal {

ImplicitSurfaceSkinSolution solveImplicitCrustAndSurfaceSkinTemperatureKelvin(
    const ImplicitCrustSurfaceSkinInput& input) noexcept {
    if (!std::isfinite(input.previousSurfaceTemperatureKelvin) ||
        !std::isfinite(input.upperMantlePotentialTemperatureKelvin) || !std::isfinite(input.upperMantleMeltFraction) ||
        !std::isfinite(input.upperMantleColumnMassKilogramsPerSquareMeter) ||
        input.upperMantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        !std::isfinite(input.upperMantleColumnEnthalpyJoulesPerSquareMeter) ||
        !std::isfinite(input.upperMantleRadiogenicFluxWattsPerSquareMeter) ||
        input.upperMantleRadiogenicFluxWattsPerSquareMeter < 0.0 ||
        !std::isfinite(input.crustColumnMassKilogramsPerSquareMeter) ||
        input.crustColumnMassKilogramsPerSquareMeter < 0.0 ||
        !std::isfinite(input.crustColumnEnthalpyJoulesPerSquareMeter) ||
        !std::isfinite(input.crustMeanTemperatureKelvin) || !std::isfinite(input.crustBasaltThicknessMeters) ||
        input.crustBasaltThicknessMeters < 0.0 || !std::isfinite(input.crustTotalThicknessMeters) ||
        input.crustTotalThicknessMeters < 0.0 ||
        !std::isfinite(input.crustFelsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt) ||
        input.crustFelsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt < 0.0 ||
        !std::isfinite(input.crustRadiogenicFluxWattsPerSquareMeter) ||
        input.crustRadiogenicFluxWattsPerSquareMeter < 0.0 ||
        !std::isfinite(input.absorbedSolarFluxWattsPerSquareMeter) ||
        input.absorbedSolarFluxWattsPerSquareMeter < 0.0 || !std::isfinite(input.stepDeltaSeconds) ||
        input.stepDeltaSeconds <= 0.0 || !std::isfinite(input.surfaceGravityMetersPerSecondSquared) ||
        input.surfaceGravityMetersPerSecondSquared < 0.0) {
        return ImplicitSurfaceSkinSolution{};
    }

    const double targetMantleEnthalpy = input.upperMantleColumnEnthalpyJoulesPerSquareMeter +
                                        input.upperMantleRadiogenicFluxWattsPerSquareMeter * input.stepDeltaSeconds;
    const double targetCrustEnthalpy = input.crustColumnEnthalpyJoulesPerSquareMeter +
                                       input.crustRadiogenicFluxWattsPerSquareMeter * input.stepDeltaSeconds;
    if (!std::isfinite(targetMantleEnthalpy) || !std::isfinite(targetCrustEnthalpy)) {
        return ImplicitSurfaceSkinSolution{};
    }
    const bool hasConductiveCrust = input.crustColumnMassKilogramsPerSquareMeter > 0.0 &&
                                    (input.crustBasaltThicknessMeters > 0.0 ||
                                     input.crustFelsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt > 0.0);
    if (!hasConductiveCrust) {
        return solveCoupledBareMantleAndSurfaceSkin(input, targetMantleEnthalpy);
    }

    const double upperTemperature =
        std::max(minimumPhysicalTemperatureKelvin, input.upperMantlePotentialTemperatureKelvin);
    const double crustTemperature = std::max(minimumPhysicalTemperatureKelvin, input.crustMeanTemperatureKelvin);

    const auto exchangeParameters = buildMantleSurfaceExchangeParameters(
        upperTemperature, input.upperMantleMeltFraction, input.surfaceGravityMetersPerSecondSquared);
    constexpr double minimumConductiveConductance =
        lithosphereThermalConductivityWattsPerMeterKelvin / maximumThermalLithosphereThicknessMeters;
    const double referenceSurfaceTemperature =
        std::max(minimumPhysicalTemperatureKelvin, input.previousSurfaceTemperatureKelvin);
    const double mantleSurfaceDelta = upperTemperature - referenceSurfaceTemperature;
    double subCrustMantleConductance = minimumConductiveConductance;
    if (mantleSurfaceDelta > 1.0) {
        const double bareFlux = evaluateMantleGeothermalHeatFlux(exchangeParameters, referenceSurfaceTemperature,
                                                                 std::numeric_limits<double>::infinity());
        subCrustMantleConductance = std::max(minimumConductiveConductance, bareFlux / mantleSurfaceDelta);
    } else if (upperTemperature > minimumPhysicalTemperatureKelvin + 1.0) {
        const double bareFlux = evaluateMantleGeothermalHeatFlux(exchangeParameters, upperTemperature - 1.0,
                                                                 std::numeric_limits<double>::infinity());
        subCrustMantleConductance = std::max(minimumConductiveConductance, bareFlux);
    }

    // Mobile-lid oceanic basalt forms the upper conductive fraction of the mantle thermal boundary layer delta_TBL
    // (avoiding double-counting the thermal boundary layer while allowing turbulent sub-crustal magma above phi=0.30
    // to thermally erode juvenile basalt lids until the upper mantle finishes locking up; Solomatov 2000).
    const double convectiveBoundaryThicknessMeters =
        lithosphereThermalConductivityWattsPerMeterKelvin / subCrustMantleConductance;
    const double conductiveBasaltThicknessMeters =
        std::min(input.crustBasaltThicknessMeters, convectiveBoundaryThicknessMeters);
    const double solidCrustResistance =
        (conductiveBasaltThicknessMeters / crustEvolution::oceanicBasaltThermalConductivityWattsPerMeterKelvin) +
        input.crustFelsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt;

    // Smooth volatile-sealing blend across crustVolatileSealingThicknessMeters (100 m) prevents a 3,000x radiative
    // opacity jump as crust thickness approaches 0+, while coherent solid crusts (>= 100 m) seal deep mantle mush.
    const double effectiveCrustThicknessMeters =
        input.crustTotalThicknessMeters > 0.0
            ? input.crustTotalThicknessMeters
            : std::max(input.crustBasaltThicknessMeters,
                       input.crustColumnMassKilogramsPerSquareMeter /
                           crustEvolution::oceanicBasaltDensityKilogramsPerCubicMeter);
    const double sealNormalized =
        std::clamp(effectiveCrustThicknessMeters / crustVolatileSealingThicknessMeters, 0.0, 1.0);
    const double sealingWeight = sealNormalized * sealNormalized * (3.0 - 2.0 * sealNormalized);
    const double crustMeltFraction = computeMantleMeltFraction(crustTemperature);
    const double effectiveRadiativeMeltFraction =
        std::lerp(std::clamp(input.upperMantleMeltFraction, 0.0, 1.0), crustMeltFraction, sealingWeight);
    const auto radiativeParameters = buildMantleSurfaceExchangeParameters(
        crustTemperature, effectiveRadiativeMeltFraction, input.surfaceGravityMetersPerSecondSquared);

    const double gravityRatio =
        input.surfaceGravityMetersPerSecondSquared / gravity::standardGravityMetersPerSecondSquared;
    const double magmaGravityScale = gravityRatio > 0.0 ? (gravityRatio == 1.0 ? 1.0 : std::cbrt(gravityRatio)) : 0.0;
    const double crustMagmaConductance = magmaGravityScale * computeMagmaOceanCouplingWeight(crustMeltFraction) *
                                         magmaOceanConvectiveTransferCoefficientWattsPerSquareMeterKelvin;
    const double halfCrustConductance =
        (solidCrustResistance > 0.0 ? (2.0 / solidCrustResistance) : 0.0) + 2.0 * crustMagmaConductance;
    if (!std::isfinite(halfCrustConductance) || halfCrustConductance <= 0.0) {
        return ImplicitSurfaceSkinSolution{};
    }
    const double subCrustMantleResistance =
        std::max(0.0, (1.0 / subCrustMantleConductance) -
                          (conductiveBasaltThicknessMeters / lithosphereThermalConductivityWattsPerMeterKelvin));
    const double mantleToCrustConductance = 1.0 / ((1.0 / halfCrustConductance) + subCrustMantleResistance);
    const double scaledMantleToCrustConductance = mantleToCrustConductance * input.stepDeltaSeconds;
    const double scaledHalfCrustConductance = halfCrustConductance * input.stepDeltaSeconds;
    if (!std::isfinite(scaledMantleToCrustConductance) || !std::isfinite(scaledHalfCrustConductance)) {
        return ImplicitSurfaceSkinSolution{};
    }

    const double upperSensibleCapacity =
        input.upperMantleColumnMassKilogramsPerSquareMeter * mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    const double crustSensibleCapacity =
        input.crustColumnMassKilogramsPerSquareMeter * mantleSpecificHeatCapacityJoulesPerKilogramKelvin;
    const double upperBracketHint =
        std::max({upperTemperature, crustTemperature, targetMantleEnthalpy / upperSensibleCapacity,
                  targetCrustEnthalpy / crustSensibleCapacity});
    if (!std::isfinite(upperBracketHint)) {
        return ImplicitSurfaceSkinSolution{};
    }

    double warmMantleHint = upperTemperature;
    double warmCrustHint = crustTemperature;
    double lastEvaluatedSurface = std::numeric_limits<double>::quiet_NaN();
    MantleCrustPairTrialSolution lastTrial{};
    auto solution = solveMonotoneSurfaceSkinNewton(
        input.previousSurfaceTemperatureKelvin, radiativeParameters, input.absorbedSolarFluxWattsPerSquareMeter,
        upperBracketHint, input.stepDeltaSeconds,
        [&](double candidateSurfaceTemperature, double& negativeFluxDerivativeOut) noexcept {
            lastTrial = solveExactCrustAndMantleForSurfaceTrial(
                candidateSurfaceTemperature, targetMantleEnthalpy, targetCrustEnthalpy,
                input.upperMantleColumnMassKilogramsPerSquareMeter, input.crustColumnMassKilogramsPerSquareMeter,
                scaledMantleToCrustConductance, scaledHalfCrustConductance, warmMantleHint, warmCrustHint);
            lastEvaluatedSurface = candidateSurfaceTemperature;
            warmMantleHint = lastTrial.mantleTemperatureKelvin;
            warmCrustHint = lastTrial.crustTemperatureKelvin;
            negativeFluxDerivativeOut = halfCrustConductance * (1.0 - lastTrial.derivativeWithRespectToSurface);
            return halfCrustConductance * lastTrial.crustMinusSurfaceKelvin;
        });
    if (!solution.converged) {
        return ImplicitSurfaceSkinSolution{};
    }

    const MantleCrustPairTrialSolution finalTrial =
        (lastEvaluatedSurface == solution.surfaceTemperatureKelvin)
            ? lastTrial
            : solveExactCrustAndMantleForSurfaceTrial(
                  solution.surfaceTemperatureKelvin, targetMantleEnthalpy, targetCrustEnthalpy,
                  input.upperMantleColumnMassKilogramsPerSquareMeter, input.crustColumnMassKilogramsPerSquareMeter,
                  scaledMantleToCrustConductance, scaledHalfCrustConductance, warmMantleHint, warmCrustHint);
    const double surfaceGeothermalFlux = halfCrustConductance * finalTrial.crustMinusSurfaceKelvin;
    const double mantleToCrustFlux =
        mantleToCrustConductance * (finalTrial.mantleTemperatureKelvin - finalTrial.crustTemperatureKelvin);
    const double expectedUpperEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(
        finalTrial.mantleTemperatureKelvin, input.upperMantleColumnMassKilogramsPerSquareMeter);
    const double expectedCrustEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(
        finalTrial.crustTemperatureKelvin, input.crustColumnMassKilogramsPerSquareMeter);
    const double crustStorageDelta = expectedCrustEnthalpy - targetCrustEnthalpy;
    const double updatedUpperEnthalpy =
        targetMantleEnthalpy - (surfaceGeothermalFlux * input.stepDeltaSeconds + crustStorageDelta);
    const double minimumCrustEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(
        minimumPhysicalTemperatureKelvin, input.crustColumnMassKilogramsPerSquareMeter);
    const double fluxEnergyScale =
        std::max({1.0, expectedCrustEnthalpy, std::abs(mantleToCrustFlux * input.stepDeltaSeconds),
                  std::abs(surfaceGeothermalFlux * input.stepDeltaSeconds)});
    const double upperBalanceTolerance =
        1.0e-9 * std::max({1.0, expectedUpperEnthalpy, std::abs(mantleToCrustFlux * input.stepDeltaSeconds)});
    const double crustBalanceResidual =
        crustStorageDelta - (mantleToCrustFlux - surfaceGeothermalFlux) * input.stepDeltaSeconds;
    if (!std::isfinite(finalTrial.crustTemperatureKelvin) || !std::isfinite(surfaceGeothermalFlux) ||
        !std::isfinite(mantleToCrustFlux) || !std::isfinite(updatedUpperEnthalpy) ||
        !std::isfinite(expectedCrustEnthalpy) || !std::isfinite(crustStorageDelta) || updatedUpperEnthalpy < 0.0 ||
        expectedCrustEnthalpy < 0.5 * minimumCrustEnthalpy ||
        std::abs(updatedUpperEnthalpy - expectedUpperEnthalpy) > upperBalanceTolerance ||
        std::abs(crustBalanceResidual) > 1.0e-8 * fluxEnergyScale) {
        return ImplicitSurfaceSkinSolution{};
    }

    solution.geothermalHeatFluxWattsPerSquareMeter = surfaceGeothermalFlux;
    solution.mantleToCrustHeatFluxWattsPerSquareMeter = mantleToCrustFlux;
    solution.crustNetConductiveEnergyJoulesPerSquareMeter = crustStorageDelta;
    solution.crustMeanTemperatureKelvin = finalTrial.crustTemperatureKelvin;
    return solution;
}

} // namespace derivean::simulation::secularThermal
