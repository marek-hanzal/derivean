#include "SimulationTestSupport.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/SolveCoupledCoreMantleTransfer.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {
namespace {

void verifyMantleEnthalpySurfaceAndLithosphereUnits(int& failureCount) {
    using namespace secularThermal;
    constexpr double columnMass = 7.86e9;

    // 1. Direct melt fraction, enthalpy continuity at solidus/liquidus, round-trip, and finite-difference dH/dT.
    bool enthalpyValid = computeMantleMeltFraction(1820.0) == 0.0 &&
                         std::abs(computeMantleMeltFraction(2120.0) - 0.5) < 1.0e-15 &&
                         computeMantleMeltFraction(2420.0) == 1.0 &&
                         invertMantleTemperatureFromEnthalpyKelvin(1.0e12, 0.0) == minimumPhysicalTemperatureKelvin &&
                         computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(1.0, columnMass) == 0.0;
    for (const double temperature : {300.0, 1550.0, 1820.0, 1950.0, 2120.0, 2350.0, 2420.0, 3600.0}) {
        const double enthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(temperature, columnMass);
        const double invertedCold = invertMantleTemperatureFromEnthalpyKelvin(enthalpy, columnMass);
        const double invertedWarm = invertMantleTemperatureFromEnthalpyKelvin(enthalpy, columnMass, temperature + 5.0);
        if (!std::isfinite(enthalpy) || !std::isfinite(invertedCold) || !std::isfinite(invertedWarm) ||
            std::abs(invertedCold - temperature) > 1.0e-9 || std::abs(invertedWarm - temperature) > 1.0e-9) {
            enthalpyValid = false;
        }
    }
    constexpr double finiteStepKelvin = 1.0e-3;
    for (const double temperature : {1500.0, 2000.0, 2120.0, 2600.0}) {
        const double analyticDerivative =
            computeMantleColumnEnthalpyDerivativeJoulesPerSquareMeterKelvin(temperature, columnMass);
        const double numericDerivative =
            (computeMantleColumnEnthalpyJoulesPerSquareMeter(temperature + finiteStepKelvin, columnMass) -
             computeMantleColumnEnthalpyJoulesPerSquareMeter(temperature - finiteStepKelvin, columnMass)) /
            (2.0 * finiteStepKelvin);
        if (std::abs(analyticDerivative - numericDerivative) > 1.0e-7 * analyticDerivative) {
            enthalpyValid = false;
        }
    }
    requireSimulationCondition(failureCount, enthalpyValid,
                               "Mantle enthalpy, smoothstep melt fraction, warm/cold inversions, and analytical dH/dT "
                               "match finite differences");

    // 2. Direct geothermal flux law (including 0 < dT < 1 K derivative), gray outgoing longwave flux, and lithosphere.
    const auto referenceParameters = buildMantleSurfaceExchangeParameters(1600.0, 0.0);
    double referenceDerivative = 0.0;
    const double referenceFlux =
        evaluateMantleGeothermalHeatFlux(referenceParameters, 288.0, 1.0e6, &referenceDerivative);
    double smallDeltaDerivative = 0.0;
    const double smallDeltaFlux =
        evaluateMantleGeothermalHeatFlux(referenceParameters, 1599.75, 1.0e6, &smallDeltaDerivative);
    const double smallDeltaNumeric = (evaluateMantleGeothermalHeatFlux(referenceParameters, 1599.75 - 1.0e-5, 1.0e6) -
                                      evaluateMantleGeothermalHeatFlux(referenceParameters, 1599.75 + 1.0e-5, 1.0e6)) /
                                     2.0e-5;
    double cappedDerivative = 1.0;
    const double cappedFlux = evaluateMantleGeothermalHeatFlux(referenceParameters, 288.0, 0.02, &cappedDerivative);
    const double reverseFlux = evaluateMantleGeothermalHeatFlux(referenceParameters, 1700.0, 1.0e6);

    bool radiationValid = true;
    for (const double melt : {0.0, 0.5, 1.0}) {
        const auto radiationParameters = buildMantleSurfaceExchangeParameters(2000.0, melt);
        double outgoingDerivative = 0.0;
        const double outgoingFlux =
            evaluateSurfaceOutgoingLongwaveFlux(radiationParameters, 1200.0, &outgoingDerivative);
        const double expectedTransmission = 1.0 / (1.0 + 0.75 * magmaOceanVolatileOpticalDepth * melt * melt);
        const double expectedFlux =
            bareSilicateEmissivity * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
            expectedTransmission * (std::pow(1200.0, 4.0) - std::pow(minimumPhysicalTemperatureKelvin, 4.0));
        const double numericOutgoingDerivative =
            (evaluateSurfaceOutgoingLongwaveFlux(radiationParameters, 1200.0 + 1.0e-3) -
             evaluateSurfaceOutgoingLongwaveFlux(radiationParameters, 1200.0 - 1.0e-3)) /
            2.0e-3;
        if (std::abs(outgoingFlux - expectedFlux) > 1.0e-11 * expectedFlux ||
            std::abs(outgoingDerivative - numericOutgoingDerivative) > 1.0e-7 * outgoingDerivative) {
            radiationValid = false;
        }
    }
    const double lithosphereMeters = computeThermalLithosphereThicknessMeters(1600.0, 300.0, 0.085);
    const double expectedLithosphere = lithosphereThermalConductivityWattsPerMeterKelvin * 1300.0 / 0.085;
    const bool surfaceLawsValid =
        std::abs(referenceFlux - solidMantleReferenceHeatFluxWattsPerSquareMeter) < 1.0e-12 && smallDeltaFlux > 0.0 &&
        std::abs(smallDeltaDerivative - smallDeltaNumeric) < 1.0e-6 * smallDeltaDerivative && cappedFlux == 0.02 &&
        cappedDerivative == 0.0 && reverseFlux == 0.0 && radiationValid &&
        std::abs(lithosphereMeters - expectedLithosphere) < 1.0e-9 &&
        computeThermalLithosphereThicknessMeters(1600.0, 300.0, 0.0) == maximumThermalLithosphereThicknessMeters &&
        computeThermalLithosphereThicknessMeters(300.0, 300.0, 0.085) == maximumThermalLithosphereThicknessMeters;
    requireSimulationCondition(failureCount, surfaceLawsValid,
                               "Surface geothermal flux (incl. 0<dT<1 K derivative), gray two-stream OLR, and "
                               "lithosphere thickness match formulas");
}

void verifyCoreEnthalpyAndBidirectionalCoreCouplingUnits(int& failureCount) {
    using namespace secularThermal;

    // 1. Core radius R ~ sqrt(dT), mass M ~ R^3, enthalpy derivative across nucleation, and area ratio.
    const double radiusAtMidpoint = computeInnerCoreRadiusMeters(4030.0);
    const double expectedMidpointRadius = innerCoreMaximumScaleRadiusMeters * std::sqrt(0.5);
    const double massAtMidpoint = computeInnerCoreMassKilograms(4030.0);
    const double expectedMidpointMass = (4.0 / 3.0) * std::numbers::pi *
                                        innerCoreReferenceDensityKilogramsPerCubicMeter * expectedMidpointRadius *
                                        expectedMidpointRadius * expectedMidpointRadius;
    bool coreEnthalpyValid =
        computeInnerCoreRadiusMeters(4180.0) == 0.0 && std::abs(radiusAtMidpoint - expectedMidpointRadius) < 1.0e-6 &&
        std::abs(massAtMidpoint - expectedMidpointMass) < 1.0e-9 * expectedMidpointMass &&
        computeCoreEnthalpyDerivativeJoulesPerKelvin(1.0) == 0.0 && computeCoreToSurfaceAreaRatio(0.0) == 0.0 &&
        computeCoreToSurfaceAreaRatio(std::numeric_limits<double>::quiet_NaN()) == 0.0;
    for (const double coreTemperature : {3600.0, 3950.0, 4120.0, 4600.0}) {
        const double enthalpy = computeCoreEnthalpyJoules(coreTemperature);
        const double inverted = invertCoreTemperatureFromEnthalpyKelvin(enthalpy);
        const double analyticDerivative = computeCoreEnthalpyDerivativeJoulesPerKelvin(coreTemperature);
        const double numericDerivative = (computeCoreEnthalpyJoules(coreTemperature + 1.0e-2) -
                                          computeCoreEnthalpyJoules(coreTemperature - 1.0e-2)) /
                                         2.0e-2;
        if (!std::isfinite(inverted) || std::abs(inverted - coreTemperature) > 1.0e-8 ||
            std::abs(analyticDerivative - numericDerivative) > 1.0e-6 * analyticDerivative) {
            coreEnthalpyValid = false;
        }
    }
    requireSimulationCondition(failureCount, coreEnthalpyValid,
                               "Core radius, mass, enthalpy inversion, dE/dT across inner-core nucleation, and area "
                               "ratio match analytical laws");

    // 2. Bidirectional CMB flux law (+convective+conductive for dT > 0, pure Fourier conduction for dT < 0) &
    // derivative.
    const double earthSurfaceArea = 4.0 * std::numbers::pi * planetReferenceRadiusMeters * planetReferenceRadiusMeters;
    const double areaRatio = computeCoreToSurfaceAreaRatio(earthSurfaceArea);
    double positiveDerivative = 0.0;
    const double positiveFluxSolid = computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
        4350.0, 3000.0 / mantleAdiabaticBaseTemperatureRatio, 0.0, areaRatio, &positiveDerivative);
    const double positiveFluxMolten = computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
        4350.0, 3000.0 / mantleAdiabaticBaseTemperatureRatio, 1.0, areaRatio);
    const double positiveNumericDerivative =
        (computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
             4350.0 + 1.0e-3, 3000.0 / mantleAdiabaticBaseTemperatureRatio, 0.0, areaRatio) -
         computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
             4350.0 - 1.0e-3, 3000.0 / mantleAdiabaticBaseTemperatureRatio, 0.0, areaRatio)) /
        2.0e-3;
    double negativeDerivative = 0.0;
    const double negativeFlux = computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
        5350.0, 3600.0, 1.0, areaRatio, &negativeDerivative);
    const double expectedNegativeFlux = coreMantleBoundaryConductiveTransferCoefficientWattsPerSquareMeterKelvin *
                                        (5350.0 - 3600.0 * mantleAdiabaticBaseTemperatureRatio) * areaRatio;
    const double zeroJumpFlux = computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
        4050.0, 4050.0 / mantleAdiabaticBaseTemperatureRatio, 0.5, areaRatio);
    const bool bidirectionalFluxLawValid =
        positiveFluxSolid > 0.0 && positiveFluxMolten > positiveFluxSolid &&
        std::abs(positiveFluxSolid * earthSurfaceArea - 11.92e12) < 0.1e12 &&
        std::abs(positiveDerivative - positiveNumericDerivative) < 1.0e-7 * positiveDerivative && negativeFlux < 0.0 &&
        std::abs(negativeFlux - expectedNegativeFlux) < 1.0e-12 * std::abs(expectedNegativeFlux) &&
        std::abs(negativeDerivative -
                 coreMantleBoundaryConductiveTransferCoefficientWattsPerSquareMeterKelvin * areaRatio) < 1.0e-15 &&
        std::abs(zeroJumpFlux) < 1.0e-15;
    requireSimulationCondition(failureCount, bidirectionalFluxLawValid,
                               "CMB flux law conducts bidirectionally (pure Fourier for dT < 0, conductive+4/3 "
                               "convective for dT > 0) with exact derivative");

    // 3. Coupled implicit CMB solver with two opposite-sign contacts in the same step (exact per-contact residual & 2nd
    // law).
    const double lowerColumnMass = lowerMantleMassFraction * (mantleTotalMassKilograms / earthSurfaceArea);
    constexpr double coreTemperatureStart = 4500.0;
    const double coreEnthalpyStart = computeCoreEnthalpyJoules(coreTemperatureStart);
    const std::array<double, 2> cellAreas{0.5 * earthSurfaceArea, 0.5 * earthSurfaceArea};
    const std::array<double, 2> cellMelts{0.0, 1.0};
    const std::array<double, 2> preCoreEnthalpies{
        computeMantleColumnEnthalpyJoulesPerSquareMeter(1800.0, lowerColumnMass),
        computeMantleColumnEnthalpyJoulesPerSquareMeter(3200.0, lowerColumnMass),
    };
    std::array<double, 2> scratchTemperatures{1800.0, 3200.0};
    std::array<double, 2> fluxesOut{0.0, 0.0};
    constexpr double coupledStepSeconds = 5.0e14;
    const double extractedEnergy = solveCoupledCoreMantleTransferJoules(
        coreTemperatureStart, coreEnthalpyStart, preCoreEnthalpies, cellMelts, cellAreas, lowerColumnMass, areaRatio,
        coupledStepSeconds, scratchTemperatures, fluxesOut);
    const double finalCoreTemperature = invertCoreTemperatureFromEnthalpyKelvin(coreEnthalpyStart - extractedEnergy);
    const double postTemperature0 = invertMantleTemperatureFromEnthalpyKelvin(
        preCoreEnthalpies[0U] + fluxesOut[0U] * coupledStepSeconds, lowerColumnMass);
    const double postTemperature1 = invertMantleTemperatureFromEnthalpyKelvin(
        preCoreEnthalpies[1U] + fluxesOut[1U] * coupledStepSeconds, lowerColumnMass);
    const double expectedFlux0 = computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
        finalCoreTemperature, postTemperature0, cellMelts[0U], areaRatio);
    const double expectedFlux1 = computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
        finalCoreTemperature, postTemperature1, cellMelts[1U], areaRatio);
    const double energySum = (fluxesOut[0U] * cellAreas[0U] + fluxesOut[1U] * cellAreas[1U]) * coupledStepSeconds;
    const bool oppositeContactsValid =
        fluxesOut[0U] > 0.0 && fluxesOut[1U] < 0.0 &&
        postTemperature0 * mantleAdiabaticBaseTemperatureRatio <= finalCoreTemperature + 1.0e-6 &&
        postTemperature1 * mantleAdiabaticBaseTemperatureRatio >= finalCoreTemperature - 1.0e-6 &&
        std::abs(fluxesOut[0U] - expectedFlux0) <= 1.0e-10 * std::abs(expectedFlux0) &&
        std::abs(fluxesOut[1U] - expectedFlux1) <= 1.0e-10 * std::abs(expectedFlux1) &&
        std::abs(extractedEnergy - energySum) <= 1.0e-13 * std::max(std::abs(extractedEnergy), 1.0);
    requireSimulationCondition(failureCount, oppositeContactsValid,
                               "Coupled implicit CMB solver handles opposite-sign contacts in one step with exact "
                               "per-contact residuals and conservation");
}

} // namespace

int runSecularThermalThermodynamicsUnitTests() {
    int failureCount = 0;
    verifyMantleEnthalpySurfaceAndLithosphereUnits(failureCount);
    verifyCoreEnthalpyAndBidirectionalCoreCouplingUnits(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
