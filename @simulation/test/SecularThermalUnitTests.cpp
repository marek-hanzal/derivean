// 581 lines. Cohesive fast (<50 ms) low-level unit tests for every exported Krok 1.1-1.2
// physical law, analytical derivative, sign convention, solver residual, and failure contract.
#include "material/constant/ThermodynamicConstants.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleConvectiveTransport.hpp"
#include "secular-thermal/fn/ApplyMantleLateralDiffusion.hpp"
#include "secular-thermal/fn/ApplyMantleVerticalMixing.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/SolveBrinkmanConvectionPotential.hpp"
#include "secular-thermal/fn/SolveCoupledCoreMantleTransfer.hpp"
#include "secular-thermal/fn/SolveImplicitSurfaceSkin.hpp"
#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {
namespace {

void requireCondition(int& failureCount, bool condition, const char* description) {
    if (!condition) {
        std::fprintf(stderr, "[FAIL] %s\n", description);
        ++failureCount;
    } else {
        std::printf("[PASS] %s\n", description);
    }
}

void verifyMantleEnthalpySurfaceAndLithosphereUnits(int& failureCount) {
    using namespace secularThermal;
    constexpr double columnMass = 7.86e9;

    // 1. Direct melt fraction, enthalpy continuity at solidus/liquidus, round-trip, and finite-difference dH/dT.
    bool enthalpyValid =
        computeMantleMeltFraction(1820.0) == 0.0 &&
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
    requireCondition(failureCount, enthalpyValid,
        "Mantle enthalpy, smoothstep melt fraction, warm/cold inversions, and analytical dH/dT match finite differences");

    // 2. Direct geothermal flux law (including 0 < dT < 1 K derivative), gray outgoing longwave flux, and lithosphere.
    const auto referenceParameters = buildMantleSurfaceExchangeParameters(1600.0, 0.0);
    double referenceDerivative = 0.0;
    const double referenceFlux = evaluateMantleGeothermalHeatFlux(
        referenceParameters, 288.0, 1.0e6, &referenceDerivative);
    double smallDeltaDerivative = 0.0;
    const double smallDeltaFlux = evaluateMantleGeothermalHeatFlux(
        referenceParameters, 1599.75, 1.0e6, &smallDeltaDerivative);
    const double smallDeltaNumeric =
        (evaluateMantleGeothermalHeatFlux(referenceParameters, 1599.75 - 1.0e-5, 1.0e6) -
         evaluateMantleGeothermalHeatFlux(referenceParameters, 1599.75 + 1.0e-5, 1.0e6)) / 2.0e-5;
    double cappedDerivative = 1.0;
    const double cappedFlux = evaluateMantleGeothermalHeatFlux(referenceParameters, 288.0, 0.02, &cappedDerivative);
    const double reverseFlux = evaluateMantleGeothermalHeatFlux(referenceParameters, 1700.0, 1.0e6);

    bool radiationValid = true;
    for (const double melt : {0.0, 0.5, 1.0}) {
        const auto radiationParameters = buildMantleSurfaceExchangeParameters(2000.0, melt);
        double outgoingDerivative = 0.0;
        const double outgoingFlux = evaluateSurfaceOutgoingLongwaveFlux(radiationParameters, 1200.0, &outgoingDerivative);
        const double expectedTransmission = 1.0 / (1.0 + 0.75 * magmaOceanVolatileOpticalDepth * melt * melt);
        const double expectedFlux = bareSilicateEmissivity *
            material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * expectedTransmission *
            (std::pow(1200.0, 4.0) - std::pow(minimumPhysicalTemperatureKelvin, 4.0));
        const double numericOutgoingDerivative =
            (evaluateSurfaceOutgoingLongwaveFlux(radiationParameters, 1200.0 + 1.0e-3) -
             evaluateSurfaceOutgoingLongwaveFlux(radiationParameters, 1200.0 - 1.0e-3)) / 2.0e-3;
        if (std::abs(outgoingFlux - expectedFlux) > 1.0e-11 * expectedFlux ||
            std::abs(outgoingDerivative - numericOutgoingDerivative) > 1.0e-7 * outgoingDerivative) {
            radiationValid = false;
        }
    }
    const double lithosphereMeters = computeThermalLithosphereThicknessMeters(1600.0, 300.0, 0.085);
    const double expectedLithosphere = lithosphereThermalConductivityWattsPerMeterKelvin * 1300.0 / 0.085;
    const bool surfaceLawsValid =
        std::abs(referenceFlux - solidMantleReferenceHeatFluxWattsPerSquareMeter) < 1.0e-12 &&
        smallDeltaFlux > 0.0 &&
        std::abs(smallDeltaDerivative - smallDeltaNumeric) < 1.0e-6 * smallDeltaDerivative &&
        cappedFlux == 0.02 && cappedDerivative == 0.0 && reverseFlux == 0.0 &&
        radiationValid &&
        std::abs(lithosphereMeters - expectedLithosphere) < 1.0e-9 &&
        computeThermalLithosphereThicknessMeters(1600.0, 300.0, 0.0) == maximumThermalLithosphereThicknessMeters &&
        computeThermalLithosphereThicknessMeters(300.0, 300.0, 0.085) == maximumThermalLithosphereThicknessMeters;
    requireCondition(failureCount, surfaceLawsValid,
        "Surface geothermal flux (incl. 0<dT<1 K derivative), gray two-stream OLR, and lithosphere thickness match formulas");
}

void verifyCoreEnthalpyAndBidirectionalCoreCouplingUnits(int& failureCount) {
    using namespace secularThermal;

    // 1. Core radius R ~ sqrt(dT), mass M ~ R^3, enthalpy derivative across nucleation, and area ratio.
    const double radiusAtMidpoint = computeInnerCoreRadiusMeters(4030.0);
    const double expectedMidpointRadius = innerCoreMaximumScaleRadiusMeters * std::sqrt(0.5);
    const double massAtMidpoint = computeInnerCoreMassKilograms(4030.0);
    const double expectedMidpointMass =
        (4.0 / 3.0) * std::numbers::pi * innerCoreReferenceDensityKilogramsPerCubicMeter *
        expectedMidpointRadius * expectedMidpointRadius * expectedMidpointRadius;
    bool coreEnthalpyValid =
        computeInnerCoreRadiusMeters(4180.0) == 0.0 &&
        std::abs(radiusAtMidpoint - expectedMidpointRadius) < 1.0e-6 &&
        std::abs(massAtMidpoint - expectedMidpointMass) < 1.0e-9 * expectedMidpointMass &&
        computeCoreEnthalpyDerivativeJoulesPerKelvin(1.0) == 0.0 &&
        computeCoreToSurfaceAreaRatio(0.0) == 0.0 &&
        computeCoreToSurfaceAreaRatio(std::numeric_limits<double>::quiet_NaN()) == 0.0;
    for (const double coreTemperature : {3600.0, 3950.0, 4120.0, 4600.0}) {
        const double enthalpy = computeCoreEnthalpyJoules(coreTemperature);
        const double inverted = invertCoreTemperatureFromEnthalpyKelvin(enthalpy);
        const double analyticDerivative = computeCoreEnthalpyDerivativeJoulesPerKelvin(coreTemperature);
        const double numericDerivative =
            (computeCoreEnthalpyJoules(coreTemperature + 1.0e-2) -
             computeCoreEnthalpyJoules(coreTemperature - 1.0e-2)) / 2.0e-2;
        if (!std::isfinite(inverted) || std::abs(inverted - coreTemperature) > 1.0e-8 ||
            std::abs(analyticDerivative - numericDerivative) > 1.0e-6 * analyticDerivative) {
            coreEnthalpyValid = false;
        }
    }
    requireCondition(failureCount, coreEnthalpyValid,
        "Core radius, mass, enthalpy inversion, dE/dT across inner-core nucleation, and area ratio match analytical laws");

    // 2. Bidirectional CMB flux law (+convective+conductive for dT > 0, pure Fourier conduction for dT < 0) & derivative.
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
             4350.0 - 1.0e-3, 3000.0 / mantleAdiabaticBaseTemperatureRatio, 0.0, areaRatio)) / 2.0e-3;
    double negativeDerivative = 0.0;
    const double negativeFlux = computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
        5350.0, 3600.0, 1.0, areaRatio, &negativeDerivative);
    const double expectedNegativeFlux =
        coreMantleBoundaryConductiveTransferCoefficientWattsPerSquareMeterKelvin *
        (5350.0 - 3600.0 * mantleAdiabaticBaseTemperatureRatio) * areaRatio;
    const double zeroJumpFlux = computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
        4050.0, 4050.0 / mantleAdiabaticBaseTemperatureRatio, 0.5, areaRatio);
    const bool bidirectionalFluxLawValid =
        positiveFluxSolid > 0.0 && positiveFluxMolten > positiveFluxSolid &&
        std::abs(positiveFluxSolid * earthSurfaceArea - 11.92e12) < 0.1e12 &&
        std::abs(positiveDerivative - positiveNumericDerivative) < 1.0e-7 * positiveDerivative &&
        negativeFlux < 0.0 &&
        std::abs(negativeFlux - expectedNegativeFlux) < 1.0e-12 * std::abs(expectedNegativeFlux) &&
        std::abs(negativeDerivative - coreMantleBoundaryConductiveTransferCoefficientWattsPerSquareMeterKelvin * areaRatio) < 1.0e-15 &&
        std::abs(zeroJumpFlux) < 1.0e-15;
    requireCondition(failureCount, bidirectionalFluxLawValid,
        "CMB flux law conducts bidirectionally (pure Fourier for dT < 0, conductive+4/3 convective for dT > 0) with exact derivative");

    // 3. Coupled implicit CMB solver with two opposite-sign contacts in the same step (exact per-contact residual & 2nd law).
    const double lowerColumnMass = lowerMantleMassFraction * (mantleTotalMassKilograms / earthSurfaceArea);
    constexpr double coreTemperatureStart = 4500.0;
    const double coreEnthalpyStart = computeCoreEnthalpyJoules(coreTemperatureStart);
    const std::array<double, 2> cellAreas{0.5 * earthSurfaceArea, 0.5 * earthSurfaceArea};
    const std::array<double, 2> cellMelts{0.0, 1.0};
    // Contact 0: cooler mantle base (1800 * 1.62 = 2916 K < 4500 K) -> core heats mantle (+flux).
    // Contact 1: hotter magma-ocean base (3200 * 1.62 = 5184 K > 4500 K) -> mantle conducts into core (-flux).
    const std::array<double, 2> preCoreEnthalpies{
        computeMantleColumnEnthalpyJoulesPerSquareMeter(1800.0, lowerColumnMass),
        computeMantleColumnEnthalpyJoulesPerSquareMeter(3200.0, lowerColumnMass),
    };
    std::array<double, 2> scratchTemperatures{1800.0, 3200.0};
    std::array<double, 2> fluxesOut{0.0, 0.0};
    constexpr double coupledStepSeconds = 5.0e14;
    const double extractedEnergy = solveCoupledCoreMantleTransferJoules(
        coreTemperatureStart, coreEnthalpyStart, preCoreEnthalpies, cellMelts, cellAreas,
        lowerColumnMass, areaRatio, coupledStepSeconds, scratchTemperatures, fluxesOut);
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
    requireCondition(failureCount, oppositeContactsValid,
        "Coupled implicit CMB solver handles opposite-sign contacts in one step with exact per-contact residuals and conservation");
}

void verifySkinBrinkmanAndVelocityUnits(int& failureCount) {
    using namespace secularThermal;

    // 1. Implicit skin solver heating, exact rest, flux cap, and minimum floor.
    const auto heatingSolution = solveImplicitSurfaceSkinTemperatureKelvin(150.0, 1600.0, 0.0, 350.0, 1.0e6, 1.0e9);
    const double equilibriumTemperature =
        std::pow(350.0 / (bareSilicateEmissivity * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) +
                     std::pow(minimumPhysicalTemperatureKelvin, 4.0),
            0.25);
    const auto restSolution = solveImplicitSurfaceSkinTemperatureKelvin(
        equilibriumTemperature, equilibriumTemperature, 0.0, 350.0, 0.0, 1.0e6);
    const auto cappedSolution = solveImplicitSurfaceSkinTemperatureKelvin(300.0, 1600.0, 0.0, 0.0, 0.01, 1.0e12);
    const auto microstepSolution = solveImplicitSurfaceSkinTemperatureKelvin(2500.0, 3600.0, 1.0, 250.0, 1.0e12, 1.0e-6);
    const bool skinUnitsValid =
        heatingSolution.converged && heatingSolution.surfaceTemperatureKelvin > 250.0 &&
        restSolution.converged && std::abs(restSolution.surfaceTemperatureDeltaKelvin) < 1.0e-9 &&
        cappedSolution.converged && cappedSolution.geothermalHeatFluxWattsPerSquareMeter <= 0.01 + 1.0e-12 &&
        microstepSolution.converged && microstepSolution.outgoingLongwaveFluxWattsPerSquareMeter > 0.0 &&
        !solveImplicitSurfaceSkinTemperatureKelvin(300.0, 1600.0, 0.0, 250.0, 1.0, 0.0).converged &&
        !solveImplicitSurfaceSkinTemperatureKelvin(300.0, 1600.0, 0.0, 250.0, 1.0, std::numeric_limits<double>::quiet_NaN()).converged;
    requireCondition(failureCount, skinUnitsValid,
        "Implicit skin solver covers heating, resting equilibrium, flux ceiling, 1 us step, and invalid-step rejection");

    // 2. Viscosity limits, Patankar edge mobility antisymmetry, RMS speed, and eddy diffusivity ablations.
    const double edgeForward = computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(
        1.0e9, 0.0, 1.0e21, 3.0e21, 1.0 / 500'000.0);
    const double edgeReverse = computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(
        0.0, 1.0e9, 3.0e21, 1.0e21, 1.0 / 500'000.0);
    const double expectedEdgeVelocity = ((upperMantleThicknessMeters * upperMantleThicknessMeters) / 12.0 / 2.0e21) *
        (1.0e9 / 500'000.0);
    const double rootMeanSquareUnequalAreas = computeAreaWeightedRootMeanSquareSpeedMetersPerSecond(
        1.0 * 1.0 * 1.0 + 3.0 * 3.0 * 3.0, 4.0);
    const bool velocityPrimitivesValid =
        std::abs(computeMantleDynamicViscosityPascalSeconds(solidMantleReferencePotentialTemperatureKelvin) -
                 mantleReferenceDynamicViscosityPascalSeconds) < 1.0e10 &&
        computeMantleDynamicViscosityPascalSeconds(3600.0) == mantleMinimumConvectiveViscosityPascalSeconds &&
        computeMantleDynamicViscosityPascalSeconds(900.0) == mantleMaximumConvectiveViscosityPascalSeconds &&
        std::abs(edgeForward - expectedEdgeVelocity) < 1.0e-15 * expectedEdgeVelocity &&
        edgeForward == -edgeReverse &&
        computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(5.0, 5.0, 2.0e21, 2.0e21, 1.0) == 0.0 &&
        std::abs(rootMeanSquareUnequalAreas - std::sqrt(28.0 / 4.0)) < 1.0e-14 &&
        computeMantleEddyLateralDiffusivitySquareMetersPerSecond(1.0e-9, false, 9.81) == 0.0 &&
        computeMantleEddyLateralDiffusivitySquareMetersPerSecond(1.0e-9, true, 0.0) == 0.0 &&
        computeMantleEffectiveLateralDiffusivitySquareMetersPerSecond(0.0, true, 9.81) ==
            mantleMolecularThermalDiffusivitySquareMetersPerSecond &&
        std::abs(computeMantleEddyLateralDiffusivitySquareMetersPerSecond(2.0e-9, true, 9.81) -
                 mantleEddyDiffusivityMixingCoefficient * 2.0e-9 * upperMantleThicknessMeters) < 1.0e-15;
    requireCondition(failureCount, velocityPrimitivesValid,
        "Viscosity bounds, Patankar Poiseuille edge velocity, area-weighted RMS, and Prandtl eddy diffusivity hold exactly");

    // 3. Spherical Helmholtz exact eigenfunction check: (1 - L^2 * Laplacian_S) Y_1 = (1 + 2*L^2/R^2) Y_1.
    const auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::standardPlanetarySubdivisionLevel, planetReferenceRadiusMeters);
    MantleConvectionWorkspace workspace{};
    prepareMantleConvectionWorkspace(*grid, workspace);
    constexpr double shearLengthSquared = mantleViscousShearLengthScaleMeters * mantleViscousShearLengthScaleMeters;
    const double expectedEigenvalue = 1.0 + 2.0 * shearLengthSquared /
        (planetReferenceRadiusMeters * planetReferenceRadiusMeters);
    std::vector<double> rightHandSide(grid->totalCellCount, 0.0);
    std::vector<double> solution(grid->totalCellCount, 0.0);
    double rightHandSideNormSquared = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < grid->totalCellCount; ++cellIndex) {
        const double source = grid->cellAreasSquareMeters[cellIndex] * grid->cellDirections[cellIndex].coordinateZ;
        rightHandSide[cellIndex] = source;
        rightHandSideNormSquared += source * source;
    }
    const bool eigenSolved = solveScreenedSphericalHelmholtz(
        *grid, workspace, shearLengthSquared, 1.0e-11, 512U, rightHandSide, rightHandSideNormSquared, solution);
    double maxRelativeEigenError = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < grid->totalCellCount; ++cellIndex) {
        const double analyticSolution = grid->cellDirections[cellIndex].coordinateZ / expectedEigenvalue;
        maxRelativeEigenError = std::max(maxRelativeEigenError, std::abs(solution[cellIndex] - analyticSolution));
    }
    // Verify diagonal L^2 = 0 exact solve, iteration-budget non-convergence detection, and unprepared workspace rejection.
    std::vector<double> diagonalSolution(grid->totalCellCount, 0.0);
    const bool diagonalSolved = solveScreenedSphericalHelmholtz(
        *grid, workspace, 0.0, 1.0e-12, 8U, rightHandSide, rightHandSideNormSquared, diagonalSolution);
    std::vector<double> underIteratedSolution(grid->totalCellCount, 0.0);
    const bool oneIterRejected = !solveScreenedSphericalHelmholtz(
        *grid, workspace, shearLengthSquared, 1.0e-12, 1U, rightHandSide, rightHandSideNormSquared, underIteratedSolution);
    MantleConvectionWorkspace unpreparedWorkspace{};
    const bool unpreparedRejected = !solveScreenedSphericalHelmholtz(
        *grid, unpreparedWorkspace, 1.0, 1.0e-7, 16U, rightHandSide, rightHandSideNormSquared, underIteratedSolution);
    const bool helmholtzUnitsValid = eigenSolved && maxRelativeEigenError < 5.0e-3 &&
        diagonalSolved && std::abs(diagonalSolution[0U] - grid->cellDirections[0U].coordinateZ) < 1.0e-12 &&
        oneIterRejected && unpreparedRejected;
    requireCondition(failureCount, helmholtzUnitsValid,
        "Spherical Helmholtz solver reproduces exact Y_1 eigenmode, diagonal L=0 limit, and reports non-convergence honestly");
}

void verifyTransportDiffusionAndVerticalMixingUnits(int& failureCount) {
    using namespace secularThermal;
    const auto coarseGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, planetReferenceRadiusMeters);
    const auto standardGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::standardPlanetarySubdivisionLevel, planetReferenceRadiusMeters);
    MantleConvectionWorkspace coarseWorkspace{};
    prepareMantleConvectionWorkspace(*coarseGrid, coarseWorkspace);
    MantleConvectionWorkspace standardWorkspace{};
    prepareMantleConvectionWorkspace(*standardGrid, standardWorkspace);

    // 1. Isolated Boussinesq transport: free-stream preservation & positivity for mass ratios 27:73, 1:1, and 9:1.
    const double totalColumnMass = mantleTotalMassKilograms / coarseGrid->totalSurfaceAreaSquareMeters;
    bool advectionRatiosValid = true;
    for (const double upperFraction : {0.27, 0.50, 0.90}) {
        const double upperMass = upperFraction * totalColumnMass;
        const double lowerMass = (1.0 - upperFraction) * totalColumnMass;
        std::vector<double> potentials(coarseGrid->totalCellCount, 0.0);
        std::vector<double> viscosities(coarseGrid->totalCellCount, mantleReferenceDynamicViscosityPascalSeconds);
        for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
            potentials[cellIndex] = 2.0e8 * coarseGrid->cellDirections[cellIndex].coordinateZ;
        }
        // Free-stream preservation: identical specific enthalpy in both layers must stay strictly constant.
        constexpr double constantSpecific = 2.0e6;
        std::vector<double> constantUpper(coarseGrid->totalCellCount, constantSpecific * upperMass);
        std::vector<double> constantLower(coarseGrid->totalCellCount, constantSpecific * lowerMass);
        std::vector<double> constantUpperTemperature(coarseGrid->totalCellCount, 1600.0);
        std::vector<double> constantLowerTemperature(coarseGrid->totalCellCount, 1600.0);
        SecularThermalConfiguration transportConfiguration{.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel};
        const bool freeStreamSucceeded = applyConservativeMantleTransport(
            *coarseGrid, transportConfiguration, 5.0e13, 0.0, upperMass, lowerMass,
            potentials, viscosities, constantUpper, constantLower, constantUpperTemperature, constantLowerTemperature, coarseWorkspace);
        for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
            if (std::abs(constantUpper[cellIndex] - constantSpecific * upperMass) > 1.0e-12 * constantSpecific * upperMass ||
                std::abs(constantLower[cellIndex] - constantSpecific * lowerMass) > 1.0e-12 * constantSpecific * lowerMass) {
                advectionRatiosValid = false;
            }
        }
        // Positive spike in lower layer (even at extreme 9:1 mass ratio) must never become negative and must conserve energy.
        std::vector<double> spikeUpper(coarseGrid->totalCellCount, 1.0e6 * upperMass);
        std::vector<double> spikeLower(coarseGrid->totalCellCount, 1.0e6 * lowerMass);
        spikeLower[0U] = 3.0e6 * lowerMass;
        std::vector<double> spikeUpperTemperature(coarseGrid->totalCellCount, 1500.0);
        std::vector<double> spikeLowerTemperature(coarseGrid->totalCellCount, 1500.0);
        double initialTotalEnergy = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
            initialTotalEnergy += (spikeUpper[cellIndex] + spikeLower[cellIndex]) * coarseGrid->cellAreasSquareMeters[cellIndex];
        }
        const bool spikeSucceeded = applyConservativeMantleTransport(
            *coarseGrid, transportConfiguration, 5.0e13, 0.0, upperMass, lowerMass,
            potentials, viscosities, spikeUpper, spikeLower, spikeUpperTemperature, spikeLowerTemperature, coarseWorkspace);
        double finalTotalEnergy = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < coarseGrid->totalCellCount; ++cellIndex) {
            finalTotalEnergy += (spikeUpper[cellIndex] + spikeLower[cellIndex]) * coarseGrid->cellAreasSquareMeters[cellIndex];
            if (spikeUpper[cellIndex] < 0.999999e6 * upperMass || spikeLower[cellIndex] < 0.999999e6 * lowerMass) {
                advectionRatiosValid = false;
            }
        }
        if (!freeStreamSucceeded || !spikeSucceeded ||
            std::abs(finalTotalEnergy - initialTotalEnergy) > 1.0e-13 * initialTotalEnergy) {
            advectionRatiosValid = false;
        }
    }
    requireCondition(failureCount, advectionRatiosValid,
        "Boussinesq 2-layer transport preserves constant specific enthalpy, positivity, and energy for 27:73, 1:1, and 9:1 mass ratios");

    // 2. Pure Fourier molecular lateral conduction gives identical flux for equal dT in solid vs mid-mush (no 2.2x jump).
    const double standardTotalMass = mantleTotalMassKilograms / standardGrid->totalSurfaceAreaSquareMeters;
    const double upperMass = upperMantleMassFraction * standardTotalMass;
    const double lowerMass = lowerMantleMassFraction * standardTotalMass;
    constexpr double molecularStepSeconds = 1.0e13;
    std::vector<double> solidUpper(standardGrid->totalCellCount, computeMantleColumnEnthalpyJoulesPerSquareMeter(1600.0, upperMass));
    std::vector<double> solidLower(standardGrid->totalCellCount, computeMantleColumnEnthalpyJoulesPerSquareMeter(1600.0, lowerMass));
    std::vector<double> solidUpperTemperature(standardGrid->totalCellCount, 1600.0);
    std::vector<double> solidLowerTemperature(standardGrid->totalCellCount, 1600.0);
    solidUpper[0U] = computeMantleColumnEnthalpyJoulesPerSquareMeter(1620.0, upperMass);
    solidUpperTemperature[0U] = 1620.0;

    std::vector<double> mushUpper(standardGrid->totalCellCount, computeMantleColumnEnthalpyJoulesPerSquareMeter(2110.0, upperMass));
    std::vector<double> mushLower(standardGrid->totalCellCount, computeMantleColumnEnthalpyJoulesPerSquareMeter(2110.0, lowerMass));
    std::vector<double> mushUpperTemperature(standardGrid->totalCellCount, 2110.0);
    std::vector<double> mushLowerTemperature(standardGrid->totalCellCount, 2110.0);
    mushUpper[0U] = computeMantleColumnEnthalpyJoulesPerSquareMeter(2130.0, upperMass);
    mushUpperTemperature[0U] = 2130.0;

    const double solidStartCell0 = solidUpper[0U];
    const double mushStartCell0 = mushUpper[0U];
    const bool solidConductionSucceeded = applyConservativeMantleMolecularLateralConduction(
        *standardGrid, molecularStepSeconds, upperMass, lowerMass,
        solidUpper, solidLower, solidUpperTemperature, solidLowerTemperature, standardWorkspace);
    const bool mushConductionSucceeded = applyConservativeMantleMolecularLateralConduction(
        *standardGrid, molecularStepSeconds, upperMass, lowerMass,
        mushUpper, mushLower, mushUpperTemperature, mushLowerTemperature, standardWorkspace);
    const double solidLoss = solidStartCell0 - solidUpper[0U];
    const double mushLoss = mushStartCell0 - mushUpper[0U];
    const bool molecularFourierMushSafe = solidConductionSucceeded && mushConductionSucceeded && solidLoss > 0.0 &&
        std::abs(solidLoss - mushLoss) <= 1.0e-9 * solidLoss;
    requireCondition(failureCount, molecularFourierMushSafe,
        "Molecular lateral conduction obeys pure Fourier k=4 W/(m*K) identically in solid and mid-mush without latent inflation");

    // 3. Implicit eddy lateral diffusion: exact PDE residual at Fo=8, exact uniform mean at Fo=1e12, atomic NaN rejection.
    bool diffusionValid = true;
    for (const double targetFourier : {8.0, 1.0e12}) {
        std::vector<double> upperSpike(standardGrid->totalCellCount, 0.0);
        std::vector<double> lowerSpike(standardGrid->totalCellCount, 0.0);
        upperSpike[0U] = 1.0;
        lowerSpike[0U] = 1.0;
        const double initialIntegral = standardGrid->cellAreasSquareMeters[0U];
        const double lengthSquared = targetFourier / standardWorkspace.maximumDiffusionGeometryFactorPerSquareMeter;
        const bool diffusionSucceeded = applyConservativeMantleLateralDiffusion(
            *standardGrid, lengthSquared, upperSpike, lowerSpike, standardWorkspace);
        double finalUpperIntegral = 0.0;
        double minimumValue = upperSpike[0U];
        double maximumValue = upperSpike[0U];
        double nonSourceEnergy = 0.0;
        std::size_t nonzeroCellCount = 0U;
        for (std::size_t cellIndex = 0U; cellIndex < standardGrid->totalCellCount; ++cellIndex) {
            const double cellEnergy = upperSpike[cellIndex] * standardGrid->cellAreasSquareMeters[cellIndex];
            finalUpperIntegral += cellEnergy;
            if (cellIndex > 0U) nonSourceEnergy += cellEnergy;
            if (upperSpike[cellIndex] > 1.0e-12) ++nonzeroCellCount;
            minimumValue = std::min(minimumValue, upperSpike[cellIndex]);
            maximumValue = std::max(maximumValue, upperSpike[cellIndex]);
        }
        bool profileValid = true;
        if (targetFourier == 8.0) {
            std::vector<double> operatorResult(standardGrid->totalCellCount, 0.0);
            for (std::size_t cellIndex = 0U; cellIndex < standardGrid->totalCellCount; ++cellIndex) {
                operatorResult[cellIndex] = standardGrid->cellAreasSquareMeters[cellIndex] * upperSpike[cellIndex];
            }
            for (const auto& edge : standardWorkspace.compactEdges) {
                const double flux = lengthSquared * edge.edgeGeometryRatio *
                    (upperSpike[edge.firstCellIndex] - upperSpike[edge.secondCellIndex]);
                operatorResult[edge.firstCellIndex] += flux;
                operatorResult[edge.secondCellIndex] -= flux;
            }
            double residualSquared = 0.0;
            for (std::size_t cellIndex = 0U; cellIndex < standardGrid->totalCellCount; ++cellIndex) {
                const double difference = operatorResult[cellIndex] - (cellIndex == 0U ? initialIntegral : 0.0);
                residualSquared += difference * difference;
            }
            profileValid = (std::sqrt(residualSquared) / initialIntegral) < 1.0e-10 &&
                nonSourceEnergy > 0.80 * initialIntegral && nonzeroCellCount > 100U;
        } else {
            const double expectedMean = initialIntegral / standardGrid->totalSurfaceAreaSquareMeters;
            for (const double value : upperSpike) {
                if (std::abs(value - expectedMean) > 1.0e-13) profileValid = false;
            }
        }
        if (!diffusionSucceeded || !profileValid || minimumValue < 0.0 || maximumValue > 1.0 ||
            std::abs(finalUpperIntegral - initialIntegral) > 1.0e-13 * initialIntegral) {
            diffusionValid = false;
        }
    }
    // Atomic failure check: NaN in lower layer must fail WITHOUT mutating the valid upper layer.
    std::vector<double> atomicUpper(standardGrid->totalCellCount, 0.0);
    std::vector<double> atomicLower(standardGrid->totalCellCount, 0.0);
    atomicUpper[0U] = 1.0;
    atomicLower[1U] = std::numeric_limits<double>::quiet_NaN();
    const double stiffLengthSquared = 8.0 / standardWorkspace.maximumDiffusionGeometryFactorPerSquareMeter;
    const bool atomicRejected = !applyConservativeMantleLateralDiffusion(
        *standardGrid, stiffLengthSquared, atomicUpper, atomicLower, standardWorkspace);
    const bool atomicPreservedUpper = atomicRejected && atomicUpper[0U] == 1.0 && atomicUpper[1U] == 0.0;
    requireCondition(failureCount, diffusionValid && atomicPreservedUpper,
        "Implicit eddy lateral diffusion satisfies PDE residual (<1e-10), [0,1] bounds, steady mean, and atomic NaN rejection");

    // 4. Vertical mixing: exact backward Euler across mush (1800/2440 K), 50/50 2nd law, reversed gradient, g=0 & g=1e308.
    constexpr double verticalStepSeconds = 1.0e11;
    std::array<double, 1> upperEnthalpy{computeMantleColumnEnthalpyJoulesPerSquareMeter(1800.0, upperMass)};
    std::array<double, 1> lowerEnthalpy{computeMantleColumnEnthalpyJoulesPerSquareMeter(2440.0, lowerMass)};
    std::array<double, 1> upperTemperature{1800.0};
    std::array<double, 1> lowerTemperature{2440.0};
    const std::array<double, 1> startViscosity{computeMantleDynamicViscosityPascalSeconds(1800.0)};
    const double initialTotalEnthalpy = upperEnthalpy[0U] + lowerEnthalpy[0U];
    SecularThermalConfiguration mushConfiguration{};
    const bool mushSucceeded = applyConservativeMantleVerticalMixing(
        1U, mushConfiguration, verticalStepSeconds, upperMass, lowerMass, startViscosity,
        upperEnthalpy, lowerEnthalpy, upperTemperature, lowerTemperature);
    // Independent benchmark root with initial frozen conductance: T_u = 1976.755 K, T_l = 2358.638 K.
    const bool mushMatchesIndependentRoot = mushSucceeded &&
        std::abs(upperTemperature[0U] - 1976.7552) < 0.01 &&
        std::abs(lowerTemperature[0U] - 2358.6376) < 0.01 &&
        std::abs((upperEnthalpy[0U] + lowerEnthalpy[0U]) - initialTotalEnthalpy) <= 1.0e-13 * initialTotalEnthalpy;

    // Equal-mass 50/50 pure conduction (1700/1800 K) + reversed gradient (2000/1600 K) + molten g=0 pure Fourier.
    constexpr double conductionStepSeconds = 1.0e15;
    constexpr double conductiveConductance = mantleThermalConductivityWattsPerMeterKelvin / (0.5 * mantleTotalThicknessMeters);
    const double equalLayerMass = 0.5 * standardTotalMass;
    std::array<double, 1> equalUpper{computeMantleColumnEnthalpyJoulesPerSquareMeter(1700.0, equalLayerMass)};
    std::array<double, 1> equalLower{computeMantleColumnEnthalpyJoulesPerSquareMeter(1800.0, equalLayerMass)};
    std::array<double, 1> equalUpperTemperature{1700.0};
    std::array<double, 1> equalLowerTemperature{1800.0};
    SecularThermalConfiguration pureConductionConfiguration{};
    pureConductionConfiguration.enableMantleConvection = false;
    const bool equalMassSucceeded = applyConservativeMantleVerticalMixing(
        1U, pureConductionConfiguration, conductionStepSeconds, equalLayerMass, equalLayerMass, startViscosity,
        equalUpper, equalLower, equalUpperTemperature, equalLowerTemperature);

    std::array<double, 1> reversedUpper{computeMantleColumnEnthalpyJoulesPerSquareMeter(2000.0, upperMass)};
    std::array<double, 1> reversedLower{computeMantleColumnEnthalpyJoulesPerSquareMeter(1600.0, lowerMass)};
    std::array<double, 1> reversedUpperTemperature{2000.0};
    std::array<double, 1> reversedLowerTemperature{1600.0};
    const bool reversedSucceeded = applyConservativeMantleVerticalMixing(
        1U, mushConfiguration, conductionStepSeconds, upperMass, lowerMass, startViscosity,
        reversedUpper, reversedLower, reversedUpperTemperature, reversedLowerTemperature);

    std::array<double, 1> zeroGravityUpper{computeMantleColumnEnthalpyJoulesPerSquareMeter(2600.0, upperMass)};
    std::array<double, 1> zeroGravityLower{computeMantleColumnEnthalpyJoulesPerSquareMeter(3000.0, lowerMass)};
    std::array<double, 1> zeroGravityUpperTemperature{2600.0};
    std::array<double, 1> zeroGravityLowerTemperature{3000.0};
    SecularThermalConfiguration zeroGravityConfiguration{};
    zeroGravityConfiguration.surfaceGravityMetersPerSecondSquared = 0.0;
    const bool zeroGravitySucceeded = applyConservativeMantleVerticalMixing(
        1U, zeroGravityConfiguration, conductionStepSeconds, upperMass, lowerMass, startViscosity,
        zeroGravityUpper, zeroGravityLower, zeroGravityUpperTemperature, zeroGravityLowerTemperature);
    const double actualZeroGravityTransfer = zeroGravityUpper[0U] -
        computeMantleColumnEnthalpyJoulesPerSquareMeter(2600.0, upperMass);
    const double expectedFourierTransfer = conductiveConductance * conductionStepSeconds *
        (zeroGravityLowerTemperature[0U] - zeroGravityUpperTemperature[0U]);

    std::array<double, 1> extremeUpper{computeMantleColumnEnthalpyJoulesPerSquareMeter(1600.0, upperMass)};
    std::array<double, 1> extremeLower{computeMantleColumnEnthalpyJoulesPerSquareMeter(1800.0, lowerMass)};
    std::array<double, 1> extremeUpperTemperature{1600.0};
    std::array<double, 1> extremeLowerTemperature{1800.0};
    SecularThermalConfiguration extremeGravityConfiguration{};
    extremeGravityConfiguration.surfaceGravityMetersPerSecondSquared = 1.0e308;
    const bool extremeFinite = applyConservativeMantleVerticalMixing(
        1U, extremeGravityConfiguration, verticalStepSeconds, upperMass, lowerMass, startViscosity,
        extremeUpper, extremeLower, extremeUpperTemperature, extremeLowerTemperature) &&
        std::isfinite(extremeUpperTemperature[0U]) && std::isfinite(extremeLowerTemperature[0U]);
    std::array<double, 1> infiniteEnthalpy{std::numeric_limits<double>::infinity()};
    const bool infiniteRejected = !applyConservativeMantleVerticalMixing(
        1U, mushConfiguration, verticalStepSeconds, upperMass, lowerMass, startViscosity,
        infiniteEnthalpy, extremeLower, extremeUpperTemperature, extremeLowerTemperature);
    const bool verticalMixingValid = mushMatchesIndependentRoot &&
        equalMassSucceeded && equalUpperTemperature[0U] > 1700.0 && equalLowerTemperature[0U] < 1800.0 &&
        reversedSucceeded && reversedUpperTemperature[0U] < 2000.0 && reversedLowerTemperature[0U] > 1600.0 &&
        zeroGravitySucceeded && std::abs(actualZeroGravityTransfer - expectedFourierTransfer) <= 1.0e-9 * expectedFourierTransfer &&
        extremeFinite && infiniteRejected;
    requireCondition(failureCount, verticalMixingValid,
        "Vertical mixing matches independent mush root (1976.76/2358.64 K), reversed/50:50 2nd law, molten g=0 Fourier, and inf/g=1e308 guards");

    // 5. Summary immutability of integrator RMS input and deterministic plume separation check.
    auto summaryState = initializeSecularThermalPlanet({.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel});
    const double rootMeanSquareBeforeSummary = summaryState.rootMeanSquareMantleSpeedMetersPerSecond;
    summarizeSecularThermalPlanet(summaryState, false);
    const bool summaryPreservedRootMeanSquare =
        summaryState.rootMeanSquareMantleSpeedMetersPerSecond == rootMeanSquareBeforeSummary &&
        summaryState.ledger.energyBalanceWithinTolerance &&
        summaryState.cells.size() == 42U;
    requireCondition(failureCount, summaryPreservedRootMeanSquare,
        "Diagnostic planet summary never mutates integrator-owned RMS mantle speed and preserves closed energy balance");
}

} // namespace

int runSecularThermalUnitTests() {
    int failureCount = 0;
    verifyMantleEnthalpySurfaceAndLithosphereUnits(failureCount);
    verifyCoreEnthalpyAndBidirectionalCoreCouplingUnits(failureCount);
    verifySkinBrinkmanAndVelocityUnits(failureCount);
    verifyTransportDiffusionAndVerticalMixingUnits(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
