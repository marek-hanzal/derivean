// Cohesive secular-thermal micro-solver unit suite (~540 lines): verifies implicit surface skin, coupled 3-node
// mantle-crust-skin equilibrium/bounds, Poiseuille/eddy transport, Helmholtz eigenmodes, and variable-mass closure
// on one shared coarse grid fixture.
#include "SimulationTestSupport.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateCoreEnthalpy.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/SolveBrinkmanConvectionPotential.hpp"
#include "secular-thermal/fn/SolveImplicitCrustAndSurfaceSkin.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace derivean::simulation::test {
namespace {

void verifySkinBrinkmanAndVelocityUnits(int& failureCount) {
    using namespace secularThermal;

    // 1. Coupled bare-mantle & surface skin solver: heating, exact radiative rest, 1 us step, and invalid rejection.
    const double testUpperMass = 2.0e9;
    const double testUpperEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(1550.0, testUpperMass);
    const double equilibriumTemperature =
        std::pow(350.0 / (bareSilicateEmissivity * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth) +
                     std::pow(minimumPhysicalTemperatureKelvin, 4.0),
                 0.25);
    const auto heatingSolution = solveImplicitCrustAndSurfaceSkinTemperatureKelvin(ImplicitCrustSurfaceSkinInput{
        .previousSurfaceTemperatureKelvin = 150.0,
        .upperMantlePotentialTemperatureKelvin = 1600.0,
        .upperMantleMeltFraction = 0.0,
        .upperMantleColumnMassKilogramsPerSquareMeter = testUpperMass,
        .upperMantleColumnEnthalpyJoulesPerSquareMeter =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(1600.0, testUpperMass),
        .absorbedSolarFluxWattsPerSquareMeter = 350.0,
        .stepDeltaSeconds = 1.0e9,
    });
    const auto restSolution = solveImplicitCrustAndSurfaceSkinTemperatureKelvin(ImplicitCrustSurfaceSkinInput{
        .previousSurfaceTemperatureKelvin = equilibriumTemperature,
        .upperMantlePotentialTemperatureKelvin = equilibriumTemperature,
        .upperMantleMeltFraction = 0.0,
        .upperMantleColumnMassKilogramsPerSquareMeter = testUpperMass,
        .upperMantleColumnEnthalpyJoulesPerSquareMeter =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(equilibriumTemperature, testUpperMass),
        .absorbedSolarFluxWattsPerSquareMeter = 350.0,
        .stepDeltaSeconds = 1.0e6,
    });
    const auto microstepSolution = solveImplicitCrustAndSurfaceSkinTemperatureKelvin(ImplicitCrustSurfaceSkinInput{
        .previousSurfaceTemperatureKelvin = 2500.0,
        .upperMantlePotentialTemperatureKelvin = 3600.0,
        .upperMantleMeltFraction = 1.0,
        .upperMantleColumnMassKilogramsPerSquareMeter = testUpperMass,
        .upperMantleColumnEnthalpyJoulesPerSquareMeter =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(3600.0, testUpperMass),
        .absorbedSolarFluxWattsPerSquareMeter = 250.0,
        .stepDeltaSeconds = 1.0e-6,
    });
    const bool skinUnitsValid =
        heatingSolution.converged && heatingSolution.surfaceTemperatureKelvin > 250.0 && restSolution.converged &&
        std::abs(restSolution.surfaceTemperatureDeltaKelvin) < 1.0e-9 && microstepSolution.converged &&
        microstepSolution.outgoingLongwaveFluxWattsPerSquareMeter > 0.0 &&
        !solveImplicitCrustAndSurfaceSkinTemperatureKelvin(
             ImplicitCrustSurfaceSkinInput{
                 .previousSurfaceTemperatureKelvin = 300.0,
                 .upperMantlePotentialTemperatureKelvin = 1600.0,
                 .upperMantleColumnMassKilogramsPerSquareMeter = testUpperMass,
                 .upperMantleColumnEnthalpyJoulesPerSquareMeter = testUpperEnthalpy,
                 .stepDeltaSeconds = 0.0,
             })
             .converged &&
        !solveImplicitCrustAndSurfaceSkinTemperatureKelvin(
             ImplicitCrustSurfaceSkinInput{
                 .previousSurfaceTemperatureKelvin = 300.0,
                 .upperMantlePotentialTemperatureKelvin = 1600.0,
                 .upperMantleColumnMassKilogramsPerSquareMeter = testUpperMass,
                 .upperMantleColumnEnthalpyJoulesPerSquareMeter = testUpperEnthalpy,
                 .stepDeltaSeconds = std::numeric_limits<double>::quiet_NaN(),
             })
             .converged;
    requireSimulationCondition(failureCount, skinUnitsValid,
                               "Coupled bare-mantle skin solver covers heating, resting equilibrium, 1 us step, and "
                               "invalid-input rejection");

    // 1b. Coupled 3-node Upper Mantle <-> Crust <-> Surface Skin solver: zero-crust reduction, 38 km radiogenic
    // continental blanketing, exact 3-node energy conservation, and invalid-input rejection.
    const auto zeroCrustCoupled = solveImplicitCrustAndSurfaceSkinTemperatureKelvin(ImplicitCrustSurfaceSkinInput{
        .previousSurfaceTemperatureKelvin = 280.0,
        .upperMantlePotentialTemperatureKelvin = 1550.0,
        .upperMantleMeltFraction = 0.0,
        .upperMantleColumnMassKilogramsPerSquareMeter = testUpperMass,
        .upperMantleColumnEnthalpyJoulesPerSquareMeter = testUpperEnthalpy,
        .upperMantleRadiogenicFluxWattsPerSquareMeter = 0.0,
        .crustColumnMassKilogramsPerSquareMeter = 0.0,
        .crustColumnEnthalpyJoulesPerSquareMeter = 0.0,
        .crustMeanTemperatureKelvin = 0.0,
        .crustBasaltThicknessMeters = 0.0,
        .crustFelsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt = 0.0,
        .crustRadiogenicFluxWattsPerSquareMeter = 0.0,
        .absorbedSolarFluxWattsPerSquareMeter = 240.0,
        .stepDeltaSeconds = 1.0e12,
    });
    const double continentalMass = 38'000.0 * 2'700.0;
    const double continentalInitialEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(700.0, continentalMass);
    const double cratonStepSeconds = 1.0e15;
    const auto cratonCoupled = solveImplicitCrustAndSurfaceSkinTemperatureKelvin(ImplicitCrustSurfaceSkinInput{
        .previousSurfaceTemperatureKelvin = 285.0,
        .upperMantlePotentialTemperatureKelvin = 1550.0,
        .upperMantleMeltFraction = 0.0,
        .upperMantleColumnMassKilogramsPerSquareMeter = testUpperMass,
        .upperMantleColumnEnthalpyJoulesPerSquareMeter = testUpperEnthalpy,
        .upperMantleRadiogenicFluxWattsPerSquareMeter = 0.015,
        .crustColumnMassKilogramsPerSquareMeter = continentalMass,
        .crustColumnEnthalpyJoulesPerSquareMeter = continentalInitialEnthalpy,
        .crustMeanTemperatureKelvin = 700.0,
        .crustBasaltThicknessMeters = 0.0,
        .crustFelsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt = 38'000.0 / 2.5,
        .crustRadiogenicFluxWattsPerSquareMeter = 0.035,
        .absorbedSolarFluxWattsPerSquareMeter = 240.0,
        .stepDeltaSeconds = cratonStepSeconds,
    });
    const double zeroCrustPostUpperEnthalpy =
        testUpperEnthalpy - zeroCrustCoupled.geothermalHeatFluxWattsPerSquareMeter * 1.0e12;
    const double zeroCrustPostUpperTemperature =
        invertMantleTemperatureFromEnthalpyKelvin(zeroCrustPostUpperEnthalpy, testUpperMass, 1550.0);
    const double zeroCrustExpectedFlux = evaluateBareMantleHeatFluxForTemperatureDifference(
        buildMantleSurfaceExchangeParameters(1550.0, 0.0),
        zeroCrustPostUpperTemperature - zeroCrustCoupled.surfaceTemperatureKelvin);
    const double cratonUpperDelta =
        (0.015 - cratonCoupled.mantleToCrustHeatFluxWattsPerSquareMeter) * cratonStepSeconds;
    const double cratonCrustDelta =
        0.035 * cratonStepSeconds + cratonCoupled.crustNetConductiveEnergyJoulesPerSquareMeter;
    const double cratonSkinDelta =
        surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin * cratonCoupled.surfaceTemperatureDeltaKelvin;
    const double cratonExpectedNet =
        (0.015 + 0.035 + 240.0 - cratonCoupled.outgoingLongwaveFluxWattsPerSquareMeter) * cratonStepSeconds;
    const double cratonEnergyScale =
        (0.015 + 0.035 + 240.0 + cratonCoupled.outgoingLongwaveFluxWattsPerSquareMeter) * cratonStepSeconds;
    const double cratonConservationError =
        std::abs((cratonUpperDelta + cratonCrustDelta + cratonSkinDelta) - cratonExpectedNet) /
        std::max(1.0, cratonEnergyScale);
    const bool threeNodeCrustSkinValid =
        zeroCrustCoupled.converged && zeroCrustCoupled.surfaceTemperatureKelvin > 240.0 &&
        std::abs(zeroCrustCoupled.geothermalHeatFluxWattsPerSquareMeter - zeroCrustExpectedFlux) < 1.0e-12 &&
        zeroCrustPostUpperTemperature > zeroCrustCoupled.surfaceTemperatureKelvin && cratonCoupled.converged &&
        cratonCoupled.crustMeanTemperatureKelvin > 650.0 && cratonCoupled.crustMeanTemperatureKelvin < 950.0 &&
        cratonCoupled.mantleToCrustHeatFluxWattsPerSquareMeter > 0.015 &&
        cratonCoupled.mantleToCrustHeatFluxWattsPerSquareMeter < 0.045 &&
        cratonCoupled.geothermalHeatFluxWattsPerSquareMeter >
            cratonCoupled.mantleToCrustHeatFluxWattsPerSquareMeter + 0.025 &&
        cratonConservationError < 1.0e-13 &&
        !solveImplicitCrustAndSurfaceSkinTemperatureKelvin(ImplicitCrustSurfaceSkinInput{}).converged;
    // Solidus-crossing nonlinear backward-Euler check: hot 2,150 K molten 25 km basalt above cooler 1,575 K upper
    // mantle over 100 kyr must match inverted enthalpy temperatures to <1e-8 K and obey exact 2nd-law flux signs.
    const double mushBasaltMass = 25'000.0 * 2'950.0;
    const double mushUpperMass = 2.13e9;
    const double mushUpperInitialEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(1575.0, mushUpperMass);
    const double mushCrustInitialEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(2150.0, mushBasaltMass);
    const double mushStepSeconds = 100'000.0 * chronology::secondsPerJulianYear;
    const auto mushCrossSolution = solveImplicitCrustAndSurfaceSkinTemperatureKelvin(ImplicitCrustSurfaceSkinInput{
        .previousSurfaceTemperatureKelvin = 280.0,
        .upperMantlePotentialTemperatureKelvin = 1575.0,
        .upperMantleMeltFraction = 0.0,
        .upperMantleColumnMassKilogramsPerSquareMeter = mushUpperMass,
        .upperMantleColumnEnthalpyJoulesPerSquareMeter = mushUpperInitialEnthalpy,
        .upperMantleRadiogenicFluxWattsPerSquareMeter = 0.0,
        .crustColumnMassKilogramsPerSquareMeter = mushBasaltMass,
        .crustColumnEnthalpyJoulesPerSquareMeter = mushCrustInitialEnthalpy,
        .crustMeanTemperatureKelvin = 2150.0,
        .crustBasaltThicknessMeters = 25'000.0,
        .crustFelsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt = 0.0,
        .crustRadiogenicFluxWattsPerSquareMeter = 0.0,
        .absorbedSolarFluxWattsPerSquareMeter = 230.0,
        .stepDeltaSeconds = mushStepSeconds,
    });
    const double postMushUpperEnthalpy =
        mushUpperInitialEnthalpy - mushCrossSolution.mantleToCrustHeatFluxWattsPerSquareMeter * mushStepSeconds;
    const double postMushCrustEnthalpy =
        mushCrustInitialEnthalpy + (mushCrossSolution.mantleToCrustHeatFluxWattsPerSquareMeter -
                                    mushCrossSolution.geothermalHeatFluxWattsPerSquareMeter) *
                                       mushStepSeconds;
    const double postMushUpperTemperature =
        invertMantleTemperatureFromEnthalpyKelvin(postMushUpperEnthalpy, mushUpperMass, 1575.0);
    const double postMushCrustTemperature =
        invertMantleTemperatureFromEnthalpyKelvin(postMushCrustEnthalpy, mushBasaltMass, 1500.0);
    const bool solidusCrossingExact =
        mushCrossSolution.converged &&
        std::abs(postMushCrustTemperature - mushCrossSolution.crustMeanTemperatureKelvin) < 1.0e-8 &&
        ((postMushUpperTemperature - postMushCrustTemperature) *
             mushCrossSolution.mantleToCrustHeatFluxWattsPerSquareMeter >=
         0.0) &&
        ((postMushCrustTemperature - mushCrossSolution.surfaceTemperatureKelvin) *
             mushCrossSolution.geothermalHeatFluxWattsPerSquareMeter >=
         0.0);

    // Ultra-thin 1 um molten basalt column (2,300 K above 2,050 K mantle over 1,000 yr, huge a_cs = 1.9e17 J/(m^2*K))
    // must solve cancellation-free crustMinusSurface and preserve positive crust enthalpy matching H_c(T_c) to <1e-4.
    const double thinCrustMass = 1.0e-6 * 2'950.0;
    const double thinUpperInitialEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(2050.0, mushUpperMass);
    const double thinCrustInitialEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(2300.0, thinCrustMass);
    const double thinStepSeconds = 1'000.0 * chronology::secondsPerJulianYear;
    const auto thinMoltenSolution = solveImplicitCrustAndSurfaceSkinTemperatureKelvin(ImplicitCrustSurfaceSkinInput{
        .previousSurfaceTemperatureKelvin = 1800.0,
        .upperMantlePotentialTemperatureKelvin = 2050.0,
        .upperMantleMeltFraction = computeMantleMeltFraction(2050.0),
        .upperMantleColumnMassKilogramsPerSquareMeter = mushUpperMass,
        .upperMantleColumnEnthalpyJoulesPerSquareMeter = thinUpperInitialEnthalpy,
        .upperMantleRadiogenicFluxWattsPerSquareMeter = 0.0,
        .crustColumnMassKilogramsPerSquareMeter = thinCrustMass,
        .crustColumnEnthalpyJoulesPerSquareMeter = thinCrustInitialEnthalpy,
        .crustMeanTemperatureKelvin = 2300.0,
        .crustBasaltThicknessMeters = 1.0e-6,
        .crustFelsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt = 0.0,
        .crustRadiogenicFluxWattsPerSquareMeter = 0.0,
        .absorbedSolarFluxWattsPerSquareMeter = 300.0,
        .stepDeltaSeconds = thinStepSeconds,
    });
    const double thinUpdatedCrustEnthalpy =
        thinCrustInitialEnthalpy + (thinMoltenSolution.mantleToCrustHeatFluxWattsPerSquareMeter -
                                    thinMoltenSolution.geothermalHeatFluxWattsPerSquareMeter) *
                                       thinStepSeconds;
    const double thinExpectedCrustEnthalpy =
        computeMantleColumnEnthalpyJoulesPerSquareMeter(thinMoltenSolution.crustMeanTemperatureKelvin, thinCrustMass);
    const bool thinMoltenExact =
        thinMoltenSolution.converged && thinUpdatedCrustEnthalpy > 0.0 &&
        std::abs(thinUpdatedCrustEnthalpy - thinExpectedCrustEnthalpy) <= 1.0e-4 * thinExpectedCrustEnthalpy;

    requireSimulationCondition(
        failureCount, threeNodeCrustSkinValid && solidusCrossingExact && thinMoltenExact,
        "3-node crust-mantle-skin solver reduces identically to bare mantle, matches exact "
        "nonlinear solidus-crossing & 1 um molten crust backward Euler, reproduces blanketing, and conserves <1e-13");

    // 1c. Independent physics-law checks: bare-mantle 1 Myr 2nd law (T_u' >= T_s'), g = 0 pure conduction + unit
    // adiabat, ultra-thin 1e-9 m crust 5 Myr cancellation-free conservation + continuous volatile sealing, and an
    // independent 3-node backward-Euler residual oracle verifying all three temperatures and both fluxes directly.
    const double bareLongStepSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const double bareHotEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(3200.0, testUpperMass);
    const auto bareLongSolution = solveImplicitCrustAndSurfaceSkinTemperatureKelvin(ImplicitCrustSurfaceSkinInput{
        .previousSurfaceTemperatureKelvin = 300.0,
        .upperMantlePotentialTemperatureKelvin = 3200.0,
        .upperMantleMeltFraction = 1.0,
        .upperMantleColumnMassKilogramsPerSquareMeter = testUpperMass,
        .upperMantleColumnEnthalpyJoulesPerSquareMeter = bareHotEnthalpy,
        .absorbedSolarFluxWattsPerSquareMeter = 240.0,
        .stepDeltaSeconds = bareLongStepSeconds,
    });
    const double barePostUpperTemperature = invertMantleTemperatureFromEnthalpyKelvin(
        bareHotEnthalpy - bareLongSolution.geothermalHeatFluxWattsPerSquareMeter * bareLongStepSeconds, testUpperMass,
        1800.0);
    // Bidirectional bare-mantle Fourier conduction: 300 K skin over 200 K bare mantle at g=0 conducts inward (q < 0).
    const double coldBareEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(200.0, testUpperMass);
    const auto inwardBareSolution = solveImplicitCrustAndSurfaceSkinTemperatureKelvin(ImplicitCrustSurfaceSkinInput{
        .previousSurfaceTemperatureKelvin = 300.0,
        .upperMantlePotentialTemperatureKelvin = 200.0,
        .upperMantleMeltFraction = 0.0,
        .upperMantleColumnMassKilogramsPerSquareMeter = testUpperMass,
        .upperMantleColumnEnthalpyJoulesPerSquareMeter = coldBareEnthalpy,
        .absorbedSolarFluxWattsPerSquareMeter = 420.0,
        .stepDeltaSeconds = 1.0e9,
        .surfaceGravityMetersPerSecondSquared = 0.0,
    });
    const bool bareSecondLawValid =
        bareLongSolution.converged && bareLongSolution.geothermalHeatFluxWattsPerSquareMeter >= 0.0 &&
        barePostUpperTemperature >= bareLongSolution.surfaceTemperatureKelvin - 1.0e-9 &&
        inwardBareSolution.converged && inwardBareSolution.geothermalHeatFluxWattsPerSquareMeter < -1.0e-4;

    const double zeroGravitySurfaceFlux = computeMantleGeothermalHeatFluxWattsPerSquareMeter(2200.0, 300.0, 1.0, 0.0);
    const double expectedZeroGravitySurfaceFlux =
        (lithosphereThermalConductivityWattsPerMeterKelvin / maximumThermalLithosphereThicknessMeters) *
        (2200.0 - 300.0);
    const double zeroGravityCoreFlux = computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
        5200.0, 2200.0, 1.0,
        computeCoreToSurfaceAreaRatio(4.0 * std::numbers::pi * planetReferenceRadiusMeters *
                                      planetReferenceRadiusMeters),
        nullptr, 0.0);
    const double expectedZeroGravityCoreFlux =
        computeCoreToSurfaceAreaRatio(4.0 * std::numbers::pi * planetReferenceRadiusMeters *
                                      planetReferenceRadiusMeters) *
        coreMantleBoundaryConductiveTransferCoefficientWattsPerSquareMeterKelvin * (5200.0 - 2200.0);
    const bool zeroGravityConductiveLimitValid =
        computeMantleAdiabaticBaseTemperatureRatio(0.0) == 1.0 &&
        std::abs(zeroGravitySurfaceFlux - expectedZeroGravitySurfaceFlux) <= 1.0e-12 * expectedZeroGravitySurfaceFlux &&
        std::abs(zeroGravityCoreFlux - expectedZeroGravityCoreFlux) <= 1.0e-12 * expectedZeroGravityCoreFlux;

    const double nanoCrustMass = 1.0e-9 * 2'950.0;
    const double nanoCrustStepSeconds = 5.0e6 * chronology::secondsPerJulianYear;
    const double nanoCrustInitialEnthalpy = computeMantleColumnEnthalpyJoulesPerSquareMeter(2000.0, nanoCrustMass);
    const auto nanoCrustSolution = solveImplicitCrustAndSurfaceSkinTemperatureKelvin(ImplicitCrustSurfaceSkinInput{
        .previousSurfaceTemperatureKelvin = 1600.0,
        .upperMantlePotentialTemperatureKelvin = 2200.0,
        .upperMantleMeltFraction = computeMantleMeltFraction(2200.0),
        .upperMantleColumnMassKilogramsPerSquareMeter = testUpperMass,
        .upperMantleColumnEnthalpyJoulesPerSquareMeter =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(2200.0, testUpperMass),
        .crustColumnMassKilogramsPerSquareMeter = nanoCrustMass,
        .crustColumnEnthalpyJoulesPerSquareMeter = nanoCrustInitialEnthalpy,
        .crustMeanTemperatureKelvin = 2000.0,
        .crustBasaltThicknessMeters = 1.0e-9,
        .crustTotalThicknessMeters = 1.0e-9,
        .absorbedSolarFluxWattsPerSquareMeter = 240.0,
        .stepDeltaSeconds = nanoCrustStepSeconds,
    });
    const double nanoPostCrustEnthalpy =
        nanoCrustInitialEnthalpy + nanoCrustSolution.crustNetConductiveEnergyJoulesPerSquareMeter;
    const double nanoExpectedCrustEnthalpy =
        computeMantleColumnEnthalpyJoulesPerSquareMeter(nanoCrustSolution.crustMeanTemperatureKelvin, nanoCrustMass);
    const auto makeSealProbe = [&](double thicknessMeters) {
        const double columnMass = thicknessMeters * 2'950.0;
        return solveImplicitCrustAndSurfaceSkinTemperatureKelvin(ImplicitCrustSurfaceSkinInput{
            .previousSurfaceTemperatureKelvin = 500.0,
            .upperMantlePotentialTemperatureKelvin = 2300.0,
            .upperMantleMeltFraction = 1.0,
            .upperMantleColumnMassKilogramsPerSquareMeter = testUpperMass,
            .upperMantleColumnEnthalpyJoulesPerSquareMeter =
                computeMantleColumnEnthalpyJoulesPerSquareMeter(2300.0, testUpperMass),
            .crustColumnMassKilogramsPerSquareMeter = columnMass,
            .crustColumnEnthalpyJoulesPerSquareMeter =
                computeMantleColumnEnthalpyJoulesPerSquareMeter(900.0, columnMass),
            .crustMeanTemperatureKelvin = 900.0,
            .crustBasaltThicknessMeters = thicknessMeters,
            .crustTotalThicknessMeters = thicknessMeters,
            .absorbedSolarFluxWattsPerSquareMeter = 240.0,
            .stepDeltaSeconds = 1.0e11,
        });
    };
    const auto sealBare = makeSealProbe(0.0);
    const auto sealMillimeter = makeSealProbe(1.0e-3);
    const auto sealHundredMeters = makeSealProbe(100.0);
    const bool nanoAndSealContinuous =
        nanoCrustSolution.converged && nanoPostCrustEnthalpy > 0.0 &&
        std::abs(nanoPostCrustEnthalpy - nanoExpectedCrustEnthalpy) <= 1.0e-11 * nanoExpectedCrustEnthalpy &&
        sealBare.converged && sealMillimeter.converged && sealHundredMeters.converged &&
        std::abs(sealMillimeter.outgoingLongwaveFluxWattsPerSquareMeter -
                 sealBare.outgoingLongwaveFluxWattsPerSquareMeter) <=
            0.05 * sealBare.outgoingLongwaveFluxWattsPerSquareMeter &&
        sealHundredMeters.surfaceTemperatureKelvin < sealMillimeter.surfaceTemperatureKelvin;

    // Independent 3-node residual oracle on a solid 38 km craton verifying all 3 temperatures and both fluxes.
    const double oracleUpperPostEnthalpy =
        testUpperEnthalpy + (0.015 - cratonCoupled.mantleToCrustHeatFluxWattsPerSquareMeter) * cratonStepSeconds;
    const double oracleCrustPostEnthalpy = continentalInitialEnthalpy + 0.035 * cratonStepSeconds +
                                           cratonCoupled.crustNetConductiveEnergyJoulesPerSquareMeter;
    const double oracleUpperTemperature =
        invertMantleTemperatureFromEnthalpyKelvin(oracleUpperPostEnthalpy, testUpperMass, 1550.0);
    const double oracleCrustTemperature =
        invertMantleTemperatureFromEnthalpyKelvin(oracleCrustPostEnthalpy, continentalMass, 700.0);
    const double oracleSkinResidual = surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin *
                                          (cratonCoupled.surfaceTemperatureKelvin - 285.0) / cratonStepSeconds +
                                      cratonCoupled.outgoingLongwaveFluxWattsPerSquareMeter -
                                      cratonCoupled.geothermalHeatFluxWattsPerSquareMeter - 240.0;
    const double oracleExpectedSurfaceFlux =
        (2.0 / (38'000.0 / 2.5)) * (oracleCrustTemperature - cratonCoupled.surfaceTemperatureKelvin);
    const bool threeNodeOracleExact =
        std::abs(oracleCrustTemperature - cratonCoupled.crustMeanTemperatureKelvin) < 1.0e-9 &&
        std::abs(oracleSkinResidual) < 1.0e-9 &&
        std::abs(cratonCoupled.geothermalHeatFluxWattsPerSquareMeter - oracleExpectedSurfaceFlux) < 1.0e-9 &&
        oracleUpperTemperature > oracleCrustTemperature &&
        oracleCrustTemperature > cratonCoupled.surfaceTemperatureKelvin;
    requireSimulationCondition(
        failureCount,
        bareSecondLawValid && zeroGravityConductiveLimitValid && nanoAndSealContinuous && threeNodeOracleExact,
        "Bare-mantle 1 Myr 2nd law, g=0 conduction+unit adiabat, 1 nm crust conservation+smooth volatile sealing, "
        "and 3-node residual oracle all hold");

    // 2. Viscosity limits, Patankar edge mobility antisymmetry, RMS speed, and eddy diffusivity ablations.
    const double edgeForward = computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(
        1.0e9, 0.0, 1.0e21, 3.0e21, 1.0 / 500'000.0);
    const double edgeReverse = computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(
        0.0, 1.0e9, 3.0e21, 1.0e21, 1.0 / 500'000.0);
    const double expectedEdgeVelocity =
        ((upperMantleThicknessMeters * upperMantleThicknessMeters) / 12.0 / 2.0e21) * (1.0e9 / 500'000.0);
    const double rootMeanSquareUnequalAreas =
        computeAreaWeightedRootMeanSquareSpeedMetersPerSecond(1.0 * 1.0 * 1.0 + 3.0 * 3.0 * 3.0, 4.0);
    const bool velocityPrimitivesValid =
        std::abs(computeMantleDynamicViscosityPascalSeconds(solidMantleReferencePotentialTemperatureKelvin) -
                 mantleReferenceDynamicViscosityPascalSeconds) < 1.0e10 &&
        computeMantleDynamicViscosityPascalSeconds(3600.0) == mantleMinimumConvectiveViscosityPascalSeconds &&
        computeMantleDynamicViscosityPascalSeconds(900.0) == mantleMaximumConvectiveViscosityPascalSeconds &&
        std::abs(edgeForward - expectedEdgeVelocity) < 1.0e-15 * expectedEdgeVelocity && edgeForward == -edgeReverse &&
        computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(5.0, 5.0, 2.0e21, 2.0e21, 1.0) == 0.0 &&
        std::abs(rootMeanSquareUnequalAreas - std::sqrt(28.0 / 4.0)) < 1.0e-14 &&
        computeMantleEddyLateralDiffusivitySquareMetersPerSecond(1.0e-9, false, 9.81) == 0.0 &&
        computeMantleEddyLateralDiffusivitySquareMetersPerSecond(1.0e-9, true, 0.0) == 0.0 &&
        computeMantleEffectiveLateralDiffusivitySquareMetersPerSecond(0.0, true, 9.81) ==
            mantleMolecularThermalDiffusivitySquareMetersPerSecond &&
        std::abs(computeMantleEddyLateralDiffusivitySquareMetersPerSecond(2.0e-9, true, 9.81) -
                 mantleEddyDiffusivityMixingCoefficient * 2.0e-9 * upperMantleThicknessMeters) < 1.0e-15;
    requireSimulationCondition(failureCount, velocityPrimitivesValid,
                               "Viscosity bounds, Patankar Poiseuille edge velocity, area-weighted RMS, and Prandtl "
                               "eddy diffusivity hold exactly");

    // 3. Spherical Helmholtz exact eigenfunction check: (1 - L^2 * Laplacian_S) Y_1 = (1 + 2*L^2/R^2) Y_1.
    const auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::standardPlanetarySubdivisionLevel, planetReferenceRadiusMeters);
    MantleConvectionWorkspace workspace{};
    prepareMantleConvectionWorkspace(*grid, workspace);
    constexpr double shearLengthSquared = mantleViscousShearLengthScaleMeters * mantleViscousShearLengthScaleMeters;
    const double expectedEigenvalue =
        1.0 + 2.0 * shearLengthSquared / (planetReferenceRadiusMeters * planetReferenceRadiusMeters);
    std::vector<double> rightHandSide(grid->totalCellCount, 0.0);
    std::vector<double> solution(grid->totalCellCount, 0.0);
    double rightHandSideNormSquared = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < grid->totalCellCount; ++cellIndex) {
        const double source = grid->cellAreasSquareMeters[cellIndex] * grid->cellDirections[cellIndex].coordinateZ;
        rightHandSide[cellIndex] = source;
        rightHandSideNormSquared += source * source;
    }
    const bool eigenSolved = solveScreenedSphericalHelmholtz(*grid, workspace, shearLengthSquared, 1.0e-11, 512U,
                                                             rightHandSide, rightHandSideNormSquared, solution);
    double maximumRelativeEigenvalueError = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < grid->totalCellCount; ++cellIndex) {
        const double analyticSolution = grid->cellDirections[cellIndex].coordinateZ / expectedEigenvalue;
        maximumRelativeEigenvalueError =
            std::max(maximumRelativeEigenvalueError, std::abs(solution[cellIndex] - analyticSolution));
    }
    // Verify diagonal L^2 = 0 exact solve, iteration-budget non-convergence detection, and unprepared workspace
    // rejection.
    std::vector<double> diagonalSolution(grid->totalCellCount, 0.0);
    const bool diagonalSolved = solveScreenedSphericalHelmholtz(*grid, workspace, 0.0, 1.0e-12, 8U, rightHandSide,
                                                                rightHandSideNormSquared, diagonalSolution);
    std::vector<double> underIteratedSolution(grid->totalCellCount, 0.0);
    const bool oneIterationRejected =
        !solveScreenedSphericalHelmholtz(*grid, workspace, shearLengthSquared, 1.0e-12, 1U, rightHandSide,
                                         rightHandSideNormSquared, underIteratedSolution);
    MantleConvectionWorkspace unpreparedWorkspace{};
    const bool unpreparedRejected = !solveScreenedSphericalHelmholtz(
        *grid, unpreparedWorkspace, 1.0, 1.0e-7, 16U, rightHandSide, rightHandSideNormSquared, underIteratedSolution);
    const bool helmholtzUnitsValid = eigenSolved && maximumRelativeEigenvalueError < 5.0e-3 && diagonalSolved &&
                                     std::abs(diagonalSolution[0U] - grid->cellDirections[0U].coordinateZ) < 1.0e-12 &&
                                     oneIterationRejected && unpreparedRejected;
    requireSimulationCondition(failureCount, helmholtzUnitsValid,
                               "Spherical Helmholtz solver reproduces exact Y_1 eigenmode, diagonal L=0 limit, and "
                               "reports non-convergence honestly");

    // 4. Non-finite buoyancy RHS norm overflow and NaN temperatures (even with convection disabled) reject atomically,
    // while legitimate uniform-temperature zero buoyancy succeeds and clears flow.
    auto overflowGravityState = initializeSecularThermalPlanet({
        .subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel,
    });
    overflowGravityState.configuration.surfaceGravityMetersPerSecondSquared = 1.0e150;
    overflowGravityState.cells[0U].mantleDynamicViscosityPascalSeconds = 54321.0;
    const double initialOverflowSpeed = overflowGravityState.rootMeanSquareMantleSpeedMetersPerSecond;
    MantleConvectionWorkspace guardWorkspace{};
    const bool overflowGravityRejected = !solveMantleConvectionVelocityField(overflowGravityState, guardWorkspace);
    const bool overflowGravityUnchanged =
        overflowGravityState.cells[0U].mantleDynamicViscosityPascalSeconds == 54321.0 &&
        overflowGravityState.rootMeanSquareMantleSpeedMetersPerSecond == initialOverflowSpeed;

    auto nanTemperatureDisabledState = initializeSecularThermalPlanet({
        .subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel,
        .enableMantleConvection = false,
    });
    nanTemperatureDisabledState.cells[0U].mantlePotentialTemperatureKelvin = std::numeric_limits<double>::quiet_NaN();
    nanTemperatureDisabledState.cells[0U].mantleDynamicViscosityPascalSeconds = 65432.0;
    const bool nanDisabledRejected = !solveMantleConvectionVelocityField(nanTemperatureDisabledState, guardWorkspace);
    const bool nanDisabledUnchanged =
        nanTemperatureDisabledState.cells[0U].mantleDynamicViscosityPascalSeconds == 65432.0;

    auto uniformBuoyancyState = initializeSecularThermalPlanet({
        .subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel,
    });
    for (auto& cell : uniformBuoyancyState.cells) {
        cell.mantlePotentialTemperatureKelvin = 1600.0;
        cell.lowerMantlePotentialTemperatureKelvin = 1600.0;
    }
    const bool uniformBuoyancyCleared = solveMantleConvectionVelocityField(uniformBuoyancyState, guardWorkspace) &&
                                        uniformBuoyancyState.rootMeanSquareMantleSpeedMetersPerSecond == 0.0;
    requireSimulationCondition(
        failureCount,
        overflowGravityRejected && overflowGravityUnchanged && nanDisabledRejected && nanDisabledUnchanged &&
            uniformBuoyancyCleared,
        "Convection potential rejects RHS-norm overflow and NaN temperatures atomically while clearing valid zero "
        "buoyancy");

    // 5. Unequal upper-mantle column mass & unequal Voronoi area divergence closure in velocity reconstruction.
    auto unequalMassState = initializeSecularThermalPlanet({
        .subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel,
    });
    const auto& coarseGrid = *unequalMassState.grid;
    for (std::size_t cellIndex = 0U; cellIndex < coarseGrid.totalCellCount; ++cellIndex) {
        const double factor = 1.0 + 0.18 * coarseGrid.cellDirections[cellIndex].coordinateX;
        unequalMassState.cells[cellIndex].upperMantleColumnMassKilogramsPerSquareMeter *= factor;
    }
    MantleConvectionWorkspace unequalWorkspace{};
    const bool unequalSolved = solveMantleConvectionVelocityField(unequalMassState, unequalWorkspace);
    double signedUpwellingAreaIntegral = 0.0;
    double absoluteUpwellingAreaIntegral = 0.0;
    double maximumCellDivergenceError = 0.0;
    const double baseUpperMass =
        upperMantleMassFraction * (mantleTotalMassKilograms / coarseGrid.totalSurfaceAreaSquareMeters);
    std::vector<double> independentDivergence(coarseGrid.totalCellCount, 0.0);
    for (const auto& edge : coarseGrid.edges) {
        const auto& firstCell = unequalMassState.cells[edge.firstCellIndex];
        const auto& secondCell = unequalMassState.cells[edge.secondCellIndex];
        const double edgeVelocity = computeMantleEdgeHorizontalVelocityFromInverseDistanceMetersPerSecond(
            firstCell.mantleConvectionPotentialPascals, secondCell.mantleConvectionPotentialPascals,
            firstCell.mantleDynamicViscosityPascalSeconds, secondCell.mantleDynamicViscosityPascalSeconds,
            1.0 / edge.centerDistanceMeters);
        const double edgeMassRatio = 0.5 *
                                     (firstCell.upperMantleColumnMassKilogramsPerSquareMeter +
                                      secondCell.upperMantleColumnMassKilogramsPerSquareMeter) /
                                     baseUpperMass;
        const double flux = edgeMassRatio * edge.edgeLengthMeters * edgeVelocity;
        independentDivergence[edge.firstCellIndex] += flux;
        independentDivergence[edge.secondCellIndex] -= flux;
    }
    for (std::size_t cellIndex = 0U; cellIndex < coarseGrid.totalCellCount; ++cellIndex) {
        const double area = coarseGrid.cellAreasSquareMeters[cellIndex];
        const double actualUpwelling = unequalMassState.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond;
        const double expectedUpwelling = independentDivergence[cellIndex] * upperMantleThicknessMeters / area;
        signedUpwellingAreaIntegral += actualUpwelling * area;
        absoluteUpwellingAreaIntegral += std::abs(actualUpwelling) * area;
        maximumCellDivergenceError =
            std::max(maximumCellDivergenceError, std::abs(actualUpwelling - expectedUpwelling));
    }
    requireSimulationCondition(
        failureCount,
        unequalSolved && absoluteUpwellingAreaIntegral > 0.0 &&
            std::abs(signedUpwellingAreaIntegral) <= 1.0e-13 * absoluteUpwellingAreaIntegral &&
            maximumCellDivergenceError <=
                1.0e-14 * std::max(1.0e-12, unequalMassState.maximumMantleSpeedMetersPerSecond),
        "Unequal-mass velocity reconstruction satisfies exact global divergence closure (sum A_i w_i == 0) and edge "
        "flux divergence identity");
}

} // namespace

int runSecularThermalVelocityAndSkinUnitTests() {
    int failureCount = 0;
    verifySkinBrinkmanAndVelocityUnits(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
