// Cohesive local Stefan quench, post-transport donor solidus crossing, and hotspot-locality unit test owner (512
// lines): shares one L=1 SCVT fixture to verify liquid-melt quench laws, phi=0.40 continuity, age preservation,
// stateless lockup diagnostics, live donor solidus crossings, and local lid-pressure hotspot volcanism.
#pragma once

#include "SecularThermalTestSupport.hpp"
#include "SimulationTestSupport.hpp"
#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"
#include "crust-evolution/fn/ApplyCrustLocalProcesses.hpp"
#include "crust-evolution/fn/ApplyCrustThermalRemelting.hpp"
#include "crust-evolution/fn/ApplyHotspotPlumeVolcanism.hpp"
#include "crust-evolution/fn/ApplySurfaceQuenchSolidification.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "crust-evolution/fn/PrepareCrustSubcycleWorkspace.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/AssembleCandidateThermalCells.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "tectonic-plates/fn/AdvanceTectonicPlates.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace derivean::simulation::test {

inline void verifyLocalStefanQuenchAndRemeltingUnitLaws(int& failureCount) {
    using namespace crustEvolution;
    using namespace secularThermal;

    constexpr double secondsPerYear = chronology::secondsPerJulianYear;
    const auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, 6'371'000.0);
    const double cellArea = grid->cellAreasSquareMeters[0U];
    const double inverseArea = grid->cellInverseAreasPerSquareMeter[0U];
    const double baseUpperMass =
        upperMantleMassFraction * (mantleTotalMassKilograms / grid->totalSurfaceAreaSquareMeters);

    const auto evaluateQuenchColumn = [&](const SecularThermalCellState& thermal, double existingCrustTemperatureKelvin,
                                          double gravity, double deltaSeconds, int stepCount, bool coupledColumn,
                                          double& productTemperatureKelvinOutput, double& enthalpyDriftOutput) {
        double availableMantle = mantleTotalMassKilograms;
        double basaltKilograms = 0.0;
        double crustEnthalpy = 0.0;
        double basaltRadiogenic = 0.0;
        double upperMass = baseUpperMass * cellArea;
        double upperEnthalpy =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(thermal.mantlePotentialTemperatureKelvin, baseUpperMass) *
            cellArea;
        const double initialTotalEnthalpy = upperEnthalpy;
        double upperRadiogenic = upperMass;
        double summedQuenchKilograms = 0.0;
        for (int step = 0; step < stepCount; ++step) {
            summedQuenchKilograms += applyLocalSurfaceQuenchSolidification(
                thermal, existingCrustTemperatureKelvin, gravity, cellArea, inverseArea, deltaSeconds, coupledColumn,
                availableMantle, basaltKilograms, 0.0, 0.0, crustEnthalpy, basaltRadiogenic, upperMass, upperEnthalpy,
                upperRadiogenic);
        }
        productTemperatureKelvinOutput = coupledColumn ? computeCrustMeanTemperatureFromMassAndEnthalpyKelvin(
                                                             basaltKilograms * inverseArea, crustEnthalpy * inverseArea)
                                                       : 0.0;
        enthalpyDriftOutput =
            coupledColumn ? std::abs((upperEnthalpy + crustEnthalpy) - initialTotalEnthalpy) / initialTotalEnthalpy
                          : 0.0;
        if (std::abs(summedQuenchKilograms - basaltKilograms) > 1.0e-12 * std::max(1.0, basaltKilograms)) {
            return -1.0;
        }
        return (basaltKilograms * inverseArea) / oceanicBasaltDensityKilogramsPerCubicMeter;
    };

    // 1. Time-resolved Stefan quench from partially molten mantle (T_m = 1,950 K, phi = 0.125):
    //    exact semigroup invariance, DBL_MAX saturation, solid product phase (phi_crust = 0), 1st-law interface
    //    heat-loss cap (g = 0 -> ~9.81 m at 1,410 K), ZERO quench from solid mantle (phi_m = 0), smooth onset just
    //    above solidus (1,835 K), and ZERO quench when mantle-to-crust interface flux is negative despite surface loss.
    const double partialMeltFraction = computeMantleMeltFraction(1'950.0);
    const double partialMeltFlux =
        computeMantleGeothermalHeatFluxWattsPerSquareMeter(1'950.0, 300.0, partialMeltFraction, 9.80665);
    const SecularThermalCellState coolingMagmaCell{
        .mantlePotentialTemperatureKelvin = 1'950.0,
        .surfaceTemperatureKelvin = 300.0,
        .mantleMeltFraction = partialMeltFraction,
        .geothermalHeatFluxWattsPerSquareMeter = partialMeltFlux,
        .mantleToCrustHeatFluxWattsPerSquareMeter = partialMeltFlux,
    };
    double productTemperature = 0.0;
    double enthalpyDrift = 0.0;
    const double zeroStepThickness =
        evaluateQuenchColumn(coolingMagmaCell, 0.0, 9.80665, 0.0, 1, true, productTemperature, enthalpyDrift);
    const double oneSecondThickness =
        evaluateQuenchColumn(coolingMagmaCell, 0.0, 9.80665, 1.0, 1, true, productTemperature, enthalpyDrift);
    const double hundredYearThickness = evaluateQuenchColumn(coolingMagmaCell, 0.0, 9.80665, 100.0 * secondsPerYear, 1,
                                                             true, productTemperature, enthalpyDrift);
    const double oneMillionYearSingle = evaluateQuenchColumn(coolingMagmaCell, 0.0, 9.80665, 1.0e6 * secondsPerYear, 1,
                                                             true, productTemperature, enthalpyDrift);
    // A linear conductive profile from the surface to the 1820 K solidus has mean 1060 K.
    requireSimulationNear(failureCount, "Stefan basalt, mantle 1950 K, surface 300 K, gravity 9.80665 m/s^2, 1 Myr",
                          productTemperature, 1'060.0, 1.0e-6, "K");
    const double solidProductEnthalpyDrift = enthalpyDrift;
    // Constant-bath (uncoupled) Stefan ODE semigroup invariance: 10 x 100 kyr == 1 x 1 Myr to <1e-12.
    const double uncoupledOneMillionYearSingle = evaluateQuenchColumn(
        coolingMagmaCell, 0.0, 9.80665, 1.0e6 * secondsPerYear, 1, false, productTemperature, enthalpyDrift);
    const double uncoupledOneMillionYearTenSteps = evaluateQuenchColumn(
        coolingMagmaCell, 0.0, 9.80665, 100'000.0 * secondsPerYear, 10, false, productTemperature, enthalpyDrift);
    const double semigroupRelativeDifference =
        std::abs(uncoupledOneMillionYearTenSteps - uncoupledOneMillionYearSingle) /
        std::max(1.0, uncoupledOneMillionYearSingle);
    const double saturatedHugeStepThickness = evaluateQuenchColumn(
        coolingMagmaCell, 0.0, 9.80665, std::numeric_limits<double>::max(), 1, true, productTemperature, enthalpyDrift);

    const double zeroGravityFlux = computeMantleGeothermalHeatFluxWattsPerSquareMeter(2'500.0, 1'000.0, 1.0, 0.0);
    const SecularThermalCellState zeroGravityHotCell{
        .mantlePotentialTemperatureKelvin = 2'500.0,
        .surfaceTemperatureKelvin = 1'000.0,
        .mantleMeltFraction = 1.0,
        .geothermalHeatFluxWattsPerSquareMeter = zeroGravityFlux,
        .mantleToCrustHeatFluxWattsPerSquareMeter = zeroGravityFlux,
    };
    double zeroGravityProductTemperature = 0.0;
    double zeroGravityDrift = 0.0;
    const double zeroGravityQuenchMeters =
        evaluateQuenchColumn(zeroGravityHotCell, 0.0, 0.0, 100'000.0 * secondsPerYear, 1, true,
                             zeroGravityProductTemperature, zeroGravityDrift);
    requireSimulationNear(failureCount, "Stefan basalt, mantle 2500 K, surface 1000 K, zero gravity, 100 kyr",
                          zeroGravityProductTemperature, 1'410.0, 1.0e-6, "K");
    const double expectedZeroGravityQuenchMeters =
        (zeroGravityFlux * 100'000.0 * secondsPerYear) /
        (oceanicBasaltDensityKilogramsPerCubicMeter * (computeMantleColumnEnthalpyJoulesPerSquareMeter(2'500.0, 1.0) -
                                                       mantleSpecificHeatCapacityJoulesPerKilogramKelvin * 1'410.0));

    const SecularThermalCellState solidMantleZeroMeltCell{
        .mantlePotentialTemperatureKelvin = 1'700.0,
        .surfaceTemperatureKelvin = 300.0,
        .mantleMeltFraction = 0.0,
        .geothermalHeatFluxWattsPerSquareMeter = 0.5,
        .mantleToCrustHeatFluxWattsPerSquareMeter = 0.5,
    };
    const SecularThermalCellState incipientMeltCell{
        .mantlePotentialTemperatureKelvin = 1'835.0,
        .surfaceTemperatureKelvin = 300.0,
        .mantleMeltFraction = computeMantleMeltFraction(1'835.0),
        .geothermalHeatFluxWattsPerSquareMeter = 10.0,
        .mantleToCrustHeatFluxWattsPerSquareMeter = 10.0,
    };
    const SecularThermalCellState downwardInterfaceFluxCell{
        .mantlePotentialTemperatureKelvin = 1'850.0,
        .surfaceTemperatureKelvin = 300.0,
        .mantleMeltFraction = computeMantleMeltFraction(1'850.0),
        .geothermalHeatFluxWattsPerSquareMeter = 4.35,
        .mantleToCrustHeatFluxWattsPerSquareMeter = -0.00045,
    };
    const SecularThermalCellState moltenSurfaceCell{
        .mantlePotentialTemperatureKelvin = 2'500.0,
        .surfaceTemperatureKelvin = 2'100.0,
        .mantleMeltFraction = 1.0,
        .geothermalHeatFluxWattsPerSquareMeter = 1'500.0,
        .mantleToCrustHeatFluxWattsPerSquareMeter = 1'500.0,
    };
    const double solidMantleQuench = evaluateQuenchColumn(solidMantleZeroMeltCell, 0.0, 9.80665, 1.0e6 * secondsPerYear,
                                                          1, true, productTemperature, enthalpyDrift);
    const double incipientMeltQuench = evaluateQuenchColumn(incipientMeltCell, 0.0, 9.80665, 100.0 * secondsPerYear, 1,
                                                            true, productTemperature, enthalpyDrift);
    const double downwardInterfaceQuench = evaluateQuenchColumn(
        downwardInterfaceFluxCell, 0.0, 9.80665, 1'000.0 * secondsPerYear, 1, true, productTemperature, enthalpyDrift);
    const double moltenSurfaceQuench = evaluateQuenchColumn(moltenSurfaceCell, 0.0, 9.80665, 10.0e6 * secondsPerYear, 1,
                                                            true, productTemperature, enthalpyDrift);

    requireSimulationCondition(
        failureCount,
        zeroStepThickness == 0.0 && oneSecondThickness > 0.0 && oneSecondThickness < 1.0e-4 &&
            hundredYearThickness > 0.1 && hundredYearThickness < 100.0 && oneMillionYearSingle > 1'000.0 &&
            oneMillionYearSingle <= modernMidOceanRidgeCrustThicknessMeters + 1.0e-6 &&
            solidProductEnthalpyDrift < 1.0e-14 && semigroupRelativeDifference < 1.0e-12 &&
            std::abs(saturatedHugeStepThickness - std::min(modernMidOceanRidgeCrustThicknessMeters,
                                                           (oceanicBasaltThermalConductivityWattsPerMeterKelvin *
                                                            (mantleEffectiveSolidusTemperatureKelvin - 300.0)) /
                                                               partialMeltFlux)) < 1.0 &&
            std::abs(zeroGravityQuenchMeters - expectedZeroGravityQuenchMeters) < 1.0e-6 &&
            computeMantleMeltFraction(zeroGravityProductTemperature) == 0.0 && zeroGravityDrift < 1.0e-14 &&
            solidMantleQuench == 0.0 && incipientMeltQuench > 0.0 && incipientMeltQuench < 20.0 &&
            downwardInterfaceQuench == 0.0 && moltenSurfaceQuench == 0.0,
        "Stefan quench requires local liquid melt (0 at phi_m = 0, smooth onset above solidus), obeys upward "
        "mantle-to-crust interface heat flux cap, produces solid basalt (phi_crust = 0), and saturates at DBL_MAX");

    // 2. Continuous C^0 transition across phi_crust = 0.40 + pre-existing crust age preservation + stateless lockup.
    CrustCellState tenKilometerCrust{};
    tenKilometerCrust.crustThicknessMeters = 10'000.0;
    tenKilometerCrust.crustMeanTemperatureKelvin = 2'079.0;
    const double justBelowLockupSolidMeters = computeSolidCrustThicknessMeters(tenKilometerCrust);
    tenKilometerCrust.crustMeanTemperatureKelvin = 2'080.0;
    const double justAboveLockupSolidMeters = computeSolidCrustThicknessMeters(tenKilometerCrust);

    double availableMantleNearLockup = mantleTotalMassKilograms;
    double nearLockupBasalt = 500.0 * oceanicBasaltDensityKilogramsPerCubicMeter * cellArea;
    double dummyEnthalpy = 0.0;
    double dummyRadiogenic = 0.0;
    double dummyUpperMass = baseUpperMass * cellArea;
    double dummyUpperEnthalpy = 0.0;
    double dummyUpperRadiogenic = 0.0;
    const double nearLockupQuenchKilograms = applyLocalSurfaceQuenchSolidification(
        coolingMagmaCell, 2'079.0, 9.80665, cellArea, inverseArea, 100'000.0 * secondsPerYear, false,
        availableMantleNearLockup, nearLockupBasalt, 0.0, 0.0, dummyEnthalpy, dummyRadiogenic, dummyUpperMass,
        dummyUpperEnthalpy, dummyUpperRadiogenic);
    const double nearLockupAddedMeters =
        (nearLockupQuenchKilograms * inverseArea) / oceanicBasaltDensityKilogramsPerCubicMeter;

    auto agedCrust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
    const double initialTwoKilometerMass = 2'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    double initialExtractedMass = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < grid->totalCellCount; ++cellIndex) {
        auto& cell = agedCrust.cells[cellIndex];
        cell.oceanicBasaltMassPerSquareMeter = initialTwoKilometerMass;
        cell.lithosphereAgeSeconds = 50.0e6 * secondsPerYear;
        cell.plateThermalAgeSeconds = 50.0e6 * secondsPerYear;
        refreshDerivedCrustCellProperties(cell);
        initialExtractedMass += initialTwoKilometerMass * grid->cellAreasSquareMeters[cellIndex];
    }
    agedCrust.massLedger.currentMantleMassKilograms -= initialExtractedMass;
    agedCrust.massLedger.totalOceanicBasaltMassKilograms = initialExtractedMass;
    std::vector<SecularThermalCellState> uniformCoolingMagma(grid->totalCellCount, coolingMagmaCell);
    auto stagnantPlates = tectonicPlates::initializeTectonicPlatePlanetState(*grid);
    const bool agedQuenchSucceeded =
        advanceCrustEvolutionPlanetState(*grid, uniformCoolingMagma, stagnantPlates, 1'950.0, 9.80665, true,
                                         1.0e6 * secondsPerYear, 60.0e6 * secondsPerYear, agedCrust);

    const bool diagnosticLockupStateless =
        !isPlanetarySurfaceLockedUp(0.41, 0.0, 0.0) && isPlanetarySurfaceLockedUp(0.40, 0.0, 0.0) &&
        isPlanetarySurfaceLockedUp(0.55, 5'000.0, 1'000.0) && !isPlanetarySurfaceLockedUp(0.55, 5'000.0, 2'200.0) &&
        !isPlanetarySurfaceLockedUp(0.55, 500.0, 1'000.0);
    const SecularThermalConfiguration coarseConfiguration{.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel};
    auto firstState = initializeSecularThermalPlanet(coarseConfiguration);
    auto secondState = initializeSecularThermalPlanet(coarseConfiguration);
    secondState.isMagmaOceanLockedUp = true;
    secondState.magmaOceanLockupAgeYears = 123.0;
    const bool firstAdvanced = advanceSecularThermalPlanet(firstState, 2.0e6 * secondsPerYear);
    const bool secondAdvanced = advanceSecularThermalPlanet(secondState, 2.0e6 * secondsPerYear);
    secondState.magmaOceanLockupAgeYears = firstState.magmaOceanLockupAgeYears;
    const bool diagnosticZeroFeedback =
        firstAdvanced && secondAdvanced && areSecularStatesBitIdentical(firstState, secondState);

    requireSimulationCondition(
        failureCount,
        justBelowLockupSolidMeters > 0.0 && justBelowLockupSolidMeters < 100.0 && justAboveLockupSolidMeters == 0.0 &&
            nearLockupAddedMeters > 0.0 && nearLockupAddedMeters < 50.0 && agedQuenchSucceeded &&
            agedCrust.cells[0U].crustThicknessMeters > 2'500.0 &&
            agedCrust.cells[0U].lithosphereAgeSeconds >= 10.0e6 * secondsPerYear &&
            agedCrust.cells[0U].plateThermalAgeSeconds >= 50.9e6 * secondsPerYear && diagnosticLockupStateless &&
            diagnosticZeroFeedback,
        "Solid crust thickness and quench growth vanish continuously at phi_crust -> 0.40, quench preserves crust "
        "age, and isMagmaOceanLockedUp / magmaOceanLockupAgeYears have strictly zero physics feedback");

    // 3. Post-transport upper-mantle solidus crossing in both directions (Codex Pass 3 P1) + hotspot plume volcanism
    //    governed by local lithospheric coherence rather than 2.2% plate-area segmentation filtering (Pass 3 P2).
    const auto runPostTransportDonorCheck = [&](double startMantleTemperatureKelvin, double donorMassPerSquareMeter,
                                                double returnMassPerSquareMeter, double returnTemperatureKelvin,
                                                double returnRadiogenicRatio, double& extractedRadiogenicRatioOutput) {
        auto testCrust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
        const double startMelt = computeMantleMeltFraction(startMantleTemperatureKelvin);
        const double startFlux =
            computeMantleGeothermalHeatFluxWattsPerSquareMeter(startMantleTemperatureKelvin, 300.0, startMelt, 9.80665);
        std::vector<SecularThermalCellState> testThermal(
            grid->totalCellCount, SecularThermalCellState{
                                      .mantlePotentialTemperatureKelvin = startMantleTemperatureKelvin,
                                      .surfaceTemperatureKelvin = 300.0,
                                      .mantleMeltFraction = startMelt,
                                      .geothermalHeatFluxWattsPerSquareMeter = startFlux,
                                      .mantleToCrustHeatFluxWattsPerSquareMeter = startFlux,
                                  });
        std::vector<double> upperMasses(grid->totalCellCount, donorMassPerSquareMeter);
        std::vector<double> upperEnthalpies(
            grid->totalCellCount,
            computeMantleColumnEnthalpyJoulesPerSquareMeter(startMantleTemperatureKelvin, donorMassPerSquareMeter));
        std::vector<double> upperRadiogenic(grid->totalCellCount, donorMassPerSquareMeter);
        std::vector<double> lowerRadiogenic(grid->totalCellCount, baseUpperMass);
        MantleCrustThermalCoupling testCoupling{
            .lowerMantleColumnMassKilogramsPerSquareMeter = baseUpperMass,
            .instantaneousRadiogenicPowerWattsPerKilogram = 0.0,
            .upperMantleColumnMassesKilogramsPerSquareMeter = upperMasses,
            .upperMantleEnthalpiesJoulesPerSquareMeter = upperEnthalpies,
            .upperMantleRadiogenicMassesPerSquareMeter = upperRadiogenic,
            .lowerMantleRadiogenicMassesPerSquareMeter = lowerRadiogenic,
        };
        CrustSubcycleWorkspace testWorkspace{};
        prepareCrustSubcycleWorkspace(testWorkspace, grid->totalCellCount);
        testWorkspace.upperSpecificEnthalpy.assign(grid->totalCellCount, upperEnthalpies[0U] / donorMassPerSquareMeter);
        testWorkspace.upperSpecificRadiogenic.assign(grid->totalCellCount, 1.0);
        testWorkspace.remainingUpperRadiogenicBudgetKilograms.assign(grid->totalCellCount,
                                                                     donorMassPerSquareMeter * cellArea);
        const double returnMassKilograms = returnMassPerSquareMeter * cellArea;
        testWorkspace.upperMantleMassDeltaKilograms[0U] = returnMassKilograms;
        testWorkspace.upperMantleEnthalpyDeltaJoules[0U] =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(returnTemperatureKelvin, returnMassPerSquareMeter) *
            cellArea;
        testWorkspace.upperMantleRadiogenicDeltaKilograms[0U] = returnMassKilograms * returnRadiogenicRatio;
        const CrustTransportDeltas testDeltas = makeCrustTransportDeltas(testWorkspace);
        CrustSubcycleRates testRates{};
        auto testAccumulators =
            prepareCrustStepRateAccumulators(testWorkspace, grid->totalCellCount, grid->edges.size());
        double testAvailableMantle = mantleTotalMassKilograms;
        const bool stepSucceeded = applyCrustLocalProcessesAndFinalize(
            *grid, testThermal, testDeltas, 9.80665, 100'000.0 * secondsPerYear, 100'000.0 * secondsPerYear,
            testAvailableMantle, testCrust, &testCoupling, testRates, testAccumulators);
        const double createdBasalt = testCrust.cells[0U].oceanicBasaltMassPerSquareMeter;
        extractedRadiogenicRatioOutput =
            createdBasalt > 0.0 ? (testCrust.cells[0U].oceanicBasaltRadiogenicMassPerSquareMeter / createdBasalt) : 0.0;
        return stepSucceeded ? createdBasalt : -1.0;
    };
    double cooledDonorRatio = 0.0;
    const double cooledBelowSolidusBasalt =
        runPostTransportDonorCheck(1'830.0, 1'000.0, 20.0, 1'000.0, 1.0, cooledDonorRatio);
    double warmedDonorRatio = 0.0;
    const double warmedAboveSolidusBasalt =
        runPostTransportDonorCheck(1'814.0, 1'000.0, 200.0, 2'100.0, 7.0, warmedDonorRatio);
    const double expectedWarmedRatio = (1'000.0 * 1.0 + 200.0 * 7.0) / 1'200.0;

    auto hotspotThermal = uniformCoolingMagma;
    for (auto& thermalCell : hotspotThermal) {
        thermalCell.mantlePotentialTemperatureKelvin = 1'650.0;
        thermalCell.mantleMeltFraction = 0.0;
        thermalCell.geothermalHeatFluxWattsPerSquareMeter = 0.085;
        thermalCell.mantleToCrustHeatFluxWattsPerSquareMeter = 0.085;
        thermalCell.thermalLithosphereThicknessMeters = 0.0;
    }
    hotspotThermal[0U].mantlePotentialTemperatureKelvin = 1'780.0;
    hotspotThermal[0U].mantleUpwellingVelocityMetersPerSecond = 0.08 / secondsPerYear;
    hotspotThermal[0U].thermalLithosphereThicknessMeters = 10'000.0;
    auto subAreaIslandPlates = tectonicPlates::initializeTectonicPlatePlanetState(*grid);
    auto fullPlatePlates = tectonicPlates::initializeTectonicPlatePlanetState(*grid);
    for (auto& cellPlate : fullPlatePlates.cells) {
        cellPlate.plateIdentifier = 1U;
    }
    fullPlatePlates.activePlateCount = 1U;
    auto subAreaIslandCrust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
    auto fullPlateCrust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
    const bool subAreaHotspotSucceeded =
        advanceCrustEvolutionPlanetState(*grid, hotspotThermal, subAreaIslandPlates, 1'650.0, 9.80665, true,
                                         1.0e6 * secondsPerYear, 1.0e6 * secondsPerYear, subAreaIslandCrust);
    const bool fullPlateHotspotSucceeded =
        advanceCrustEvolutionPlanetState(*grid, hotspotThermal, fullPlatePlates, 1'650.0, 9.80665, true,
                                         1.0e6 * secondsPerYear, 1.0e6 * secondsPerYear, fullPlateCrust);
    auto thickSolidLidHotspotCrust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
    const double twentyFiveKilometerBasalt = 25'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    thickSolidLidHotspotCrust.cells[0U].oceanicBasaltMassPerSquareMeter = twentyFiveKilometerBasalt;
    thickSolidLidHotspotCrust.cells[0U].plateThermalAgeSeconds = 50.0e6 * secondsPerYear;
    thickSolidLidHotspotCrust.cells[0U].lithosphereAgeSeconds = 50.0e6 * secondsPerYear;
    refreshDerivedCrustCellProperties(thickSolidLidHotspotCrust.cells[0U]);
    thickSolidLidHotspotCrust.massLedger.currentMantleMassKilograms -= twentyFiveKilometerBasalt * cellArea;
    thickSolidLidHotspotCrust.massLedger.totalOceanicBasaltMassKilograms = twentyFiveKilometerBasalt * cellArea;
    const bool thinSolidLidHotspotStronger =
        advanceCrustEvolutionPlanetState(*grid, hotspotThermal, fullPlatePlates, 1'650.0, 9.80665, true,
                                         1.0e6 * secondsPerYear, 51.0e6 * secondsPerYear, thickSolidLidHotspotCrust) &&
        fullPlateCrust.cells[0U].oceanicBasaltMassPerSquareMeter >
            (thickSolidLidHotspotCrust.cells[0U].oceanicBasaltMassPerSquareMeter - twentyFiveKilometerBasalt);
    hotspotThermal[0U].surfaceTemperatureKelvin = 2'150.0;
    auto moltenHotspotCrust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
    const bool moltenHotspotZero =
        advanceCrustEvolutionPlanetState(*grid, hotspotThermal, fullPlatePlates, 1'650.0, 9.80665, true,
                                         1.0e6 * secondsPerYear, 1.0e6 * secondsPerYear, moltenHotspotCrust) &&
        moltenHotspotCrust.cells[0U].oceanicBasaltMassPerSquareMeter == 0.0;

    // 4. Hotspot decompression volcanism obeys live post-transport donor temperature across lid-base decompression
    //    onset T_onset(P_lid) (Hirschmann 2000) in both directions, AND live post-transport crust rheological lockup
    //    (phi_crust = 0.40) without an artificial 5 km cutoff.
    const auto runHotspotDonorCrossing = [&](double startTemperatureKelvin, double returnMassPerSquareMeter,
                                             double returnTemperatureKelvin) {
        auto hotspotTestCrust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
        const double sevenKilometerMass = 7'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
        hotspotTestCrust.cells[0U].oceanicBasaltMassPerSquareMeter = sevenKilometerMass;
        hotspotTestCrust.cells[0U].crustColumnEnthalpyJoulesPerSquareMeter =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(700.0, sevenKilometerMass);
        hotspotTestCrust.cells[0U].oceanicBasaltRadiogenicMassPerSquareMeter = sevenKilometerMass;
        hotspotTestCrust.cells[0U].plateThermalAgeSeconds = 50.0e6 * secondsPerYear;
        refreshDerivedCrustCellProperties(hotspotTestCrust.cells[0U]);
        refreshCrustTemperatureAndRadiogenicFlux(hotspotTestCrust.cells[0U], 0.0);
        std::vector<SecularThermalCellState> testThermal(grid->totalCellCount,
                                                         SecularThermalCellState{
                                                             .mantlePotentialTemperatureKelvin = 1'500.0,
                                                             .surfaceTemperatureKelvin = 300.0,
                                                             .mantleMeltFraction = 0.0,
                                                             .geothermalHeatFluxWattsPerSquareMeter = 0.085,
                                                             .mantleToCrustHeatFluxWattsPerSquareMeter = 0.085,
                                                             .thermalLithosphereThicknessMeters = 10'000.0,
                                                         });
        testThermal[0U].mantlePotentialTemperatureKelvin = startTemperatureKelvin;
        testThermal[0U].mantleUpwellingVelocityMetersPerSecond = 0.08 / secondsPerYear;
        constexpr double donorMassPerSquareMeter = 1.0e6;
        std::vector<double> upperMasses(grid->totalCellCount, donorMassPerSquareMeter);
        std::vector<double> upperEnthalpies(
            grid->totalCellCount, computeMantleColumnEnthalpyJoulesPerSquareMeter(1'500.0, donorMassPerSquareMeter));
        upperEnthalpies[0U] =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(startTemperatureKelvin, donorMassPerSquareMeter);
        std::vector<double> upperRadiogenic(grid->totalCellCount, donorMassPerSquareMeter);
        std::vector<double> lowerRadiogenic(grid->totalCellCount, baseUpperMass);
        MantleCrustThermalCoupling testCoupling{
            .lowerMantleColumnMassKilogramsPerSquareMeter = baseUpperMass,
            .instantaneousRadiogenicPowerWattsPerKilogram = 0.0,
            .upperMantleColumnMassesKilogramsPerSquareMeter = upperMasses,
            .upperMantleEnthalpiesJoulesPerSquareMeter = upperEnthalpies,
            .upperMantleRadiogenicMassesPerSquareMeter = upperRadiogenic,
            .lowerMantleRadiogenicMassesPerSquareMeter = lowerRadiogenic,
        };
        CrustSubcycleWorkspace testWorkspace{};
        prepareCrustSubcycleWorkspace(testWorkspace, grid->totalCellCount);
        testWorkspace.upperSpecificEnthalpy.assign(grid->totalCellCount, upperEnthalpies[0U] / donorMassPerSquareMeter);
        testWorkspace.upperSpecificRadiogenic.assign(grid->totalCellCount, 1.0);
        testWorkspace.remainingUpperRadiogenicBudgetKilograms.assign(grid->totalCellCount,
                                                                     donorMassPerSquareMeter * cellArea);
        testWorkspace.upperMantleMassDeltaKilograms[0U] = returnMassPerSquareMeter * cellArea;
        testWorkspace.upperMantleEnthalpyDeltaJoules[0U] =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(returnTemperatureKelvin, returnMassPerSquareMeter) *
            cellArea;
        testWorkspace.upperMantleRadiogenicDeltaKilograms[0U] = returnMassPerSquareMeter * cellArea;
        const CrustTransportDeltas testDeltas = makeCrustTransportDeltas(testWorkspace);
        CrustSubcycleRates testRates{};
        auto testAccumulators =
            prepareCrustStepRateAccumulators(testWorkspace, grid->totalCellCount, grid->edges.size());
        double testAvailableMantle = mantleTotalMassKilograms;
        const bool stepSucceeded = applyCrustLocalProcessesAndFinalize(
            *grid, testThermal, testDeltas, 9.80665, 100'000.0 * secondsPerYear, 100'000.0 * secondsPerYear,
            testAvailableMantle, hotspotTestCrust, &testCoupling, testRates, testAccumulators);
        return stepSucceeded ? testAccumulators.cellHotspotAddedKilograms[0U] : -1.0;
    };
    // At 7 km basalt + 50 Myr plate (~71.1 km -> 2.28 GPa), lid-base decompression onset is ~1,671.3 K.
    const double unperturbedAboveDecompressionBasalt = runHotspotDonorCrossing(1'685.0, 0.0, 1'000.0);
    const double cooledBelowDecompressionBasalt = runHotspotDonorCrossing(1'685.0, 50'000.0, 1'000.0);
    const double warmedAboveDecompressionBasalt = runHotspotDonorCrossing(1'665.0, 100'000.0, 1'950.0);

    const auto runHotspotSubstrateLockupCrossing = [&](double startThicknessMeters, double startCrustTemperatureKelvin,
                                                       double inflowThicknessMeters, double inflowTemperatureKelvin) {
        auto liveCrust = initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
        const double startMass = startThicknessMeters * oceanicBasaltDensityKilogramsPerCubicMeter;
        liveCrust.cells[0U].oceanicBasaltMassPerSquareMeter = startMass;
        liveCrust.cells[0U].crustColumnEnthalpyJoulesPerSquareMeter =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(startCrustTemperatureKelvin, startMass);
        liveCrust.cells[0U].oceanicBasaltRadiogenicMassPerSquareMeter = startMass;
        refreshDerivedCrustCellProperties(liveCrust.cells[0U]);
        refreshCrustTemperatureAndRadiogenicFlux(liveCrust.cells[0U], 0.0);
        // Partially solid 1,900 K upwelling mantle (phi = 0.049 < 0.40) with surface at 1,850 K (> 1,820 K solidus)
        // disables Stefan quench while keeping T_m > T_s, isolating pure hotspot eruption vs live post-transport
        // crust liquefaction across phi_crust = 0.40 (~2,080 K).
        const double hotMantleMelt = computeMantleMeltFraction(1'900.0);
        std::vector<SecularThermalCellState> hotThermal(grid->totalCellCount,
                                                        SecularThermalCellState{
                                                            .mantlePotentialTemperatureKelvin = 1'900.0,
                                                            .surfaceTemperatureKelvin = 1'850.0,
                                                            .mantleMeltFraction = hotMantleMelt,
                                                            .geothermalHeatFluxWattsPerSquareMeter = 100.0,
                                                            .mantleToCrustHeatFluxWattsPerSquareMeter = 100.0,
                                                            .thermalLithosphereThicknessMeters = 5'000.0,
                                                        });
        hotThermal[0U].mantleUpwellingVelocityMetersPerSecond = 0.08 / secondsPerYear;
        std::vector<double> upperMasses(grid->totalCellCount, baseUpperMass);
        std::vector<double> upperEnthalpies(grid->totalCellCount,
                                            computeMantleColumnEnthalpyJoulesPerSquareMeter(1'900.0, baseUpperMass));
        std::vector<double> upperRadiogenic(grid->totalCellCount, baseUpperMass);
        std::vector<double> lowerRadiogenic(grid->totalCellCount, baseUpperMass);
        MantleCrustThermalCoupling liveCoupling{
            .lowerMantleColumnMassKilogramsPerSquareMeter = baseUpperMass,
            .instantaneousRadiogenicPowerWattsPerKilogram = 0.0,
            .upperMantleColumnMassesKilogramsPerSquareMeter = upperMasses,
            .upperMantleEnthalpiesJoulesPerSquareMeter = upperEnthalpies,
            .upperMantleRadiogenicMassesPerSquareMeter = upperRadiogenic,
            .lowerMantleRadiogenicMassesPerSquareMeter = lowerRadiogenic,
        };
        CrustSubcycleWorkspace liveWorkspace{};
        prepareCrustSubcycleWorkspace(liveWorkspace, grid->totalCellCount);
        liveWorkspace.upperSpecificEnthalpy.assign(grid->totalCellCount, upperEnthalpies[0U] / baseUpperMass);
        liveWorkspace.upperSpecificRadiogenic.assign(grid->totalCellCount, 1.0);
        liveWorkspace.remainingUpperRadiogenicBudgetKilograms.assign(grid->totalCellCount, baseUpperMass * cellArea);
        const double inflowMassPerSquareMeter = inflowThicknessMeters * oceanicBasaltDensityKilogramsPerCubicMeter;
        liveWorkspace.basaltDeltaKilograms[0U] = inflowMassPerSquareMeter * cellArea;
        liveWorkspace.crustEnthalpyDeltaJoules[0U] =
            computeMantleColumnEnthalpyJoulesPerSquareMeter(inflowTemperatureKelvin, inflowMassPerSquareMeter) *
            cellArea;
        liveWorkspace.basaltRadiogenicDeltaKilograms[0U] = inflowMassPerSquareMeter * cellArea;
        const CrustTransportDeltas liveDeltas = makeCrustTransportDeltas(liveWorkspace);
        CrustSubcycleRates liveRates{};
        auto liveAccumulators =
            prepareCrustStepRateAccumulators(liveWorkspace, grid->totalCellCount, grid->edges.size());
        double liveAvailableMantle = mantleTotalMassKilograms;
        const bool stepSucceeded = applyCrustLocalProcessesAndFinalize(
            *grid, hotThermal, liveDeltas, 9.80665, 100.0 * secondsPerYear, 100.0 * secondsPerYear, liveAvailableMantle,
            liveCrust, &liveCoupling, liveRates, liveAccumulators);
        return stepSucceeded ? liveAccumulators.cellHotspotAddedKilograms[0U] : -1.0;
    };
    const double solidThinCrustPositiveControl = runHotspotSubstrateLockupCrossing(2'000.0, 1'850.0, 0.0, 2'400.0);
    const double hotInflowLiquefiedSubstrate = runHotspotSubstrateLockupCrossing(2'000.0, 1'850.0, 1'500.0, 2'400.0);
    const double moltenSubstrateNegativeControl = runHotspotSubstrateLockupCrossing(2'000.0, 2'150.0, 0.0, 1'000.0);
    const double coldInflowSolidifiedSubstrate = runHotspotSubstrateLockupCrossing(2'000.0, 2'150.0, 1'500.0, 1'000.0);

    requireSimulationCondition(
        failureCount,
        cooledBelowSolidusBasalt == 0.0 && warmedAboveSolidusBasalt > 0.0 &&
            std::abs(warmedDonorRatio - expectedWarmedRatio) < 1.0e-9 && subAreaHotspotSucceeded &&
            fullPlateHotspotSucceeded && subAreaIslandCrust.cells[0U].oceanicBasaltMassPerSquareMeter > 0.0 &&
            subAreaIslandCrust.cells[0U].oceanicBasaltMassPerSquareMeter ==
                fullPlateCrust.cells[0U].oceanicBasaltMassPerSquareMeter &&
            thinSolidLidHotspotStronger && moltenHotspotZero && unperturbedAboveDecompressionBasalt > 0.0 &&
            cooledBelowDecompressionBasalt == 0.0 && warmedAboveDecompressionBasalt > 0.0 &&
            solidThinCrustPositiveControl > 0.0 && hotInflowLiquefiedSubstrate == 0.0 &&
            moltenSubstrateNegativeControl == 0.0 && coldInflowSolidifiedSubstrate > 0.0,
        "Post-transport donor solidus/decompression and live substrate lockup crossings govern quench & hotspot "
        "volcanism in both directions independent of plate-area filtering");
}

} // namespace derivean::simulation::test
