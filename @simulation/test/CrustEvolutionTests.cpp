#include "CrustAnatexisCouplingUnitTests.hpp"
#include "CrustAnatexisUnitTests.hpp"
#include "CrustBasalRemeltingUnitTests.hpp"
#include "CrustEvolutionPhysicsUnitTests.hpp"
#include "CrustEvolutionUnitTests.hpp"
#include "HotspotVolcanismEdgeUnitTests.hpp"
#include "HotspotVolcanismUnitTests.hpp"
#include "LocalCrustPhaseCouplingUnitTests.hpp"
#include "LocalQuenchAndRemeltingUnitTests.hpp"
#include "SecularThermalTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <thread>

namespace derivean::simulation::test {
namespace {

void verifyCrustPhysicsUnitLaws(int& failureCount) {
    using namespace crustEvolution;
    constexpr double secondsPerYear = chronology::secondsPerJulianYear;

    // 1. McKenzie & Bickle (1988) / Herzberg et al. (2007, 2010) / White et al. (1992) ridge decompression melting.
    const double coldRidge = computeRidgeDecompressionCrustThicknessMeters(1'400.0);
    const double modernRidge = computeRidgeDecompressionCrustThicknessMeters(1'623.0);
    const double archeanRidge = computeRidgeDecompressionCrustThicknessMeters(1'800.0);
    requireSimulationCondition(failureCount, coldRidge == 0.0,
                               "Mantle cooler than 1,423 K melt-onset cutoff produces zero decompression ridge crust");
    requireSimulationNear(failureCount, "Ridge basalt, mantle 1623 K (Herzberg et al. 2007)", modernRidge, 7'000.0, 1.0,
                          "m");
    requireSimulationCondition(failureCount, archeanRidge >= 15'000.0 && archeanRidge <= 24'000.0,
                               "Hot 1,800 K Archean mantle yields thick 15-24 km mafic oceanic crust");

    // 2. Cloos (1993) oceanic age buoyancy crossover vs permanent continental buoyancy + Schellart (2004) slab pull.
    CrustCellState youngOcean{};
    youngOcean.oceanicBasaltMassPerSquareMeter = 7'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    youngOcean.lithosphereAgeSeconds = 1.0e6 * secondsPerYear;
    youngOcean.plateThermalAgeSeconds = 1.0e6 * secondsPerYear;
    refreshDerivedCrustCellProperties(youngOcean);

    CrustCellState matureOcean = youngOcean;
    matureOcean.lithosphereAgeSeconds = 80.0e6 * secondsPerYear;
    matureOcean.plateThermalAgeSeconds = 80.0e6 * secondsPerYear;

    CrustCellState continentalCraton{};
    continentalCraton.continentalFelsicMassPerSquareMeter = 35'000.0 * continentalFelsicDensityKilogramsPerCubicMeter;
    continentalCraton.lithosphereAgeSeconds = 2'000.0e6 * secondsPerYear;
    continentalCraton.plateThermalAgeSeconds = 2'000.0e6 * secondsPerYear;
    refreshDerivedCrustCellProperties(continentalCraton);

    const double youngBuoyancy = computeColumnSubductionBuoyancyKilogramsPerSquareMeter(youngOcean, 1'600.0, 288.0);
    const double matureBuoyancy = computeColumnSubductionBuoyancyKilogramsPerSquareMeter(matureOcean, 1'600.0, 288.0);
    const double cratonBuoyancy =
        computeColumnSubductionBuoyancyKilogramsPerSquareMeter(continentalCraton, 1'600.0, 288.0);
    const double matureSlabPull = computeSlabPullForcePerMeterNewtons(matureBuoyancy, 9.80665);
    const double zeroGravitySlabPull = computeSlabPullForcePerMeterNewtons(matureBuoyancy, 0.0);

    requireSimulationCondition(failureCount, youngBuoyancy < 0.0 && matureBuoyancy > 0.0,
                               "Young 1 Myr oceanic ridge is buoyant while mature 80 Myr oceanic plate is negatively "
                               "buoyant (Cloos 1993)");
    requireSimulationCondition(failureCount, cratonBuoyancy < -1.0e7,
                               "35 km granitic continental craton remains strongly positively buoyant and resists "
                               "subduction");
    requireSimulationCondition(failureCount,
                               matureSlabPull >= 2.0e12 && matureSlabPull <= 8.0e12 && zeroGravitySlabPull == 0.0,
                               "80 Myr slab pull lies in Earth 2-8 TN/m range (Schellart 2004; Conrad & "
                               "Lithgow-Bertelloni 2002) and vanishes at zero gravity");

    // 3. Exact Stokes zero-divergence rigid-plate advection preserves uniform crust thickness and total mass.
    const auto unitGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, 6'371'000.0);
    tectonicPlates::TectonicPlatePlanetState rigidPlate{};
    rigidPlate.cells.resize(unitGrid->totalCellCount);
    rigidPlate.edges.resize(unitGrid->edges.size());
    for (auto& cell : rigidPlate.cells) {
        cell.plateIdentifier = 1U;
    }
    rigidPlate.plates.push_back(tectonicPlates::TectonicPlateRecord{
        .plateIdentifier = 1U,
        .cellCount = unitGrid->totalCellCount,
        .areaSquareMeters = unitGrid->totalSurfaceAreaSquareMeters,
        .areaFraction = 1.0,
        .eulerPoleAngularVelocityRadiansPerSecond = {0.0, 3.0e-16, 1.5e-16},
    });
    rigidPlate.activePlateCount = 1U;
    rigidPlate.maximumPlateSpeedMetersPerSecond = 0.05 / secondsPerYear;
    std::vector<secularThermal::SecularThermalCellState> coldThermal(unitGrid->totalCellCount);
    for (auto& thermal : coldThermal) {
        thermal.mantlePotentialTemperatureKelvin = 1'500.0;
        thermal.surfaceTemperatureKelvin = 288.0;
    }

    auto rigidCrust = initializeCrustPlanetState(*unitGrid, secularThermal::mantleTotalMassKilograms);
    const double initialColumnMass = 8'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    double extractedMass = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < unitGrid->totalCellCount; ++cellIndex) {
        rigidCrust.cells[cellIndex].oceanicBasaltMassPerSquareMeter = initialColumnMass;
        rigidCrust.cells[cellIndex].lithosphereAgeSeconds = 20.0e6 * secondsPerYear;
        rigidCrust.cells[cellIndex].plateThermalAgeSeconds = 20.0e6 * secondsPerYear;
        refreshDerivedCrustCellProperties(rigidCrust.cells[cellIndex]);
        extractedMass += initialColumnMass * unitGrid->cellAreasSquareMeters[cellIndex];
    }
    rigidCrust.massLedger.currentMantleMassKilograms -= extractedMass;
    rigidCrust.massLedger.totalOceanicBasaltMassKilograms = extractedMass;

    const bool rotated = advanceCrustEvolutionPlanetState(*unitGrid, coldThermal, rigidPlate, 1'500.0, 9.80665, true,
                                                          5.0e6 * secondsPerYear, 25.0e6 * secondsPerYear, rigidCrust);
    double maximumThicknessDrift = 0.0;
    for (const auto& cell : rigidCrust.cells) {
        maximumThicknessDrift = std::max(maximumThicknessDrift, std::abs(cell.crustThicknessMeters - 8'000.0));
    }
    requireSimulationCondition(
        failureCount,
        rotated && maximumThicknessDrift < 1.0e-8 &&
            std::abs(rigidCrust.massLedger.relativeMassBalanceResidual) < 1.0e-13,
        "Exact Stokes rigid-plate rotation preserves uniform 8.0 km crust thickness (<1e-8 m) and total silicate mass "
        "(<1e-13)");
}

void verifyFullPlanetaryCrustEvolution(int& failureCount) {
    using namespace secularThermal;
    using namespace crustEvolution;
    constexpr double secondsPerYear = chronology::secondsPerJulianYear;

    SecularThermalConfiguration configuration{};
    configuration.impactSeed = defaultPlanetImpactSeed;
    configuration.subdivisionLevel = sphere::standardPlanetarySubdivisionLevel;

    // Overlap independent determinism and zero-gravity checks with the full 4.568 Gyr run.
    bool determinismPassed = false;
    bool zeroGravityPassed = false;
    std::jthread auxiliaryThread([&] {
        auto replay = initializeSecularThermalPlanet(configuration);
        const bool replaySucceeded = advanceSecularThermalPlanet(replay, 20.0e6 * secondsPerYear);
        auto direct = initializeSecularThermalPlanet(configuration);
        const bool directSucceeded = advanceSecularThermalPlanet(direct, 20.0e6 * secondsPerYear);
        determinismPassed = replaySucceeded && directSucceeded && areSecularStatesBitIdentical(replay, direct);

        SecularThermalConfiguration zeroGravityConfiguration = configuration;
        zeroGravityConfiguration.surfaceGravityMetersPerSecondSquared = 0.0;
        auto zeroGravityState = initializeSecularThermalPlanet(zeroGravityConfiguration);
        const bool zeroGravitySucceeded = advanceSecularThermalPlanet(zeroGravityState, 100.0e6 * secondsPerYear);
        zeroGravityPassed = zeroGravitySucceeded && zeroGravityState.crust.continentalAreaFraction == 0.0 &&
                            zeroGravityState.crust.meanSlabPullForcePerMeterNewtons == 0.0 &&
                            zeroGravityState.crust.massLedger.massBalanceWithinTolerance;
    });

    auto state = initializeSecularThermalPlanet(configuration);
    requireSimulationCondition(failureCount,
                               state.lastAdvanceSucceeded && state.crust.meanCrustThicknessMeters == 0.0 &&
                                   state.crust.continentalAreaFraction == 0.0,
                               "Year-0 molten magma ocean starts with zero solidified crust");

    constexpr std::array checkpointsMillionYears{0.5,   2.0,     20.0,    100.0,
                                                 500.0, 1'500.0, 3'000.0, chronology::planetGenerationYears * 1.0e-6};
    for (const double ageMillionYears : checkpointsMillionYears) {
        const bool stepSucceeded = advanceSecularThermalPlanet(state, ageMillionYears * 1.0e6 * secondsPerYear);
        const auto& crust = state.crust;
        char inputs[192];
        std::snprintf(
            inputs, sizeof(inputs),
            "Seed 42, L=4, expected a mass-conserving step to %.2f Myr, advanced=%d, relative mass error %.6g",
            ageMillionYears, stepSucceeded, crust.massLedger.relativeMassBalanceResidual);
        requireSimulationCondition(failureCount, stepSucceeded && crust.massLedger.massBalanceWithinTolerance, inputs);
        if (currentTest.verbose) {
            std::printf(
                "[crust-evolution] age=%6.1f Myr | cont=%5.1f%% | H_oc=%4.1f H_cont=%4.1f max=%4.1f km | "
                "T_c=%5.0f K | H_c=%4.2f/%4.2f TW | q_s=%5.1f q_m=%5.1f mW/m2 | F_sp=%.2f TN/m | "
                "drift=%.2e/%.2e\n",
                ageMillionYears, crust.continentalAreaFraction * 100.0, crust.meanOceanicCrustThicknessMeters * 1.0e-3,
                crust.meanContinentalCrustThicknessMeters * 1.0e-3, crust.maximumCrustThicknessMeters * 1.0e-3,
                state.meanCrustTemperatureKelvin, state.crustRadiogenicPowerWatts * 1.0e-12,
                state.mantleRadiogenicPowerWatts * 1.0e-12, state.meanGeothermalHeatFluxWattsPerSquareMeter * 1.0e3,
                state.meanMantleToCrustHeatFluxWattsPerSquareMeter * 1.0e3,
                crust.meanSlabPullForcePerMeterNewtons * 1.0e-12, crust.massLedger.relativeMassBalanceResidual,
                crust.massLedger.relativeRadiogenicBalanceResidual);
        }
    }

    const auto& finalCrust = state.crust;
    requireSimulationCondition(failureCount,
                               std::abs(finalCrust.massLedger.relativeMassBalanceResidual) < 1.0e-12 &&
                                   finalCrust.massLedger.accumulatedAbsoluteRelativeMassResidual < 1.0e-11,
                               "4.568 Gyr silicate mass balance closes to < 1e-12 cumulative and < 1e-11 L1 drift");
    requireSimulationNear(failureCount, "Radiogenic balance, seed 42, L=4, 4.568 Gyr",
                          state.radiogenicBalanceRelativeResidual, 0.0, 1.0e-12, "relative");

    const auto& finalIsostasy = state.isostasy;
    double hypsometricFractionSum = 0.0;
    for (const double fraction : finalIsostasy.hypsometricAreaFractions) {
        hypsometricFractionSum += fraction;
    }
    if (currentTest.verbose) {
        std::printf("[planetary-isostasy] L=4 @4.568Gyr: min=%+.0f m, oc=%+.0f m (mode=%+.0f m), "
                    "cont=%+.0f m (mode=%+.0f m), max=%+.0f m, moho=%.1f/%.1f km, mean=%.2e m\n",
                    finalIsostasy.minimumElevationMeters, finalIsostasy.meanOceanicElevationMeters,
                    finalIsostasy.oceanicModalElevationMeters, finalIsostasy.meanContinentalElevationMeters,
                    finalIsostasy.continentalModalElevationMeters, finalIsostasy.maximumElevationMeters,
                    finalIsostasy.meanMohoDepthMeters * 1.0e-3, finalIsostasy.maximumMohoDepthMeters * 1.0e-3,
                    finalIsostasy.meanElevationMeters);
    }
    requireSimulationNear(failureCount, "Area-weighted mean elevation, seed 42, L=4, 4.568 Gyr",
                          finalIsostasy.meanElevationMeters, 0.0, 1.0e-11, "m");
    requireSimulationNear(failureCount, "Hypsometric area, seed 42, L=4, 4.568 Gyr", hypsometricFractionSum, 1.0,
                          1.0e-12, "fraction");

    auxiliaryThread.join();
    requireSimulationCondition(
        failureCount, determinismPassed,
        "Seed 42, L=4, 20 Myr replay is bit-identical across mantle, crust, tectonics and isostasy");
    requireSimulationCondition(failureCount, zeroGravityPassed,
                               "Zero-gravity ablation sustains zero slab pull and zero continental subduction growth");
}

} // namespace

int runCrustEvolutionTests() {
    int failureCount = 0;
    verifyCrustPhysicsUnitLaws(failureCount);
    verifyCrustUnitAndTransportEdgeCases(failureCount);
    verifyCrustPhysicsRefinements(failureCount);
    verifyLocalStefanQuenchAndRemeltingUnitLaws(failureCount);
    verifyLocalCrustRemeltingAndCouplingEdgeCases(failureCount);
    verifyHotspotDecompressionVolcanismUnitLaws(failureCount);
    verifyHotspotVolcanismEdgeAndSaturationLaws(failureCount);
    verifyCrustAnatexisUnitLaws(failureCount);
    verifyCrustBasalRemeltingAndCoupledDelaminationLaws(failureCount);
    verifyCrustAnatexisCouplingAndTransportUnitLaws(failureCount);
    return failureCount;
}

int runCrustEvolutionTimelineTests() {
    int failureCount = 0;
    verifyFullPlanetaryCrustEvolution(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
