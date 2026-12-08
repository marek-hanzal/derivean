// A common near-solidus mantle fixture compares extraction and replenishment paths against the same melt and mass constraints (896 lines).
#include "interior/differentiation/DifferentiationChecks.hpp"

#include "interior/fixture/InteriorWarpFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "interior/mantle/fn/MantleThermalProperties.hpp"
#include "interior/lithosphere/fn/ComputeLithosphereProperties.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/type/PlanetState.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::interior::differentiation {

// 12. Regression (#95 review P2): Near-solidus equilibrium melt-supply limit (Katz et al. 2003 §2.1).
//     Verifies from exact solidus (1761.525 K, F = 0) through several small positive F values (including the
//     exact reviewer case 1761.525250 K / 6h step where F * M_source ~= 1.05 kg/m^2 < lid demand 4.13 kg/m^2)
//     that GPU crustal extraction never draws solid residue across single or subdivided steps (1x6h, 6x1h, 2x6h),
//     while new melting (temperature rise) and Rayleigh-Benard lower-mantle upwelling physically replenish supply.
bool verifyNearSolidusMeltSupply(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    constexpr double secondsPerHour = 3600.0;
    constexpr double sixHoursSeconds = 6.0 * secondsPerHour;
    constexpr double dryPeridotiteSolidusKelvin = 1761.525;
    constexpr double dryPeridotiteLherzoliteSpanKelvin = 227.425;
    constexpr double lherzoliteMeltingExponent = 1.5;
    constexpr double bulkPartitionCoefficient = 1.0 / 9.0; // Shaw (1970) Eq. (11)
    constexpr double primitiveSourceFelsicFraction = 0.10;

    auto evaluateIndependentNearSolidusKatzFraction = [&](double temperatureKelvin) -> double {
        if (temperatureKelvin <= dryPeridotiteSolidusKelvin) {
            return 0.0;
        }
        const double normalizedExcess =
            (temperatureKelvin - dryPeridotiteSolidusKelvin) / dryPeridotiteLherzoliteSpanKelvin;
        return std::pow(normalizedExcess, lherzoliteMeltingExponent);
    };
    auto evaluateIndependentNearSolidusShawFelsic = [&](double temperatureKelvin) -> double {
        const double meltFraction = evaluateIndependentNearSolidusKatzFraction(temperatureKelvin);
        return std::clamp(
            primitiveSourceFelsicFraction / (meltFraction + bulkPartitionCoefficient * (1.0 - meltFraction)),
            0.0,
            1.0
        );
    };

    struct NearSolidusLimitCase {
        std::uint32_t cellIndex;
        double initialTemperatureKelvin;
        bool expectZeroExtraction;
        bool expectMeltSupplyLimited;
    };
    constexpr std::size_t nearSolidusCaseCount = 7U;
    const NearSolidusLimitCase nearSolidusCases[nearSolidusCaseCount] = {
        {2000U, 1761.525000, true, false},   // exact solidus (F = 0, maxMelt = 0 kg/m^2)
        {3000U, 1761.525050, false, true},   // +0.05 mK above solidus (F ~= 1.03e-10, maxMelt ~= 0.094 kg/m^2)
        {4000U, 1761.525250, false, true},   // +0.25 mK reviewer case (F ~= 1.15e-9, maxMelt ~= 1.050 kg/m^2)
        {5000U, 1761.525500, false, true},   // +0.50 mK above solidus (F ~= 3.26e-9, maxMelt ~= 2.970 kg/m^2)
        {6000U, 1761.550000, false, false},  // +25 mK above solidus (F ~= 1.15e-6, maxMelt ~= 1050 kg/m^2)
        {7000U, 1762.000000, false, false},  // +0.475 K above solidus (F ~= 9.55e-5, maxMelt ~= 8.70e4 kg/m^2)
        {8000U, 1770.000000, false, false},  // +8.475 K above solidus (F ~= 7.19e-3, maxMelt ~= 6.55e6 kg/m^2)
    };

    auto buildNearSolidusWorld = [&](bool enableRayleighBenardUpwelling) {
        engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(95ULL);
        world.planetConfiguration.enableRadiativeCoolingToSpace = false;
        world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        world.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        world.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = true;
        world.planetConfiguration.interiorConfiguration.enableDifferentiationAndIsostasy = true;
        world.planetConfiguration.interiorConfiguration.upperMantleLateralDiffusivitySquareMetersPerSecond = 0.0;
        world.planetConfiguration.interiorConfiguration.lowerMantleLateralDiffusivitySquareMetersPerSecond = 0.0;
        world.planetConfiguration.interiorConfiguration.broadInhibitionDiffusivitySquareMetersPerSecond = 0.0;
        if (!enableRayleighBenardUpwelling) {
            world.planetConfiguration.interiorConfiguration.rayleighBenardPlumeConductanceWattsPerSquareMeterKelvin = 0.0;
        } else {
            // Keep Ra_loc supercritical at the cold 1761.525 K solidus (where Frank-Kamenetskii viscosity
            // is 5.36x higher than at the 1850 K reference) so lower-mantle upwelling activates cleanly.
            world.planetConfiguration.interiorConfiguration.mantleReferenceViscosityPascalSeconds *= 0.1;
        }
        world.initialPlanetState = planet::initializePlanetState(world.planetGrid, world.planetConfiguration);

        const auto& interiorConfiguration = world.planetConfiguration.interiorConfiguration;
        const auto primaryMaterial = world.initialPlanetState.primaryFluidMaterial;
        const double coldSpecificEnthalpy =
            material::computeSpecificEnthalpyEquivalentKelvin(400.0, primaryMaterial);
        const auto coldPhaseEquilibrium =
            material::equilibratePhaseFromEnthalpy(coldSpecificEnthalpy, primaryMaterial);

        for (std::size_t caseIndex = 0U; caseIndex < nearSolidusCaseCount; ++caseIndex) {
            const NearSolidusLimitCase& limitCase = nearSolidusCases[caseIndex];
            const std::uint32_t cellIndex = limitCase.cellIndex;
            const double fluidDepth = world.initialPlanetState.fluidDepthMeters[cellIndex];
            world.initialPlanetState.depthTemperatureProduct[cellIndex] = fluidDepth * coldSpecificEnthalpy;
            world.initialPlanetState.temperatureKelvin[cellIndex] = coldPhaseEquilibrium.temperatureKelvin;
            world.initialPlanetState.solidFraction[cellIndex] = coldPhaseEquilibrium.solidFraction;
            world.initialPlanetState.crustThicknessMeters[cellIndex] = 5.0;
            world.initialPlanetState.mantleTemperatureDeltaKelvin[cellIndex] =
                limitCase.initialTemperatureKelvin - interiorConfiguration.initialMantlePotentialTemperatureKelvin;
            world.initialPlanetState.chemicalCrustThicknessMeters[cellIndex] = 0.0;
            world.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex] = 0.0;
            world.initialPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex] = 0.0;
            world.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[cellIndex] = 0.0;
            world.initialPlanetState.crustFelsicFraction[cellIndex] = 0.0;
            world.initialPlanetState.crustBulkDensityKilogramsPerCubicMeter[cellIndex] =
                simulation::interior::computeCrustBulkDensityKilogramsPerCubicMeter(interiorConfiguration, 0.0);
        }
        world.currentPlanetState = world.initialPlanetState;
        world.isSimulationPaused = true;
        engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
        return world;
    };

    auto runNearSolidusSchedule = [&](const std::vector<double>& stepDurationsSeconds,
                                      engine::world::SimulationWorldState& outputWorld) -> bool {
        render::simulation::GpuSimulationEngine scheduleEngine;
        if (!scheduleEngine.initialize(graphicsDevice, outputWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (double stepDurationSeconds : stepDurationsSeconds) {
                scheduleEngine.dispatchRadiativeTimeJump(commandBuffer, outputWorld, stepDurationSeconds);
            }
            SDL_SubmitGPUCommandBuffer(commandBuffer);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool synced = scheduleEngine.syncCurrentPlanetStateBlocking(outputWorld);
        scheduleEngine.shutdown();
        return synced;
    };

    // 12a. Single 6h GPU jump across the full near-solidus sweep (solidus + 6 positive F regimes).
    engine::world::SimulationWorldState singleSixHourWorld = buildNearSolidusWorld(false);
    if (!runNearSolidusSchedule({sixHoursSeconds}, singleSixHourWorld)) {
        return false;
    }
    // 12b. Subdivided 6x1h GPU jump and extended 2x6h GPU jump on the same stagnant columns.
    engine::world::SimulationWorldState splitSixHourWorld = buildNearSolidusWorld(false);
    std::vector<double> sixOneHourSteps(6U, secondsPerHour);
    if (!runNearSolidusSchedule(sixOneHourSteps, splitSixHourWorld)) {
        return false;
    }
    engine::world::SimulationWorldState doubleSixHourWorld = buildNearSolidusWorld(false);
    if (!runNearSolidusSchedule({sixHoursSeconds, sixHoursSeconds}, doubleSixHourWorld)) {
        return false;
    }

    const auto& nearSolidusConfiguration = singleSixHourWorld.planetConfiguration.interiorConfiguration;
    const double initialSourceMass =
        simulation::interior::computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(nearSolidusConfiguration);
    const auto& singleSixHourState = singleSixHourWorld.currentPlanetState;

    bool sweepPassed = true;
    double measuredExtractedMass[nearSolidusCaseCount]{};
    double expectedStartMaxMeltMass[nearSolidusCaseCount]{};
    double expectedEndMaxMeltMass[nearSolidusCaseCount]{};
    double maximumShawCompositionError = 0.0;
    double maximumMassConservationDrift = 0.0;
    double maximumFelsicConservationDrift = 0.0;

    for (std::size_t caseIndex = 0U; caseIndex < nearSolidusCaseCount; ++caseIndex) {
        const NearSolidusLimitCase& limitCase = nearSolidusCases[caseIndex];
        const std::uint32_t cellIndex = limitCase.cellIndex;
        const double endTemperatureKelvin =
            nearSolidusConfiguration.initialMantlePotentialTemperatureKelvin +
            singleSixHourState.mantleTemperatureDeltaKelvin[cellIndex];
        const double extractedMass =
            singleSixHourState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex];
        const double liquidFelsicFraction = singleSixHourState.crustFelsicFraction[cellIndex];
        const double startMaxMeltMass =
            evaluateIndependentNearSolidusKatzFraction(limitCase.initialTemperatureKelvin) * initialSourceMass;
        const double endMaxMeltMass =
            evaluateIndependentNearSolidusKatzFraction(endTemperatureKelvin) * initialSourceMass;

        measuredExtractedMass[caseIndex] = extractedMass;
        expectedStartMaxMeltMass[caseIndex] = startMaxMeltMass;
        expectedEndMaxMeltMass[caseIndex] = endMaxMeltMass;

        const bool lidGrew = singleSixHourState.crustThicknessMeters[cellIndex] > 5.0 + 1.0e-4;
        if (limitCase.expectZeroExtraction) {
            sweepPassed = sweepPassed && lidGrew && (extractedMass == 0.0) &&
                          (singleSixHourState.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex] == 0.0);
        } else {
            const bool withinEquilibriumMeltBound =
                (extractedMass > 0.0) && (extractedMass <= startMaxMeltMass + 1.0e-5);
            bool regimeBoundMatched = withinEquilibriumMeltBound;
            if (limitCase.expectMeltSupplyLimited) {
                const double relativeMeltCeilingError =
                    std::abs(extractedMass - endMaxMeltMass) / std::max(endMaxMeltMass, 1.0e-6);
                regimeBoundMatched = regimeBoundMatched && (relativeMeltCeilingError < 2.0e-3);
            } else {
                regimeBoundMatched = regimeBoundMatched && (extractedMass > 3.5) && (extractedMass < 5.0);
            }
            const double expectedShawFelsic = evaluateIndependentNearSolidusShawFelsic(endTemperatureKelvin);
            maximumShawCompositionError =
                std::max(maximumShawCompositionError, std::abs(liquidFelsicFraction - expectedShawFelsic));
            sweepPassed = sweepPassed && lidGrew && regimeBoundMatched;
        }

        const double totalMassDrift =
            std::abs(extractedMass + singleSixHourState.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex]) /
            std::max(extractedMass, 1.0);
        const double felsicMassDrift =
            std::abs(extractedMass * liquidFelsicFraction +
                     singleSixHourState.mantleFelsicMassDeltaKilogramsPerSquareMeter[cellIndex]) /
            std::max(extractedMass * liquidFelsicFraction, 1.0);
        maximumMassConservationDrift = std::max(maximumMassConservationDrift, totalMassDrift);
        maximumFelsicConservationDrift = std::max(maximumFelsicConservationDrift, felsicMassDrift);
    }

    // Verify reviewer cell 4000 (1761.525250 K) across 1x6h, 6x1h, and 2x6h without draining solid residue.
    constexpr std::uint32_t reviewerCellIndex = 4000U;
    const double reviewerStartMaxMelt = expectedStartMaxMeltMass[2];
    const double reviewerSingleSixHourMass = measuredExtractedMass[2];
    const double reviewerSplitSixHourMass =
        splitSixHourWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
    const double reviewerDoubleSixHourMass =
        doubleSixHourWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
    const bool stagnantMultiStepBounded =
        (reviewerSingleSixHourMass > 0.9 && reviewerSingleSixHourMass <= reviewerStartMaxMelt + 1.0e-5) &&
        (reviewerSplitSixHourMass > 0.9 && reviewerSplitSixHourMass <= reviewerStartMaxMelt + 1.0e-5) &&
        (reviewerDoubleSixHourMass > 0.9 && reviewerDoubleSixHourMass <= reviewerStartMaxMelt + 1.0e-5) &&
        (std::abs(reviewerSplitSixHourMass - reviewerSingleSixHourMass) < 1.0e-2) &&
        (std::abs(reviewerDoubleSixHourMass - reviewerSingleSixHourMass) < 1.0e-5);

    // 12c. Physical new-melting replenishment: warm the drained 1761.525250 K column to 1761.525500 K and run 6h.
    engine::world::SimulationWorldState warmedWorld = buildNearSolidusWorld(false);
    warmedWorld.initialPlanetState = singleSixHourWorld.currentPlanetState;
    warmedWorld.initialPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex] =
        1761.525500 - nearSolidusConfiguration.initialMantlePotentialTemperatureKelvin;
    warmedWorld.currentPlanetState = warmedWorld.initialPlanetState;
    if (!runNearSolidusSchedule({sixHoursSeconds}, warmedWorld)) {
        return false;
    }
    const double warmedEndTemperatureKelvin =
        nearSolidusConfiguration.initialMantlePotentialTemperatureKelvin +
        warmedWorld.currentPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex];
    const double warmedExpectedMaxMelt =
        evaluateIndependentNearSolidusKatzFraction(warmedEndTemperatureKelvin) * initialSourceMass;
    const double warmedExtractedMass =
        warmedWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
    const bool newMeltingReplenishmentPassed =
        (warmedExtractedMass > reviewerSingleSixHourMass + 1.5) &&
        (warmedExtractedMass <= expectedStartMaxMeltMass[3] + 1.0e-5) &&
        (std::abs(warmedExtractedMass - warmedExpectedMaxMelt) / std::max(warmedExpectedMaxMelt, 1.0e-6) < 2.0e-3);

    // 12d. Isolated Rayleigh-Benard lower-mantle material replenishment vs same-temperature thermal-only control:
    //      Pre-deplete cell 4000 to 100 kg/m^2 (> F(1761.5284 K) * M_col ~= 53.6 kg/m^2) so resident upper-mantle
    //      melt remains identically zero even after convective warming to ~1761.5284 K. Any extracted crust
    //      therefore isolates physical fertile-mass inflow from thermal warming at the exact same temperature.
    constexpr double preDepletedCrustMassKilogramsPerSquareMeter = 100.0;
    const auto configurePreDepletedReviewerColumn = [&](engine::world::SimulationWorldState& targetWorld,
                                                        double initialUpperMantleTemperatureKelvin,
                                                        double initialLowerMantleTemperatureKelvin) {
        const auto& targetConfiguration = targetWorld.planetConfiguration.interiorConfiguration;
        const double depletedFelsicFraction = evaluateIndependentNearSolidusShawFelsic(1761.525250);
        const double depletedBulkDensity =
            simulation::interior::computeCrustBulkDensityKilogramsPerCubicMeter(targetConfiguration, depletedFelsicFraction);
        targetWorld.initialPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex] =
            initialUpperMantleTemperatureKelvin - targetConfiguration.initialMantlePotentialTemperatureKelvin;
        targetWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin[reviewerCellIndex] =
            initialLowerMantleTemperatureKelvin - targetConfiguration.initialMantlePotentialTemperatureKelvin;
        targetWorld.initialPlanetState.broadUpperMantleDeltaKelvin[reviewerCellIndex] =
            (initialUpperMantleTemperatureKelvin - 30.0) -
            targetConfiguration.initialMantlePotentialTemperatureKelvin;
        targetWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex] =
            preDepletedCrustMassKilogramsPerSquareMeter;
        targetWorld.initialPlanetState.chemicalCrustThicknessMeters[reviewerCellIndex] =
            preDepletedCrustMassKilogramsPerSquareMeter / depletedBulkDensity;
        targetWorld.initialPlanetState.crustFelsicFraction[reviewerCellIndex] = depletedFelsicFraction;
        targetWorld.initialPlanetState.crustBulkDensityKilogramsPerCubicMeter[reviewerCellIndex] = depletedBulkDensity;
        targetWorld.initialPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex] =
            -preDepletedCrustMassKilogramsPerSquareMeter;
        targetWorld.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[reviewerCellIndex] =
            -(preDepletedCrustMassKilogramsPerSquareMeter * depletedFelsicFraction);
        targetWorld.initialPlanetState.upperMantleDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex] = -1.0;
        targetWorld.initialPlanetState.upperMantleReplenishedFertileFraction[reviewerCellIndex] = 0.0;
        targetWorld.initialPlanetState.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex] = 0.0;
        targetWorld.currentPlanetState = targetWorld.initialPlanetState;
    };

    engine::world::SimulationWorldState immediateUpwellingWorld = buildNearSolidusWorld(true);
    configurePreDepletedReviewerColumn(immediateUpwellingWorld, 1761.525250, 2350.0);
    if (!runNearSolidusSchedule({sixHoursSeconds}, immediateUpwellingWorld)) {
        return false;
    }
    const auto& upwellingConfiguration = immediateUpwellingWorld.planetConfiguration.interiorConfiguration;
    const double immediateEndTemperatureKelvin =
        upwellingConfiguration.initialMantlePotentialTemperatureKelvin +
        immediateUpwellingWorld.currentPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex];
    const double immediateLowerEndTemperatureKelvin =
        upwellingConfiguration.initialMantlePotentialTemperatureKelvin +
        immediateUpwellingWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin[reviewerCellIndex];
    const double immediateCrustMass =
        immediateUpwellingWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
    const double immediateAddedMass = immediateCrustMass - preDepletedCrustMassKilogramsPerSquareMeter;
    const double upperLayerFraction =
        simulation::interior::computeActiveUpperMantleHeatCapacityFraction(upwellingConfiguration);
    const double lowerLayerFraction = 1.0 - upperLayerFraction;
    const double independentUpwelledFraction =
        (lowerLayerFraction / upperLayerFraction) *
        ((2350.0 - immediateLowerEndTemperatureKelvin) / (2350.0 - 1761.525250));
    const double expectedReplenishedMeltMass =
        evaluateIndependentNearSolidusKatzFraction(immediateEndTemperatureKelvin) *
        independentUpwelledFraction * initialSourceMass;
    const double immediateMassDrift =
        std::abs(immediateCrustMass +
                 immediateUpwellingWorld.currentPlanetState
                     .mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
        std::max(immediateCrustMass, 1.0);
    const double immediateFelsicMass =
        immediateCrustMass * immediateUpwellingWorld.currentPlanetState.crustFelsicFraction[reviewerCellIndex];
    const double immediateFelsicDrift =
        std::abs(immediateFelsicMass +
                 immediateUpwellingWorld.currentPlanetState
                     .mantleFelsicMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
        std::max(immediateFelsicMass, 1.0);

    // Same-temperature thermal-only control (convection disabled, starting slightly above immediateEndTemperatureKelvin
    // so its post-geothermal end temperature is >= immediateEndTemperatureKelvin with zero material inflow).
    engine::world::SimulationWorldState thermalOnlyControlWorld = buildNearSolidusWorld(false);
    configurePreDepletedReviewerColumn(
        thermalOnlyControlWorld,
        immediateEndTemperatureKelvin + 2.0e-7,
        immediateEndTemperatureKelvin + 2.0e-7
    );
    if (!runNearSolidusSchedule({sixHoursSeconds}, thermalOnlyControlWorld)) {
        return false;
    }
    const double controlEndTemperatureKelvin =
        thermalOnlyControlWorld.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin +
        thermalOnlyControlWorld.currentPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex];
    const double controlLidMeters =
        thermalOnlyControlWorld.currentPlanetState.crustThicknessMeters[reviewerCellIndex];
    const double controlAddedMass =
        thermalOnlyControlWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex] -
        preDepletedCrustMassKilogramsPerSquareMeter;

    const bool convectiveReplenishmentPassed =
        (immediateEndTemperatureKelvin > 1761.525250 + 1.0e-4) &&
        (independentUpwelledFraction > 4.0e-6) &&
        (immediateAddedMass > 2.0e-4) &&
        (std::abs(immediateAddedMass - expectedReplenishedMeltMass) <= 1.0e-5) &&
        (controlEndTemperatureKelvin >= immediateEndTemperatureKelvin - 1.0e-7) &&
        (controlLidMeters > 5.0 + 1.0e-3) &&
        (controlAddedMass == 0.0) &&
        (immediateMassDrift < 1.0e-6) &&
        (immediateFelsicDrift < 1.0e-6);

    // 12e. Deferred extraction & authoritative source-state balance closure (exact reviewer P2 scenario):
    //      Stage 1: 6h upwelling with extraction paused (primaryCrustExtractionFraction = 0) -> fertile inflow
    //               persists in GPU upper-mantle state with zero crust added and identical end temperature.
    //      Stage 2: 6h with convection disabled and extraction restored -> lid grows, upper mantle cools slightly,
    //               and persisted fertile inflow extracts matching immediateAddedMass (~0.0002899 kg/m^2).
    //      Stage 3: 6h with convection still disabled -> zero double-extraction on an exhausted fertile pool.
    //      Stage 4: Partial multi-step deferred drain from Stage 1 (rate-limited across 3 steps + 4th closure step)
    //               verifying partial remainder persistence and exact cumulative + mass + energy closure.
    engine::world::SimulationWorldState deferredStage1World = buildNearSolidusWorld(true);
    const double defaultPrimaryExtractionFraction =
        deferredStage1World.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction;
    deferredStage1World.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction = 0.0;
    configurePreDepletedReviewerColumn(deferredStage1World, 1761.525250, 2350.0);
    if (!runNearSolidusSchedule({sixHoursSeconds}, deferredStage1World)) {
        return false;
    }
    const double stage1EndTemperatureKelvin =
        deferredStage1World.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin +
        deferredStage1World.currentPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex];
    const double stage1LidMeters =
        deferredStage1World.currentPlanetState.crustThicknessMeters[reviewerCellIndex];
    const double stage1AddedMass =
        deferredStage1World.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex] -
        preDepletedCrustMassKilogramsPerSquareMeter;
    const double stage1DepletedMeltMass =
        deferredStage1World.currentPlanetState
            .upperMantleDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];
    const double stage1ReplenishedFertileFraction =
        deferredStage1World.currentPlanetState.upperMantleReplenishedFertileFraction[reviewerCellIndex];
    const double expectedStage1DepletedMeltMass =
        preDepletedCrustMassKilogramsPerSquareMeter * (1.0 - independentUpwelledFraction);

    engine::world::SimulationWorldState deferredStage2World = buildNearSolidusWorld(false);
    deferredStage2World.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction =
        defaultPrimaryExtractionFraction;
    deferredStage2World.initialPlanetState = deferredStage1World.currentPlanetState;
    deferredStage2World.currentPlanetState = deferredStage2World.initialPlanetState;
    if (!runNearSolidusSchedule({sixHoursSeconds}, deferredStage2World)) {
        return false;
    }
    const double stage2EndTemperatureKelvin =
        deferredStage2World.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin +
        deferredStage2World.currentPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex];
    const double stage2LidMeters =
        deferredStage2World.currentPlanetState.crustThicknessMeters[reviewerCellIndex];
    const double stage2CrustMass =
        deferredStage2World.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
    const double deferredAddedMass = stage2CrustMass - preDepletedCrustMassKilogramsPerSquareMeter;
    const double stage2DepletedMeltMass =
        deferredStage2World.currentPlanetState
            .upperMantleDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];
    const double stage2ReplenishedFertileFraction =
        deferredStage2World.currentPlanetState.upperMantleReplenishedFertileFraction[reviewerCellIndex];
    const double stage2ReplenishedDepletedMeltMass =
        deferredStage2World.currentPlanetState
            .upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];

    engine::world::SimulationWorldState deferredStage3World = buildNearSolidusWorld(false);
    deferredStage3World.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction =
        defaultPrimaryExtractionFraction;
    deferredStage3World.initialPlanetState = deferredStage2World.currentPlanetState;
    deferredStage3World.currentPlanetState = deferredStage3World.initialPlanetState;
    if (!runNearSolidusSchedule({sixHoursSeconds}, deferredStage3World)) {
        return false;
    }
    const double stage3LidMeters =
        deferredStage3World.currentPlanetState.crustThicknessMeters[reviewerCellIndex];
    const double stage3CrustMass =
        deferredStage3World.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
    const double stage3AddedMass = stage3CrustMass - stage2CrustMass;
    const double stage3MassDrift =
        std::abs(stage3CrustMass +
                 deferredStage3World.currentPlanetState
                     .mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
        std::max(stage3CrustMass, 1.0);
    const double stage3FelsicMass =
        stage3CrustMass * deferredStage3World.currentPlanetState.crustFelsicFraction[reviewerCellIndex];
    const double stage3FelsicDrift =
        std::abs(stage3FelsicMass +
                 deferredStage3World.currentPlanetState
                     .mantleFelsicMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
        std::max(stage3FelsicMass, 1.0);

    // Partial multi-step deferred drain from Stage 1's persisted fertile state (2 rate-limited steps + full finish + closure).
    engine::world::SimulationWorldState partialDrainStep1World = buildNearSolidusWorld(false);
    partialDrainStep1World.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction = 1.0e-5;
    partialDrainStep1World.initialPlanetState = deferredStage1World.currentPlanetState;
    partialDrainStep1World.currentPlanetState = partialDrainStep1World.initialPlanetState;
    if (!runNearSolidusSchedule({sixHoursSeconds, sixHoursSeconds}, partialDrainStep1World)) {
        return false;
    }
    const double partialIntermediateAddedMass =
        partialDrainStep1World.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex] -
        preDepletedCrustMassKilogramsPerSquareMeter;
    const double partialIntermediateReplenishedFraction =
        partialDrainStep1World.currentPlanetState.upperMantleReplenishedFertileFraction[reviewerCellIndex];
    const double partialIntermediateReplenishedDepletedMass =
        partialDrainStep1World.currentPlanetState
            .upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];

    engine::world::SimulationWorldState partialDrainFinishWorld = buildNearSolidusWorld(false);
    partialDrainFinishWorld.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction =
        defaultPrimaryExtractionFraction;
    partialDrainFinishWorld.initialPlanetState = partialDrainStep1World.currentPlanetState;
    partialDrainFinishWorld.currentPlanetState = partialDrainFinishWorld.initialPlanetState;
    if (!runNearSolidusSchedule({sixHoursSeconds, sixHoursSeconds}, partialDrainFinishWorld)) {
        return false;
    }
    const double partialFinalCrustMass =
        partialDrainFinishWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
    const double partialFinalAddedMass = partialFinalCrustMass - preDepletedCrustMassKilogramsPerSquareMeter;
    const double partialFinalReplenishedFraction =
        partialDrainFinishWorld.currentPlanetState.upperMantleReplenishedFertileFraction[reviewerCellIndex];
    const double partialFinalReplenishedDepletedMass =
        partialDrainFinishWorld.currentPlanetState
            .upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];
    const double partialFinalMassDrift =
        std::abs(partialFinalCrustMass +
                 partialDrainFinishWorld.currentPlanetState
                     .mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
        std::max(partialFinalCrustMass, 1.0);

    // Column energy conservation closure across deferred Stages 1 -> 3 (zero radiation, solar, and radiogenic forcing).
    const auto computeReviewerColumnEnergyJoulesPerSquareMeter = [&](const engine::world::SimulationWorldState& world,
                                                                     const planet::PlanetState& state) -> double {
        const auto& interiorConfiguration = world.planetConfiguration.interiorConfiguration;
        const auto primaryProperties = material::getMaterialProperties(state.primaryFluidMaterial);
        const double surfaceVolumetricHeatCapacity =
            primaryProperties.referenceDensityKilogramsPerCubicMeter *
            primaryProperties.specificHeatCapacityJoulesPerKilogramKelvin;
        const double mantleArealHeatCapacity =
            simulation::interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(interiorConfiguration);
        const double upperMassFraction =
            simulation::interior::computeActiveUpperMantleHeatCapacityFraction(interiorConfiguration);
        const double lowerMassFraction = 1.0 - upperMassFraction;
        const double surfaceEnergy =
            surfaceVolumetricHeatCapacity * state.depthTemperatureProduct[reviewerCellIndex];
        const double mantleEnergy =
            mantleArealHeatCapacity *
            (interiorConfiguration.initialMantlePotentialTemperatureKelvin +
             upperMassFraction * state.mantleTemperatureDeltaKelvin[reviewerCellIndex] +
             lowerMassFraction * state.lowerMantleTemperatureDeltaKelvin[reviewerCellIndex]);
        return surfaceEnergy + mantleEnergy;
    };
    const double deferredInitialColumnEnergy =
        computeReviewerColumnEnergyJoulesPerSquareMeter(deferredStage1World, deferredStage1World.initialPlanetState);
    const double deferredFinalColumnEnergy =
        computeReviewerColumnEnergyJoulesPerSquareMeter(deferredStage3World, deferredStage3World.currentPlanetState);
    const double deferredColumnEnergyDrift =
        std::abs(deferredFinalColumnEnergy - deferredInitialColumnEnergy) /
        std::max(std::abs(deferredInitialColumnEnergy), 1.0);

    const bool deferredExtractionClosurePassed =
        (stage1AddedMass == 0.0) &&
        (std::abs(stage1EndTemperatureKelvin - immediateEndTemperatureKelvin) < 1.0e-7) &&
        (std::abs(stage1ReplenishedFertileFraction - independentUpwelledFraction) /
             std::max(independentUpwelledFraction, 1.0e-12) < 1.0e-4) &&
        (std::abs(stage1DepletedMeltMass - expectedStage1DepletedMeltMass) < 1.0e-4) &&
        (stage2LidMeters > stage1LidMeters + 1.0e-3) &&
        (stage2EndTemperatureKelvin < stage1EndTemperatureKelvin) &&
        (deferredAddedMass > 2.0e-4) &&
        (std::abs(deferredAddedMass - immediateAddedMass) <= 1.0e-5) &&
        (std::abs(stage2ReplenishedFertileFraction - stage1ReplenishedFertileFraction) < 1.0e-12) &&
        (std::abs(stage2DepletedMeltMass - stage1DepletedMeltMass) < 1.0e-7) &&
        (std::abs(stage2ReplenishedDepletedMeltMass - deferredAddedMass) <= 1.0e-9) &&
        (stage2ReplenishedDepletedMeltMass <= expectedReplenishedMeltMass + 1.0e-9) &&
        (std::abs(stage2ReplenishedDepletedMeltMass - expectedReplenishedMeltMass) <= 1.0e-5) &&
        (stage3LidMeters > stage2LidMeters + 1.0e-3) &&
        (stage3AddedMass == 0.0) &&
        (partialIntermediateAddedMass > 0.25 * immediateAddedMass &&
         partialIntermediateAddedMass < 0.90 * immediateAddedMass) &&
        (std::abs(partialIntermediateReplenishedFraction - stage1ReplenishedFertileFraction) < 1.0e-12) &&
        (std::abs(partialIntermediateReplenishedDepletedMass - partialIntermediateAddedMass) <= 1.0e-9) &&
        (std::abs(partialFinalAddedMass - immediateAddedMass) <= 2.0e-5) &&
        (std::abs(partialFinalReplenishedFraction - stage1ReplenishedFertileFraction) < 1.0e-12) &&
        (std::abs(partialFinalReplenishedDepletedMass - partialFinalAddedMass) <= 1.0e-9) &&
        (partialFinalReplenishedDepletedMass <= expectedReplenishedMeltMass + 1.0e-9) &&
        (std::abs(partialFinalReplenishedDepletedMass - expectedReplenishedMeltMass) <= 1.0e-5) &&
        (stage3MassDrift < 1.0e-6) &&
        (stage3FelsicDrift < 1.0e-6) &&
        (partialFinalMassDrift < 1.0e-6) &&
        (deferredColumnEnergyDrift < 1.0e-9);

    // 12f. Post-extraction warming path-independence (exact reviewer P2 scenario):
    //      Compare Run A (extract during upwelling -> controlled warm to 1761.529750 K -> 6h no-convection extract)
    //      vs Run B (deferred extraction -> controlled warm to 1761.529750 K -> 6h no-convection extract).
    //      Both must end at identical temperature (~1761.529749852 K) and produce identical total extracted crust
    //      mass (~0.000473022 kg/m^2), with zero double-extraction on a subsequent 6h closure step.
    constexpr double controlledWarmingTemperatureKelvin = 1761.529750;
    const double immediateLidMeters =
        immediateUpwellingWorld.currentPlanetState.crustThicknessMeters[reviewerCellIndex];

    engine::world::SimulationWorldState warmedEarlyExtractWorld = buildNearSolidusWorld(false);
    warmedEarlyExtractWorld.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction =
        defaultPrimaryExtractionFraction;
    warmedEarlyExtractWorld.initialPlanetState = immediateUpwellingWorld.currentPlanetState;
    warmedEarlyExtractWorld.initialPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex] =
        controlledWarmingTemperatureKelvin -
        warmedEarlyExtractWorld.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin;
    warmedEarlyExtractWorld.currentPlanetState = warmedEarlyExtractWorld.initialPlanetState;
    const double warmedEarlyInitialColumnEnergy = computeReviewerColumnEnergyJoulesPerSquareMeter(
        warmedEarlyExtractWorld, warmedEarlyExtractWorld.initialPlanetState
    );
    if (!runNearSolidusSchedule({sixHoursSeconds}, warmedEarlyExtractWorld)) {
        return false;
    }
    const double warmedEarlyEndTemperatureKelvin =
        warmedEarlyExtractWorld.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin +
        warmedEarlyExtractWorld.currentPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex];
    const double warmedEarlyLidMeters =
        warmedEarlyExtractWorld.currentPlanetState.crustThicknessMeters[reviewerCellIndex];
    const double warmedEarlyCrustMass =
        warmedEarlyExtractWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
    const double warmedEarlyTotalAddedMass =
        warmedEarlyCrustMass - preDepletedCrustMassKilogramsPerSquareMeter;
    const double warmedEarlySecondStepAddedMass = warmedEarlyCrustMass - immediateCrustMass;
    const double warmedEarlyReplenishedFraction =
        warmedEarlyExtractWorld.currentPlanetState.upperMantleReplenishedFertileFraction[reviewerCellIndex];
    const double warmedEarlyReplenishedDepletedMass =
        warmedEarlyExtractWorld.currentPlanetState
            .upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];
    const double warmedEarlyMassDrift =
        std::abs(warmedEarlyCrustMass +
                 warmedEarlyExtractWorld.currentPlanetState
                     .mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
        std::max(warmedEarlyCrustMass, 1.0);
    const double warmedEarlyFelsicMass =
        warmedEarlyCrustMass * warmedEarlyExtractWorld.currentPlanetState.crustFelsicFraction[reviewerCellIndex];
    const double warmedEarlyFelsicDrift =
        std::abs(warmedEarlyFelsicMass +
                 warmedEarlyExtractWorld.currentPlanetState
                     .mantleFelsicMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
        std::max(warmedEarlyFelsicMass, 1.0);
    const double warmedEarlyFinalColumnEnergy = computeReviewerColumnEnergyJoulesPerSquareMeter(
        warmedEarlyExtractWorld, warmedEarlyExtractWorld.currentPlanetState
    );
    const double warmedEarlyEnergyDrift =
        std::abs(warmedEarlyFinalColumnEnergy - warmedEarlyInitialColumnEnergy) /
        std::max(std::abs(warmedEarlyInitialColumnEnergy), 1.0);

    engine::world::SimulationWorldState warmedEarlyClosureWorld = buildNearSolidusWorld(false);
    warmedEarlyClosureWorld.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction =
        defaultPrimaryExtractionFraction;
    warmedEarlyClosureWorld.initialPlanetState = warmedEarlyExtractWorld.currentPlanetState;
    warmedEarlyClosureWorld.currentPlanetState = warmedEarlyClosureWorld.initialPlanetState;
    if (!runNearSolidusSchedule({sixHoursSeconds}, warmedEarlyClosureWorld)) {
        return false;
    }
    const double warmedEarlyClosureLidMeters =
        warmedEarlyClosureWorld.currentPlanetState.crustThicknessMeters[reviewerCellIndex];
    const double warmedEarlyClosureAddedMass =
        warmedEarlyClosureWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex] -
        warmedEarlyCrustMass;

    engine::world::SimulationWorldState warmedDeferredWorld = buildNearSolidusWorld(false);
    warmedDeferredWorld.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction =
        defaultPrimaryExtractionFraction;
    warmedDeferredWorld.initialPlanetState = deferredStage1World.currentPlanetState;
    warmedDeferredWorld.initialPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex] =
        controlledWarmingTemperatureKelvin -
        warmedDeferredWorld.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin;
    warmedDeferredWorld.currentPlanetState = warmedDeferredWorld.initialPlanetState;
    if (!runNearSolidusSchedule({sixHoursSeconds}, warmedDeferredWorld)) {
        return false;
    }
    const double warmedDeferredEndTemperatureKelvin =
        warmedDeferredWorld.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin +
        warmedDeferredWorld.currentPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex];
    const double warmedDeferredLidMeters =
        warmedDeferredWorld.currentPlanetState.crustThicknessMeters[reviewerCellIndex];
    const double warmedDeferredCrustMass =
        warmedDeferredWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
    const double warmedDeferredTotalAddedMass =
        warmedDeferredCrustMass - preDepletedCrustMassKilogramsPerSquareMeter;
    const double warmedDeferredReplenishedDepletedMass =
        warmedDeferredWorld.currentPlanetState
            .upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];
    const double expectedWarmedReplenishedMeltMass =
        evaluateIndependentNearSolidusKatzFraction(warmedEarlyEndTemperatureKelvin) *
        independentUpwelledFraction * initialSourceMass;
    const double warmedDeferredMassDrift =
        std::abs(warmedDeferredCrustMass +
                 warmedDeferredWorld.currentPlanetState
                     .mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
        std::max(warmedDeferredCrustMass, 1.0);
    const double warmedDeferredFelsicMass =
        warmedDeferredCrustMass * warmedDeferredWorld.currentPlanetState.crustFelsicFraction[reviewerCellIndex];
    const double warmedDeferredFelsicDrift =
        std::abs(warmedDeferredFelsicMass +
                 warmedDeferredWorld.currentPlanetState
                     .mantleFelsicMassDeltaKilogramsPerSquareMeter[reviewerCellIndex]) /
        std::max(warmedDeferredFelsicMass, 1.0);

    const bool postExtractionWarmingPathIndependentPassed =
        (std::abs(warmedEarlyEndTemperatureKelvin - warmedDeferredEndTemperatureKelvin) < 1.0e-7) &&
        (warmedEarlyLidMeters > immediateLidMeters + 1.0e-3) &&
        (warmedDeferredLidMeters > stage1LidMeters + 1.0e-3) &&
        (warmedEarlySecondStepAddedMass > 1.5e-4) &&
        (warmedEarlyTotalAddedMass > 4.0e-4) &&
        (std::abs(warmedEarlyTotalAddedMass - warmedDeferredTotalAddedMass) <= 1.0e-6) &&
        (std::abs(warmedEarlyTotalAddedMass - expectedWarmedReplenishedMeltMass) <= 1.0e-5) &&
        (std::abs(warmedEarlyReplenishedFraction - stage1ReplenishedFertileFraction) < 1.0e-12) &&
        (std::abs(warmedEarlyReplenishedDepletedMass - warmedDeferredReplenishedDepletedMass) < 1.0e-7) &&
        (warmedEarlyReplenishedDepletedMass <= expectedWarmedReplenishedMeltMass + 1.0e-9) &&
        (std::abs(warmedEarlyReplenishedDepletedMass - expectedWarmedReplenishedMeltMass) <= 1.0e-5) &&
        (std::abs(warmedEarlyReplenishedDepletedMass - warmedEarlyTotalAddedMass) <= 1.0e-9) &&
        (warmedEarlyClosureLidMeters > warmedEarlyLidMeters + 1.0e-3) &&
        (warmedEarlyClosureAddedMass == 0.0) &&
        (warmedEarlyMassDrift < 1.0e-6) &&
        (warmedEarlyFelsicDrift < 1.0e-6) &&
        (warmedDeferredMassDrift < 1.0e-6) &&
        (warmedDeferredFelsicDrift < 1.0e-6) &&
        (warmedEarlyEnergyDrift < 1.0e-9);

    // 12g. FP32 crust quantization & two-pool depletion closure (#95 review P2):
    //      At existing crustMass = 1,000,000 kg/m^2 (FP32 ULP = 0.0625 kg/m^2, half-ULP = 0.03125 kg/m^2),
    //      fixed temperature 1761.529750 K, convection disabled:
    //      - Repeated pulses below half-ULP (0.020 kg/m^2) and above half-ULP (0.040 kg/m^2) must leave
    //        crust, mantle source delta, and both melt-depletion pools strictly unchanged (0.0).
    //      - Repeated pulses below 1.5*ULP (0.080 kg/m^2) and above 1.5*ULP (0.100 kg/m^2) must extract
    //        exactly +0.0625 kg/m^2 on pulse 1 with exact closure across crust, mantle source, and pools,
    //        and 0.0 on pulse 2 — verified for replenished pool, resident pool, and combined two-pool split.
    constexpr double highCrustMassKilogramsPerSquareMeter = 1.0e6;
    constexpr double highCrustUnitInLastPlace = 0.0625;
    const double referenceBatchMeltFractionAtControlledTemp =
        evaluateIndependentNearSolidusKatzFraction(controlledWarmingTemperatureKelvin);
    const double referenceFullColumnEquilibriumMelt =
        referenceBatchMeltFractionAtControlledTemp * initialSourceMass;

    struct QuantizedPulseResult {
        double totalCrustAdded = 0.0;
        double totalSourceDeltaChange = 0.0;
        double totalResidentDepletionDelta = 0.0;
        double totalReplenishedDepletionDelta = 0.0;
        double finalPulseAdded = 0.0;
    };
    auto runQuantizedPulseScenario = [&](double residentSupplyKilogramsPerSquareMeter,
                                         double replenishedSupplyKilogramsPerSquareMeter,
                                         int pulseCount,
                                         QuantizedPulseResult& resultOut) -> bool {
        engine::world::SimulationWorldState scenarioWorld = buildNearSolidusWorld(false);
        scenarioWorld.planetConfiguration.interiorConfiguration.primaryCrustExtractionFraction =
            defaultPrimaryExtractionFraction;
        const auto& scenarioInterior = scenarioWorld.planetConfiguration.interiorConfiguration;
        constexpr double initialQuantizedFelsicFraction = 0.25;
        const double initialCrustDensity =
            simulation::interior::computeCrustBulkDensityKilogramsPerCubicMeter(scenarioInterior, initialQuantizedFelsicFraction);
        scenarioWorld.initialPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex] =
            controlledWarmingTemperatureKelvin - scenarioInterior.initialMantlePotentialTemperatureKelvin;
        scenarioWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin[reviewerCellIndex] =
            controlledWarmingTemperatureKelvin - scenarioInterior.initialMantlePotentialTemperatureKelvin;
        scenarioWorld.initialPlanetState.crustThicknessMeters[reviewerCellIndex] = 5.0;
        scenarioWorld.initialPlanetState.chemicalCrustThicknessMeters[reviewerCellIndex] =
            highCrustMassKilogramsPerSquareMeter / initialCrustDensity;
        scenarioWorld.initialPlanetState.crustFelsicFraction[reviewerCellIndex] = initialQuantizedFelsicFraction;
        scenarioWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex] =
            highCrustMassKilogramsPerSquareMeter;
        scenarioWorld.initialPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex] =
            -highCrustMassKilogramsPerSquareMeter;
        scenarioWorld.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[reviewerCellIndex] =
            -(highCrustMassKilogramsPerSquareMeter * initialQuantizedFelsicFraction);

        const double replenishedFraction = (replenishedSupplyKilogramsPerSquareMeter > 0.0)
            ? std::clamp(replenishedSupplyKilogramsPerSquareMeter / referenceFullColumnEquilibriumMelt, 0.0, 0.5)
            : 0.0;
        const double residentFraction = 1.0 - replenishedFraction;
        const double residentPotential = residentFraction * referenceFullColumnEquilibriumMelt;
        const double initialResidentDepletedMass = (residentSupplyKilogramsPerSquareMeter > 0.0)
            ? std::max(0.0, residentPotential - residentSupplyKilogramsPerSquareMeter)
            : (residentPotential + 1.0e6);
        scenarioWorld.initialPlanetState.upperMantleReplenishedFertileFraction[reviewerCellIndex] =
            replenishedFraction;
        scenarioWorld.initialPlanetState.upperMantleDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex] =
            initialResidentDepletedMass;
        scenarioWorld.initialPlanetState
            .upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex] = 0.0;
        scenarioWorld.currentPlanetState = scenarioWorld.initialPlanetState;

        double previousCrustMass = highCrustMassKilogramsPerSquareMeter;
        resultOut = QuantizedPulseResult{};
        for (int pulseIndex = 0; pulseIndex < pulseCount; ++pulseIndex) {
            scenarioWorld.initialPlanetState = scenarioWorld.currentPlanetState;
            scenarioWorld.initialPlanetState.mantleTemperatureDeltaKelvin[reviewerCellIndex] =
                controlledWarmingTemperatureKelvin - scenarioInterior.initialMantlePotentialTemperatureKelvin;
            scenarioWorld.currentPlanetState = scenarioWorld.initialPlanetState;
            if (!runNearSolidusSchedule({sixHoursSeconds}, scenarioWorld)) {
                return false;
            }
            const double currentCrustMass =
                scenarioWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex];
            resultOut.finalPulseAdded = currentCrustMass - previousCrustMass;
            previousCrustMass = currentCrustMass;
        }
        resultOut.totalCrustAdded =
            scenarioWorld.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[reviewerCellIndex] -
            highCrustMassKilogramsPerSquareMeter;
        resultOut.totalSourceDeltaChange =
            scenarioWorld.currentPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[reviewerCellIndex] -
            (-highCrustMassKilogramsPerSquareMeter);
        resultOut.totalResidentDepletionDelta =
            scenarioWorld.currentPlanetState
                .upperMantleDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex] -
            initialResidentDepletedMass;
        resultOut.totalReplenishedDepletionDelta =
            scenarioWorld.currentPlanetState
                .upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter[reviewerCellIndex];
        return true;
    };

    QuantizedPulseResult replenishedBelowHalfStep{};
    QuantizedPulseResult replenishedAboveHalfStep{};
    QuantizedPulseResult replenishedBelowOneAndHalfStep{};
    QuantizedPulseResult replenishedAboveOneAndHalfStep{};
    QuantizedPulseResult residentBelowHalfStep{};
    QuantizedPulseResult residentAboveHalfStep{};
    QuantizedPulseResult residentBelowOneAndHalfStep{};
    QuantizedPulseResult residentAboveOneAndHalfStep{};
    QuantizedPulseResult combinedTwoPoolResult{};
    if (!runQuantizedPulseScenario(0.0, 0.020, 3, replenishedBelowHalfStep) ||
        !runQuantizedPulseScenario(0.0, 0.040, 3, replenishedAboveHalfStep) ||
        !runQuantizedPulseScenario(0.0, 0.080, 2, replenishedBelowOneAndHalfStep) ||
        !runQuantizedPulseScenario(0.0, 0.100, 2, replenishedAboveOneAndHalfStep) ||
        !runQuantizedPulseScenario(0.020, 0.0, 2, residentBelowHalfStep) ||
        !runQuantizedPulseScenario(0.040, 0.0, 2, residentAboveHalfStep) ||
        !runQuantizedPulseScenario(0.080, 0.0, 2, residentBelowOneAndHalfStep) ||
        !runQuantizedPulseScenario(0.100, 0.0, 2, residentAboveOneAndHalfStep) ||
        !runQuantizedPulseScenario(0.040, 0.040, 2, combinedTwoPoolResult)) {
        return false;
    }
    auto checkExactClosure = [](const QuantizedPulseResult& result,
                                double expectedCrustAdded,
                                double residentSupplyBound,
                                double replenishedSupplyBound) -> bool {
        return (std::abs(result.totalCrustAdded - expectedCrustAdded) < 1.0e-9) &&
               (std::abs(result.totalSourceDeltaChange + result.totalCrustAdded) < 1.0e-9) &&
               (std::abs((result.totalResidentDepletionDelta + result.totalReplenishedDepletionDelta) -
                         result.totalCrustAdded) < 1.0e-6) &&
               (result.totalResidentDepletionDelta >= -1.0e-9) &&
               (result.totalReplenishedDepletionDelta >= -1.0e-9) &&
               (result.totalResidentDepletionDelta <= residentSupplyBound + 1.0e-6) &&
               (result.totalReplenishedDepletionDelta <= replenishedSupplyBound + 1.0e-6) &&
               (result.finalPulseAdded == 0.0);
    };
    const bool quantizedClosurePassed =
        checkExactClosure(replenishedBelowHalfStep, 0.0, 0.0, 0.020) &&
        checkExactClosure(replenishedAboveHalfStep, 0.0, 0.0, 0.040) &&
        checkExactClosure(replenishedBelowOneAndHalfStep, highCrustUnitInLastPlace, 0.0, 0.080) &&
        checkExactClosure(replenishedAboveOneAndHalfStep, highCrustUnitInLastPlace, 0.0, 0.100) &&
        checkExactClosure(residentBelowHalfStep, 0.0, 0.020, 0.0) &&
        checkExactClosure(residentAboveHalfStep, 0.0, 0.040, 0.0) &&
        checkExactClosure(residentBelowOneAndHalfStep, highCrustUnitInLastPlace, 0.080, 0.0) &&
        checkExactClosure(residentAboveOneAndHalfStep, highCrustUnitInLastPlace, 0.100, 0.0) &&
        checkExactClosure(combinedTwoPoolResult, highCrustUnitInLastPlace, 0.040, 0.040) &&
        (combinedTwoPoolResult.totalResidentDepletionDelta > 0.020) &&
        (combinedTwoPoolResult.totalReplenishedDepletionDelta > 0.020);

    std::printf(
        "[test-gpu] #95 review P2 FP32 crust quantization (1e6 kg/m^2, ULP=0.0625): "
        "rep[0.020=+%.6f(D=%.6f) 0.040=+%.6f(D=%.6f) 0.080=+%.6f(D=%.6f) 0.100=+%.6f(D=%.6f)] | "
        "res[0.020=+%.6f(D=%.6f) 0.040=+%.6f(D=%.6f) 0.080=+%.6f(D=%.6f) 0.100=+%.6f(D=%.6f)] | "
        "mix080=+%.6f(Dres=%.6f Drep=%.6f)\n",
        replenishedBelowHalfStep.totalCrustAdded, replenishedBelowHalfStep.totalReplenishedDepletionDelta,
        replenishedAboveHalfStep.totalCrustAdded, replenishedAboveHalfStep.totalReplenishedDepletionDelta,
        replenishedBelowOneAndHalfStep.totalCrustAdded, replenishedBelowOneAndHalfStep.totalReplenishedDepletionDelta,
        replenishedAboveOneAndHalfStep.totalCrustAdded, replenishedAboveOneAndHalfStep.totalReplenishedDepletionDelta,
        residentBelowHalfStep.totalCrustAdded, residentBelowHalfStep.totalResidentDepletionDelta,
        residentAboveHalfStep.totalCrustAdded, residentAboveHalfStep.totalResidentDepletionDelta,
        residentBelowOneAndHalfStep.totalCrustAdded, residentBelowOneAndHalfStep.totalResidentDepletionDelta,
        residentAboveOneAndHalfStep.totalCrustAdded, residentAboveOneAndHalfStep.totalResidentDepletionDelta,
        combinedTwoPoolResult.totalCrustAdded,
        combinedTwoPoolResult.totalResidentDepletionDelta,
        combinedTwoPoolResult.totalReplenishedDepletionDelta
    );

    const bool nearSolidusLimitPassed =
        sweepPassed &&
        stagnantMultiStepBounded &&
        newMeltingReplenishmentPassed &&
        convectiveReplenishmentPassed &&
        deferredExtractionClosurePassed &&
        postExtractionWarmingPathIndependentPassed &&
        quantizedClosurePassed &&
        (maximumShawCompositionError < 1.0e-4) &&
        (maximumMassConservationDrift < 1.0e-6) &&
        (maximumFelsicConservationDrift < 1.0e-6);

    std::printf(
        "[test-gpu] #95 review P2 near-solidus melt limit (6h): 1761.525K=%.4f(max=%.4f) | "
        "1761.52505K=%.4f(max=%.4f) | 1761.52525K[1x6h=%.4f 6x1h=%.4f 2x6h=%.4f max=%.4f] | "
        "1761.5255K=%.4f(max=%.4f) | 1761.55K=%.4f(max=%.1f) | 1762K=%.4f | 1770K=%.4f | "
        "warmed=%.4f(max=%.4f) | rbIso=+%.6f(exp=+%.6f T=%.7fK) vs thermalCtrl=+%.6f(T=%.7fK) | "
        "deferred[s1=+%.6f phi=%.3e -> s2=+%.6f phi=%.3e Drep=%.6f -> s3=+%.6f | partial=+%.6f->+%.6f | E=%.2e M=%.2e/%.2e] | "
        "warmPath[early=+%.9f(+%.9f)->+%.6f Drep=%.9f(T=%.9fK) vs deferred=+%.9f Drep=%.9f(T=%.9fK) exp=+%.9f E=%.2e M=%.2e/%.2e] | "
        "shawErr=%.2e massDrift=%.2e/%.2e\n",
        measuredExtractedMass[0], expectedStartMaxMeltMass[0],
        measuredExtractedMass[1], expectedStartMaxMeltMass[1],
        reviewerSingleSixHourMass, reviewerSplitSixHourMass, reviewerDoubleSixHourMass, reviewerStartMaxMelt,
        measuredExtractedMass[3], expectedStartMaxMeltMass[3],
        measuredExtractedMass[4], expectedStartMaxMeltMass[4],
        measuredExtractedMass[5], measuredExtractedMass[6],
        warmedExtractedMass, warmedExpectedMaxMelt,
        immediateAddedMass, expectedReplenishedMeltMass, immediateEndTemperatureKelvin,
        controlAddedMass, controlEndTemperatureKelvin,
        stage1AddedMass, stage1ReplenishedFertileFraction,
        deferredAddedMass, stage2ReplenishedFertileFraction, stage2ReplenishedDepletedMeltMass, stage3AddedMass,
        partialIntermediateAddedMass, partialFinalAddedMass,
        deferredColumnEnergyDrift, stage3MassDrift, stage3FelsicDrift,
        warmedEarlyTotalAddedMass, warmedEarlySecondStepAddedMass, warmedEarlyClosureAddedMass,
        warmedEarlyReplenishedDepletedMass, warmedEarlyEndTemperatureKelvin,
        warmedDeferredTotalAddedMass, warmedDeferredReplenishedDepletedMass, warmedDeferredEndTemperatureKelvin,
        expectedWarmedReplenishedMeltMass, warmedEarlyEnergyDrift, warmedEarlyMassDrift, warmedEarlyFelsicDrift,
        maximumShawCompositionError, maximumMassConservationDrift, maximumFelsicConservationDrift
    );
    if (!nearSolidusLimitPassed) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#95 review P2 near-solidus melt limit: sweep=%s multi=%s warm=%s rbIso=%s deferred=%s warmPath=%s quant=%s shaw=%.2e drift=%.2e/%.2e)\n",
            sweepPassed ? "PASS" : "FAIL",
            stagnantMultiStepBounded ? "PASS" : "FAIL",
            newMeltingReplenishmentPassed ? "PASS" : "FAIL",
            convectiveReplenishmentPassed ? "PASS" : "FAIL",
            deferredExtractionClosurePassed ? "PASS" : "FAIL",
            postExtractionWarmingPathIndependentPassed ? "PASS" : "FAIL",
            quantizedClosurePassed ? "PASS" : "FAIL",
            maximumShawCompositionError,
            maximumMassConservationDrift,
            maximumFelsicConservationDrift
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::interior::differentiation
