// One analytical reference and pressure fixture compare all equilibrium melt regimes and their semigroup checks (367 lines).
#include "interior/differentiation/DifferentiationChecks.hpp"

#include "interior/fixture/InteriorWarpFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "interior/lithosphere/fn/ComputeLithosphereProperties.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::interior::differentiation {

// 11. Regression (#95 review P1): Independent analytical Shaw (1970) equilibrium batch melting
//     C_liquid = C_source / (F + D * (1 - F)) driven by the two-branch Katz, Spiegelman & Langmuir (2003,
//     §2.1 Eq. 2-10 & Table 2) dry peridotite isobaric melt fraction F(3.5 GPa, T_u) evaluated directly at
//     equilibrium upper-mantle temperature T_u (zero ad-hoc latent-heat shift in the liquidus span).
//     Verifies independently computed Table 2 expectations across every regime:
//       - below solidus (1700.0 K) and at solidus (1761.525 K): F = 0, zero chemical melt extracted while lid grows;
//       - incipient lherzolite (+3.475 K above solidus, 1765.0 K) and mid-lherzolite (1800.0 K);
//       - clinopyroxene exhaustion knee (T_cpx_out ~= 1837.295934 K, F_cpx_out = 5/26, C_L = 39/110);
//       - mid-harzburgite branch (2000.0 K) + 1.5x enriched source linear scaling (C_source = 0.15);
//       - exact liquidus (2186.15 K) and super-liquidus plume (2580.0 K): F = 1, C_liquid == C_source == 0.10;
//       - timestep semigroup consistency (1x10d vs 10x1d and 1x1mo vs 30x1d + remainder) + mass/felsic closure.
bool verifyEquilibriumBatchMelting(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    constexpr double secondsPerDay = 86400.0;
    constexpr double canonicalMonthSeconds = (365.25 / 12.0) * secondsPerDay; // 30.4375 days
    constexpr double celsiusToKelvinOffset = 273.15;
    constexpr double referencePressureGigapascals = 3.5;

    // Raw published Katz, Spiegelman & Langmuir (2003, G3, Table 2) dry peridotite coefficients:
    constexpr double solidusCoefficientZero = 1085.7;
    constexpr double solidusCoefficientOne = 132.9;
    constexpr double solidusCoefficientTwo = -5.1;
    constexpr double lherzoliteLiquidusCoefficientZero = 1475.0;
    constexpr double lherzoliteLiquidusCoefficientOne = 80.0;
    constexpr double lherzoliteLiquidusCoefficientTwo = -3.2;
    constexpr double liquidusCoefficientZero = 1780.0;
    constexpr double liquidusCoefficientOne = 45.0;
    constexpr double liquidusCoefficientTwo = -2.0;
    constexpr double clinopyroxeneModalFraction = 0.15;
    constexpr double clinopyroxeneReactionConstantZero = 0.5;
    constexpr double clinopyroxeneReactionConstantOne = 0.08;
    constexpr double lherzoliteMeltingExponent = 1.5;
    constexpr double harzburgiteMeltingExponent = 1.5;
    constexpr double bulkPartitionCoefficient = 1.0 / 9.0; // Shaw (1970) Eq. (11)

    const double pressureSquared = referencePressureGigapascals * referencePressureGigapascals;
    const double independentSolidusKelvin =
        solidusCoefficientZero + solidusCoefficientOne * referencePressureGigapascals +
        solidusCoefficientTwo * pressureSquared + celsiusToKelvinOffset;
    const double independentLherzoliteLiquidusKelvin =
        lherzoliteLiquidusCoefficientZero + lherzoliteLiquidusCoefficientOne * referencePressureGigapascals +
        lherzoliteLiquidusCoefficientTwo * pressureSquared + celsiusToKelvinOffset;
    const double independentLiquidusKelvin =
        liquidusCoefficientZero + liquidusCoefficientOne * referencePressureGigapascals +
        liquidusCoefficientTwo * pressureSquared + celsiusToKelvinOffset;
    const double clinopyroxeneReactionCoefficient =
        clinopyroxeneReactionConstantZero + clinopyroxeneReactionConstantOne * referencePressureGigapascals;
    const double independentClinopyroxeneExhaustionFraction =
        clinopyroxeneModalFraction / clinopyroxeneReactionCoefficient;
    const double independentClinopyroxeneExhaustionKelvin =
        independentSolidusKelvin +
        std::pow(independentClinopyroxeneExhaustionFraction, 1.0 / lherzoliteMeltingExponent) *
            (independentLherzoliteLiquidusKelvin - independentSolidusKelvin);

    auto evaluateIndependentKatzMeltFraction = [&](double equilibriumTemperatureKelvin) -> double {
        if (equilibriumTemperatureKelvin <= independentSolidusKelvin) {
            return 0.0;
        }
        if (equilibriumTemperatureKelvin >= independentLiquidusKelvin) {
            return 1.0;
        }
        if (equilibriumTemperatureKelvin <= independentClinopyroxeneExhaustionKelvin) {
            const double normalizedLherzolite =
                (equilibriumTemperatureKelvin - independentSolidusKelvin) /
                (independentLherzoliteLiquidusKelvin - independentSolidusKelvin);
            return std::pow(normalizedLherzolite, lherzoliteMeltingExponent);
        }
        const double normalizedHarzburgite =
            (equilibriumTemperatureKelvin - independentClinopyroxeneExhaustionKelvin) /
            (independentLiquidusKelvin - independentClinopyroxeneExhaustionKelvin);
        return independentClinopyroxeneExhaustionFraction +
               (1.0 - independentClinopyroxeneExhaustionFraction) *
                   std::pow(normalizedHarzburgite, harzburgiteMeltingExponent);
    };
    auto evaluateIndependentShawLiquidFelsic = [&](double sourceFelsicFraction, double equilibriumTemperatureKelvin) -> double {
        const double meltFraction = evaluateIndependentKatzMeltFraction(equilibriumTemperatureKelvin);
        return std::clamp(
            sourceFelsicFraction / (meltFraction + bulkPartitionCoefficient * (1.0 - meltFraction)),
            0.0,
            1.0
        );
    };

    struct BatchMeltingProbeCase {
        std::uint32_t cellIndex;
        double targetTemperatureKelvin;
        double sourceFelsicFraction;
        double initialConductiveLidMeters;
        bool expectZeroMeltExtraction;
    };

    constexpr std::size_t probeCaseCount = 9U;
    const BatchMeltingProbeCase probeCases[probeCaseCount] = {
        {100U, 1700.0, 0.10, 5.0, true},                                        // 0: subsolidus (F = 0)
        {2000U, independentSolidusKelvin, 0.10, 5.0, true},                     // 1: exact solidus 1761.525 K (F = 0)
        {4000U, 1765.0, 0.10, 5.0, false},                                      // 2: incipient lherzolite (F ~= 0.00189)
        {6000U, 1800.0, 0.10, 5.0, false},                                      // 3: mid-lherzolite branch (F ~= 0.06958)
        {8000U, independentClinopyroxeneExhaustionKelvin, 0.10, 5.0, false},    // 4: cpx-out knee (F = 5/26 ~= 0.19231)
        {10000U, 2000.0, 0.10, 70000.0, false},                                 // 5: mid-harzburgite branch (F ~= 0.44957)
        {12000U, independentLiquidusKelvin, 0.10, 70000.0, false},              // 6: exact liquidus 2186.15 K (F = 1, C_L = 0.10)
        {14000U, 2580.0, 0.10, 70000.0, false},                                 // 7: super-liquidus plume 2580 K (F = 1, C_L = 0.10)
        {16000U, 2000.0, 0.15, 70000.0, false},                                 // 8: enriched harzburgite (1.5x C_source check)
    };

    auto buildBatchMeltingWorld = [&]() {
        engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(95ULL);
        world.planetConfiguration.enableRadiativeCoolingToSpace = false;
        world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        world.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        world.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = true;
        world.planetConfiguration.interiorConfiguration.enableDifferentiationAndIsostasy = true;
        world.planetConfiguration.interiorConfiguration.upperMantleLateralDiffusivitySquareMetersPerSecond = 0.0;
        world.planetConfiguration.interiorConfiguration.lowerMantleLateralDiffusivitySquareMetersPerSecond = 0.0;
        world.planetConfiguration.interiorConfiguration.broadInhibitionDiffusivitySquareMetersPerSecond = 0.0;
        world.planetConfiguration.interiorConfiguration.rayleighBenardPlumeConductanceWattsPerSquareMeterKelvin = 0.0;
        world.initialPlanetState = planet::initializePlanetState(world.planetGrid, world.planetConfiguration);

        const auto& interiorConfiguration = world.planetConfiguration.interiorConfiguration;
        const auto primaryMaterial = world.initialPlanetState.primaryFluidMaterial;
        const double initialSourceMass =
            simulation::interior::computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(interiorConfiguration);
        const double initialFelsicMass =
            simulation::interior::computeInitialUpperMantleFelsicMassKilogramsPerSquareMeter(interiorConfiguration);
        const double coldSpecificEnthalpy =
            material::computeSpecificEnthalpyEquivalentKelvin(400.0, primaryMaterial);
        const auto coldPhaseEquilibrium =
            material::equilibratePhaseFromEnthalpy(coldSpecificEnthalpy, primaryMaterial);

        for (std::size_t caseIndex = 0U; caseIndex < probeCaseCount; ++caseIndex) {
            const BatchMeltingProbeCase& probeCase = probeCases[caseIndex];
            const std::uint32_t cellIndex = probeCase.cellIndex;
            const double fluidDepth = world.initialPlanetState.fluidDepthMeters[cellIndex];
            world.initialPlanetState.depthTemperatureProduct[cellIndex] = fluidDepth * coldSpecificEnthalpy;
            world.initialPlanetState.temperatureKelvin[cellIndex] = coldPhaseEquilibrium.temperatureKelvin;
            world.initialPlanetState.solidFraction[cellIndex] = coldPhaseEquilibrium.solidFraction;
            world.initialPlanetState.crustThicknessMeters[cellIndex] = probeCase.initialConductiveLidMeters;
            world.initialPlanetState.mantleTemperatureDeltaKelvin[cellIndex] =
                probeCase.targetTemperatureKelvin - interiorConfiguration.initialMantlePotentialTemperatureKelvin;
            world.initialPlanetState.chemicalCrustThicknessMeters[cellIndex] = 0.0;
            world.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex] = 0.0;
            world.initialPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex] = 0.0;
            world.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[cellIndex] =
                probeCase.sourceFelsicFraction * initialSourceMass - initialFelsicMass;
            world.initialPlanetState.crustFelsicFraction[cellIndex] = 0.0;
            world.initialPlanetState.crustBulkDensityKilogramsPerCubicMeter[cellIndex] =
                simulation::interior::computeCrustBulkDensityKilogramsPerCubicMeter(interiorConfiguration, 0.0);
        }
        world.currentPlanetState = world.initialPlanetState;
        world.isSimulationPaused = true;
        engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
        return world;
    };

    // 11a. 1-day GPU jump verifying independent Katz (2003) + Shaw (1970) expectations across all 9 probe cases.
    engine::world::SimulationWorldState singleDayWorld = buildBatchMeltingWorld();
    render::simulation::GpuSimulationEngine singleDayEngine;
    if (!singleDayEngine.initialize(graphicsDevice, singleDayWorld)) {
        return false;
    }
    {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        singleDayEngine.dispatchRadiativeTimeJump(commandBuffer, singleDayWorld, secondsPerDay);
        SDL_SubmitGPUCommandBuffer(commandBuffer);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    const bool singleDaySynced = singleDayEngine.syncCurrentPlanetStateBlocking(singleDayWorld);
    singleDayEngine.shutdown();
    if (!singleDaySynced) {
        return false;
    }

    const auto& dayConfiguration = singleDayWorld.planetConfiguration.interiorConfiguration;
    const auto& dayPlanetState = singleDayWorld.currentPlanetState;
    const double initialSourceMass =
        simulation::interior::computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(dayConfiguration);
    const double initialFelsicMass =
        simulation::interior::computeInitialUpperMantleFelsicMassKilogramsPerSquareMeter(dayConfiguration);

    double maximumAnalyticError = 0.0;
    double maximumTotalMassDrift = 0.0;
    double maximumFelsicMassDrift = 0.0;
    double measuredLiquidFelsic[probeCaseCount]{};
    double measuredCrustMass[probeCaseCount]{};
    bool subsolidusGuardsPassed = true;
    bool supersolidusExtractionPassed = true;

    for (std::size_t caseIndex = 0U; caseIndex < probeCaseCount; ++caseIndex) {
        const BatchMeltingProbeCase& probeCase = probeCases[caseIndex];
        const std::uint32_t cellIndex = probeCase.cellIndex;
        const double upperMantleTemperature =
            dayConfiguration.initialMantlePotentialTemperatureKelvin +
            dayPlanetState.mantleTemperatureDeltaKelvin[cellIndex];
        const double crustMass = dayPlanetState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex];
        const double liquidFelsicFraction = dayPlanetState.crustFelsicFraction[cellIndex];
        measuredCrustMass[caseIndex] = crustMass;
        measuredLiquidFelsic[caseIndex] = liquidFelsicFraction;

        if (probeCase.expectZeroMeltExtraction) {
            const bool lidGrewIndependently =
                dayPlanetState.crustThicknessMeters[cellIndex] > probeCase.initialConductiveLidMeters + 1.0e-4;
            const bool zeroChemicalExtraction =
                (crustMass == 0.0) &&
                (dayPlanetState.chemicalCrustThicknessMeters[cellIndex] == 0.0) &&
                (dayPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex] == 0.0);
            subsolidusGuardsPassed = subsolidusGuardsPassed && lidGrewIndependently && zeroChemicalExtraction;
        } else {
            supersolidusExtractionPassed = supersolidusExtractionPassed && (crustMass > 0.1);
            const double expectedLiquidFelsic =
                evaluateIndependentShawLiquidFelsic(probeCase.sourceFelsicFraction, upperMantleTemperature);
            maximumAnalyticError =
                std::max(maximumAnalyticError, std::abs(liquidFelsicFraction - expectedLiquidFelsic));
        }

        const double initialFelsicDelta = probeCase.sourceFelsicFraction * initialSourceMass - initialFelsicMass;
        const double totalMassDrift =
            std::abs(crustMass + dayPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex]) /
            std::max(crustMass, 1.0);
        const double felsicScale = std::max(crustMass * liquidFelsicFraction, std::abs(initialFelsicDelta));
        const double felsicMassDrift =
            std::abs(crustMass * liquidFelsicFraction +
                     (dayPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[cellIndex] - initialFelsicDelta)) /
            std::max(felsicScale, 1.0);
        maximumTotalMassDrift = std::max(maximumTotalMassDrift, totalMassDrift);
        maximumFelsicMassDrift = std::max(maximumFelsicMassDrift, felsicMassDrift);
    }

    const double enrichedSourceRatio = measuredLiquidFelsic[8] / std::max(measuredLiquidFelsic[5], 1.0e-9);
    const bool tableBoundariesExact =
        (std::abs(independentSolidusKelvin - 1761.525) < 1.0e-12) &&
        (std::abs(independentLherzoliteLiquidusKelvin - 1988.95) < 1.0e-12) &&
        (std::abs(independentLiquidusKelvin - 2186.15) < 1.0e-12);
    const bool monotonicSupersolidusCurve =
        (measuredLiquidFelsic[2] > measuredLiquidFelsic[3]) &&
        (measuredLiquidFelsic[3] > measuredLiquidFelsic[4]) &&
        (measuredLiquidFelsic[4] > measuredLiquidFelsic[5]) &&
        (measuredLiquidFelsic[5] > measuredLiquidFelsic[6]);

    // 11b. Timestep semigroup consistency:
    //      (i) 1x10d vs 10x1d AND
    //      (ii) 1x1mo (single 30.4375-day GPU dispatch) vs 30x1d + 10.5h (31 sub-dispatches).
    auto runBatchMeltingSchedule = [&](const std::vector<double>& stepDurationsSeconds,
                                       engine::world::SimulationWorldState& outputWorld) -> bool {
        outputWorld = buildBatchMeltingWorld();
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

    engine::world::SimulationWorldState worldSingleTenDays, worldTenSingleDays, worldSingleMonth, worldSplitMonth;
    std::vector<double> tenDailySteps(10U, secondsPerDay);
    std::vector<double> splitMonthSteps(30U, secondsPerDay);
    splitMonthSteps.push_back(canonicalMonthSeconds - 30.0 * secondsPerDay);
    if (!runBatchMeltingSchedule({10.0 * secondsPerDay}, worldSingleTenDays) ||
        !runBatchMeltingSchedule(tenDailySteps, worldTenSingleDays) ||
        !runBatchMeltingSchedule({canonicalMonthSeconds}, worldSingleMonth) ||
        !runBatchMeltingSchedule(splitMonthSteps, worldSplitMonth)) {
        return false;
    }

    double maximumTenDayFelsicDifference = 0.0;
    double maximumOneMonthFelsicDifference = 0.0;
    double maximumOneMonthMassRelativeDifference = 0.0;
    bool multiStepSubsolidusZero = true;
    for (std::size_t caseIndex = 0U; caseIndex < probeCaseCount; ++caseIndex) {
        const BatchMeltingProbeCase& probeCase = probeCases[caseIndex];
        const std::uint32_t cellIndex = probeCase.cellIndex;
        maximumTenDayFelsicDifference = std::max(
            maximumTenDayFelsicDifference,
            std::abs(worldSingleTenDays.currentPlanetState.crustFelsicFraction[cellIndex] -
                     worldTenSingleDays.currentPlanetState.crustFelsicFraction[cellIndex])
        );
        maximumOneMonthFelsicDifference = std::max(
            maximumOneMonthFelsicDifference,
            std::abs(worldSingleMonth.currentPlanetState.crustFelsicFraction[cellIndex] -
                     worldSplitMonth.currentPlanetState.crustFelsicFraction[cellIndex])
        );
        const double singleMonthMass =
            worldSingleMonth.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex];
        const double splitMonthMass =
            worldSplitMonth.currentPlanetState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex];
        if (probeCase.expectZeroMeltExtraction) {
            multiStepSubsolidusZero =
                multiStepSubsolidusZero && (singleMonthMass == 0.0) && (splitMonthMass == 0.0);
        } else {
            maximumOneMonthMassRelativeDifference = std::max(
                maximumOneMonthMassRelativeDifference,
                std::abs(singleMonthMass - splitMonthMass) / std::max(singleMonthMass, 1.0)
            );
        }
    }

    const bool batchMeltingContractPassed =
        tableBoundariesExact &&
        subsolidusGuardsPassed &&
        multiStepSubsolidusZero &&
        supersolidusExtractionPassed &&
        monotonicSupersolidusCurve &&
        (maximumAnalyticError < 1.0e-5) &&
        (std::abs(measuredLiquidFelsic[2] - 0.88660341) < 1.0e-4) &&
        (std::abs(measuredLiquidFelsic[3] - 0.57815588) < 1.0e-4) &&
        (std::abs(measuredLiquidFelsic[4] - (39.0 / 110.0)) < 1.0e-4) &&
        (std::abs(measuredLiquidFelsic[5] - 0.19579825) < 1.0e-4) &&
        (std::abs(measuredLiquidFelsic[6] - 0.10) < 1.0e-6) &&
        (std::abs(measuredLiquidFelsic[7] - 0.10) < 1.0e-6) &&
        (std::abs(enrichedSourceRatio - 1.5) < 1.0e-4) &&
        (maximumTotalMassDrift < 1.0e-6) &&
        (maximumFelsicMassDrift < 1.0e-6) &&
        (maximumTenDayFelsicDifference < 1.0e-6) &&
        (maximumOneMonthFelsicDifference < 1.0e-5) &&
        (maximumOneMonthMassRelativeDifference < 1.0e-4);

    std::printf(
        "[test-gpu] #95 review P1 Katz(2003)+Shaw(1970) GPU: subsol(1700K=%.1fkg, 1761.525K=%.1fkg) | "
        "lherz(1765K=%.5f, 1800K=%.5f) | cpxOut(1837.30K=%.5f) | harz(2000K=%.5f, enriched=%.5f ratio=%.5f) | "
        "liq(2186.15K=%.5f, 2580K=%.5f) | analyticErr=%.2e | massDrift=%.2e/%.2e | stepDiff(10d=%.2e 1mo=%.2e mass=%.2e)\n",
        measuredCrustMass[0], measuredCrustMass[1],
        measuredLiquidFelsic[2], measuredLiquidFelsic[3],
        measuredLiquidFelsic[4],
        measuredLiquidFelsic[5], measuredLiquidFelsic[8], enrichedSourceRatio,
        measuredLiquidFelsic[6], measuredLiquidFelsic[7],
        maximumAnalyticError, maximumTotalMassDrift, maximumFelsicMassDrift,
        maximumTenDayFelsicDifference, maximumOneMonthFelsicDifference, maximumOneMonthMassRelativeDifference
    );
    if (!batchMeltingContractPassed) {
        std::fprintf(stderr, "[test-gpu] FAILED (#95 review P1 Katz 2003 + Shaw 1970 batch melting contract)\n");
        return false;
    }
    return true;
}

} // namespace derivean::application::test::interior::differentiation
