// Cohesive crust-age GPU contracts for precision, replay, and differentiation (310 lines).
#include "GpuContractTests.hpp"

#include "gpu/fn/GpuCrustAgeEncoding.hpp"

#include "interior/lithosphere/fn/ComputeLithosphereProperties.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL.h>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <iterator>
#include <optional>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr double liveStepSeconds = 1.0 / 60.0;
constexpr unsigned int liveStepCount = 60U;
constexpr double secondsPerJulianYear = 365.25 * 86400.0;
constexpr double macroStepSeconds = 1000.0 * secondsPerJulianYear;
constexpr double seededAgesSeconds[] = {0.125, 8.0 * 86400.0, 0x1p32 - 0.5, 4.5e9 * secondsPerJulianYear};

double crustAgeDifferenceSeconds(
    const engine::gpu::GpuPlanetMantleLayerState& later,
    const engine::gpu::GpuPlanetMantleLayerState& earlier
) {
    // Subtract the words first so binary64 can resolve one second at 4.5 Gyr.
    return (static_cast<double>(later.crustAgeWholeSecondsHigh) - earlier.crustAgeWholeSecondsHigh) * 0x1p32 +
        (static_cast<double>(later.crustAgeWholeSecondsLow) - earlier.crustAgeWholeSecondsLow) +
        (static_cast<double>(later.crustAgeFractionalSeconds) - earlier.crustAgeFractionalSeconds) * 0x1p-32;
}

bool submitAndWait(
    SDL_GPUDevice* device,
    SDL_GPUCommandBuffer* buffer,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& world
) {
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(buffer);
    const bool completed = fence != nullptr && SDL_WaitForGPUFences(device, true, &fence, 1U);
    simulationEngine.trackSubmittedFence(fence, false, &world);
    return completed;
}

engine::world::SimulationWorldState makeCrustAgeWorld(
    double mantleTemperatureKelvin, double volcanicExtractionRate
) {
    auto world = engine::world::createInitialSimulationWorld(167ULL);
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
    world.isSimulationPaused = false;
    auto& configuration = world.planetConfiguration;
    configuration.initialMeanTemperatureKelvin = 1050.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.enableRadiativeCoolingToSpace = false;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    auto& interior = configuration.interiorConfiguration;
    interior.initialMantlePotentialTemperatureKelvin = mantleTemperatureKelvin;
    interior.crustThermalConductivityWattsPerMeterKelvin = 0.0;
    interior.enableRadiogenicDecay = false;
    interior.enableCrustalGrowth = false;
    interior.enableMantleConvectionAndPlumes = false;
    // Exclude later delamination so the final mass directly gives the surviving fraction.
    interior.crustalReworkingTemperatureThresholdKelvin = 3200.0;
    interior.primaryCrustExtractionFraction = 0.0;
    interior.plumeVolcanicExtractionRateMetersPerSecondAt100K = volcanicExtractionRate;
    interior.initialMantlePerturbationRmsKelvin = 0.0;
    world.initialPlanetState = simulation::planet::initializePlanetState(world.planetGrid, configuration);
    for (std::size_t cellIndex = 0U; cellIndex < std::size(seededAgesSeconds); ++cellIndex) {
        world.initialPlanetState.crustAgeSeconds[cellIndex] = seededAgesSeconds[cellIndex];
        world.initialPlanetState.chemicalCrustThicknessMeters[cellIndex] = 1000.0;
        world.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex] = 3'300'000.0;
    }
    engine::world::setWorldSimulationClockSeconds(world, 4.5e9 * secondsPerJulianYear);
    world.initialPlanetState.elapsedTimeSeconds = world.elapsedSimulationSeconds;
    world.initialPlanetState.elapsedSimulationClock = world.elapsedSimulationClock;
    world.currentPlanetState = world.initialPlanetState;
    return world;
}

bool runCrustAgeSequence(
    const render::device::GraphicsDevice& graphicsDevice,
    std::vector<engine::gpu::GpuPlanetMantleLayerState>& finalLayers
) {
    auto world = makeCrustAgeWorld(1050.0, 0.0);
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, world)) {
        return false;
    }

    auto* device = graphicsDevice.deviceHandle();
    std::vector<engine::gpu::GpuPlanetCellState> cells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> before;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> afterLive;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> afterMacro;
    if (!simulationEngine.downloadActivePlanetAndMantleStates(cells, before)) {
        return false;
    }

    const auto advanceLiveSecond = [&]() {
        auto* buffer = SDL_AcquireGPUCommandBuffer(device);
        if (buffer == nullptr) {
            return false;
        }
        simulationEngine.beginFrameSubmission(buffer, world);
        for (unsigned int step = 0U; step < liveStepCount; ++step) {
            const double seconds = engine::world::consumeFrameSimulationDeltaSeconds(world, liveStepSeconds);
            simulationEngine.dispatchFrameSimulation(
                buffer, world, seconds, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
        }
        return submitAndWait(device, buffer, simulationEngine, world);
    };
    if (!advanceLiveSecond() || !simulationEngine.downloadActivePlanetAndMantleStates(cells, afterLive) ||
        !simulationEngine.syncCurrentPlanetStateBlocking(world)) {
        return false;
    }

    // 60 packed steps can each lose less than one 2^-32 s quantum.
    constexpr double liveToleranceSeconds = 1.0e-7;
    bool correctAges = true;
    for (std::size_t cellIndex = 0U; cellIndex < std::size(seededAgesSeconds); ++cellIndex) {
        const double ageIncreaseSeconds = crustAgeDifferenceSeconds(afterLive[cellIndex], before[cellIndex]);
        std::printf("[test-gpu] #167 at %.9g s: 60 live ticks add %.9f s\n", seededAgesSeconds[cellIndex], ageIncreaseSeconds);
        correctAges = correctAges && std::abs(ageIncreaseSeconds - 1.0) < liveToleranceSeconds;
    }
    if (!correctAges || std::abs(world.currentPlanetState.crustAgeSeconds[1] - (seededAgesSeconds[1] + 1.0)) >=
        liveToleranceSeconds || world.completedSimulationSteps != liveStepCount) {
        std::fprintf(stderr, "[test-gpu] #167 live aging or CPU readback disagrees with elapsed time\n");
        return false;
    }

    engine::world::queueOrbitalTimeWarpDuration(world, macroStepSeconds);
    auto* buffer = SDL_AcquireGPUCommandBuffer(device);
    if (buffer == nullptr) {
        return false;
    }
    simulationEngine.beginFrameSubmission(buffer, world);
    const auto macroSteps = simulationEngine.dispatchOrbitalTimeWarpBudget(buffer, world, 0.0, 1U);
    if (!submitAndWait(device, buffer, simulationEngine, world) || macroSteps != 1U ||
        !simulationEngine.downloadActivePlanetAndMantleStates(cells, afterMacro) || !advanceLiveSecond() ||
        !simulationEngine.downloadActivePlanetAndMantleStates(cells, finalLayers)) {
        return false;
    }

    for (std::size_t cellIndex = 0U; cellIndex < std::size(seededAgesSeconds); ++cellIndex) {
        const double macroIncreaseSeconds = crustAgeDifferenceSeconds(afterMacro[cellIndex], afterLive[cellIndex]);
        const double secondLiveIncreaseSeconds = crustAgeDifferenceSeconds(finalLayers[cellIndex], afterMacro[cellIndex]);
        if (macroIncreaseSeconds != macroStepSeconds || std::abs(secondLiveIncreaseSeconds - 1.0) >= liveToleranceSeconds) {
            std::fprintf(stderr, "[test-gpu] #167 cell %zu: macro %.9f s, second live %.9f s\n",
                cellIndex, macroIncreaseSeconds, secondLiveIncreaseSeconds);
            return false;
        }
    }
    return true;
}

bool verifyAgeDilution(const render::device::GraphicsDevice& graphicsDevice) {
    auto world = makeCrustAgeWorld(2050.0, 1.0e-3);
    for (std::size_t cellIndex = 0U; cellIndex < std::size(seededAgesSeconds); ++cellIndex) {
        world.initialPlanetState.mantleTemperatureDeltaKelvin[cellIndex] = 200.0;
    }
    world.currentPlanetState = world.initialPlanetState;
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, world)) {
        return false;
    }

    auto* device = graphicsDevice.deviceHandle();
    engine::world::queueOrbitalTimeWarpDuration(world, macroStepSeconds);
    auto* buffer = SDL_AcquireGPUCommandBuffer(device);
    if (buffer == nullptr) {
        return false;
    }
    const auto macroSteps = simulationEngine.dispatchOrbitalTimeWarpBudget(buffer, world, 0.0, 1U);
    std::vector<engine::gpu::GpuPlanetCellState> cells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> layers;
    if (!submitAndWait(device, buffer, simulationEngine, world) || macroSteps != 1U ||
        !simulationEngine.downloadActivePlanetAndMantleStates(cells, layers)) {
        return false;
    }

    // Surviving old crust carries its time-integrated age and freshly extracted crust starts at zero.
    // Allow two binary32 rounding units for the kernel's mass ratio, independent of the age encoding.
    constexpr double relativeTolerance = 2.0 * 0x1p-23;
    for (std::size_t cellIndex = 0U; cellIndex < std::size(seededAgesSeconds); ++cellIndex) {
        const double oldMass = world.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex];
        const double newMass = layers[cellIndex].chemicalCrustMassKilogramsPerSquareMeter;
        const double expectedAgeSeconds = (seededAgesSeconds[cellIndex] + macroStepSeconds) * (oldMass / newMass);
        const double measuredAgeSeconds = engine::gpu::readGpuPlanetCrustAgeSeconds(layers[cellIndex]);
        if (newMass <= oldMass || std::abs(measuredAgeSeconds - expectedAgeSeconds) > expectedAgeSeconds * relativeTolerance) {
            std::fprintf(stderr, "[test-gpu] #167 dilution at cell %zu: mass %.9g -> %.9g, age %.12g (expected %.12g)\n",
                cellIndex, oldMass, newMass, measuredAgeSeconds, expectedAgeSeconds);
            return false;
        }
    }
    return true;
}

bool verifyMoltenCrustAgeReset(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double seededAgeSeconds = 1.0e8 * secondsPerJulianYear + 0.5;
    constexpr double moltenTemperatureKelvin = 1900.0;
    constexpr double lockedTemperatureKelvin = 1050.0;
    constexpr double seededCrustMass = 3'300'000.0;
    constexpr double plumeTemperatureDeltaKelvin = 200.0;
    constexpr struct Scenario {
        const char* description;
        double surfaceTemperatureKelvin;
        double mantleTemperatureDeltaKelvin;
        double initialCrustMass;
        std::optional<double> remainingMeltSupply;
    } scenarios[] = {
        {"molten without plume", moltenTemperatureKelvin, -100.0, 0.0, 0.0},
        {"molten with depleted plume", moltenTemperatureKelvin, plumeTemperatureDeltaKelvin, 0.0, 0.0},
        {"molten with fertile plume", moltenTemperatureKelvin, plumeTemperatureDeltaKelvin, seededCrustMass, std::nullopt},
        {"locked with depleted plume", lockedTemperatureKelvin, plumeTemperatureDeltaKelvin, seededCrustMass, 0.0},
        {"molten with sub-ULP melt supply", moltenTemperatureKelvin, plumeTemperatureDeltaKelvin, 0.0, 0.25},
    };

    auto world = makeCrustAgeWorld(2050.0, 1.0e-3);
    auto& initialState = world.initialPlanetState;
    const double fullSourceMass = simulation::interior::computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(
        world.planetConfiguration.interiorConfiguration
    );
    for (std::size_t cellIndex = 0U; cellIndex < std::size(scenarios); ++cellIndex) {
        const auto& scenario = scenarios[cellIndex];
        const double specificEnthalpy = simulation::material::computeSpecificEnthalpyEquivalentKelvin(
            scenario.surfaceTemperatureKelvin, initialState.primaryFluidMaterial
        );
        const auto phase = simulation::material::equilibratePhaseFromEnthalpy(specificEnthalpy, initialState.primaryFluidMaterial);
        initialState.temperatureKelvin[cellIndex] = phase.temperatureKelvin;
        initialState.solidFraction[cellIndex] = phase.solidFraction;
        initialState.cellMaterialIdentifiers[cellIndex] = phase.effectiveMaterialIdentifier;
        initialState.depthTemperatureProduct[cellIndex] = initialState.fluidDepthMeters[cellIndex] * specificEnthalpy;
        initialState.crustAgeSeconds[cellIndex] = seededAgeSeconds;
        initialState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex] = scenario.initialCrustMass;
        initialState.chemicalCrustThicknessMeters[cellIndex] = scenario.initialCrustMass > 0.0 ? 1000.0 : 0.0;
        initialState.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex] = -scenario.initialCrustMass;
        initialState.mantleTemperatureDeltaKelvin[cellIndex] = scenario.mantleTemperatureDeltaKelvin;
        initialState.upperMantleDepletedMeltMassKilogramsPerSquareMeter[cellIndex] =
            scenario.remainingMeltSupply ? fullSourceMass - *scenario.remainingMeltSupply : 0.0;
    }
    world.currentPlanetState = initialState;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, world)) {
        return false;
    }
    auto* device = graphicsDevice.deviceHandle();
    engine::world::queueOrbitalTimeWarpDuration(world, macroStepSeconds);
    auto* buffer = SDL_AcquireGPUCommandBuffer(device);
    if (buffer == nullptr) {
        return false;
    }
    const auto macroSteps = simulationEngine.dispatchOrbitalTimeWarpBudget(buffer, world, 0.0, 1U);
    std::vector<engine::gpu::GpuPlanetCellState> cells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> layers;
    if (!submitAndWait(device, buffer, simulationEngine, world) || macroSteps != 1U ||
        !simulationEngine.downloadActivePlanetAndMantleStates(cells, layers)) {
        return false;
    }

    bool passed = true;
    for (std::size_t cellIndex = 0U; cellIndex < std::size(scenarios); ++cellIndex) {
        const auto& scenario = scenarios[cellIndex];
        const auto& layer = layers[cellIndex];
        const bool expectedLocked = scenario.surfaceTemperatureKelvin == lockedTemperatureKelvin;
        const bool locked = cells[cellIndex].solidFraction >= simulation::material::rheologicalLockupSolidFraction;
        const double age = engine::gpu::readGpuPlanetCrustAgeSeconds(layer);
        const double expectedAge = expectedLocked ? seededAgeSeconds + macroStepSeconds : 0.0;
        const double crustMass = layer.chemicalCrustMassKilogramsPerSquareMeter;
        const double columnMassChange = crustMass + layer.mantleSourceMassDeltaKilogramsPerSquareMeter;
        std::printf("[test-gpu] #344 %s: %.3f K, solid fraction %.3f, crust mass %.9g, age %.17g s (expected %.17g)\n",
            scenario.description, cells[cellIndex].temperatureKelvin, cells[cellIndex].solidFraction, crustMass, age, expectedAge);
        const bool crustMassMatchesSupply = scenario.remainingMeltSupply
            ? crustMass == scenario.initialCrustMass + *scenario.remainingMeltSupply
            : crustMass > scenario.initialCrustMass;
        passed &= locked == expectedLocked && age == expectedAge &&
            std::abs(cells[cellIndex].temperatureKelvin - scenario.surfaceTemperatureKelvin) < 0.01 &&
            std::abs(cells[cellIndex].solidFraction - initialState.solidFraction[cellIndex]) < 0.0001 &&
            crustMassMatchesSupply &&
            std::abs(columnMassChange) <= crustMass * 0x1p-22;
    }
    return passed;
}

} // namespace

bool verifyCrustAgePrecision(const render::device::GraphicsDevice& graphicsDevice) {
    std::vector<engine::gpu::GpuPlanetMantleLayerState> firstRun;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> replayRun;
    if (!runCrustAgeSequence(graphicsDevice, firstRun) || !runCrustAgeSequence(graphicsDevice, replayRun) ||
        firstRun.size() != replayRun.size() ||
        std::memcmp(firstRun.data(), replayRun.data(), firstRun.size() * sizeof(firstRun.front())) != 0) {
        std::fprintf(stderr, "[test-gpu] #167 crust age or same-backend replay failed\n");
        return false;
    }
    return verifyAgeDilution(graphicsDevice) && verifyMoltenCrustAgeReset(graphicsDevice);
}

} // namespace derivean::application::test
