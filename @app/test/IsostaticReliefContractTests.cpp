#include "IsostaticReliefContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "gpu/fn/TransferGpuBuffer.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::application::test {
namespace {

bool verifyIsostaticReliefCycle(
    const render::device::GraphicsDevice& graphicsDevice,
    bool startWithLiveStep
) {
    auto world = engine::world::createInitialSimulationWorld(153ULL);
    auto& configuration = world.planetConfiguration;
    configuration.surfaceGravityMetersPerSecondSquared = 0.0;
    configuration.enableRadiativeCoolingToSpace = false;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;

    auto& interior = configuration.interiorConfiguration;
    interior.enableRadiogenicDecay = false;
    interior.enableCrustalGrowth = false;
    interior.enableMantleConvectionAndPlumes = false;
    interior.crustThermalConductivityWattsPerMeterKelvin = 0.0;
    interior.initialMantlePotentialTemperatureKelvin = 1500.0;
    interior.upperMantleInitialTemperatureOffsetKelvin = 0.0;
    interior.initialCrustThicknessMeters = 0.0;
    interior.maximumIsostaticReliefMeters = 9000.0;
    interior.mantleThermalExpansivityPerKelvin = 3.0e-5;
    interior.plumeDynamicSwellDepthMeters = 120000.0;

    // With no crust or heat exchanges, a +/-50 K pulse requests +/-180 m of thermal swell.
    // The outer two columns have only 100 m of remaining relief; the inner two are unclipped controls.
    constexpr std::array initialBedrockMeters{8900.0, -8900.0, 8000.0, -8000.0};
    constexpr std::array pulseKelvin{50.0, -50.0, 50.0, -50.0};
    constexpr std::array pulseBedrockMeters{9000.0, -9000.0, 8180.0, -8180.0};
    constexpr std::array pulseAppliedOffsetMeters{100.0, -100.0, 180.0, -180.0};
    constexpr std::array restoredOffsetMeters{0.0, 0.0, 0.0, 0.0};
    world.initialPlanetState = simulation::planet::initializePlanetState(world.planetGrid, configuration);
    for (std::size_t columnIndex = 0; columnIndex < initialBedrockMeters.size(); ++columnIndex) {
        world.initialPlanetState.bedrockElevationMeters[columnIndex] = initialBedrockMeters[columnIndex];
        world.initialPlanetState.isostaticElevationMeters[columnIndex] = 0.0;
        world.initialPlanetState.mantleTemperatureDeltaKelvin[columnIndex] = pulseKelvin[columnIndex];
    }
    world.currentPlanetState = world.initialPlanetState;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, world)) {
        return false;
    }
    auto* gpuDevice = graphicsDevice.deviceHandle();
    std::vector<engine::gpu::GpuPlanetCellState> planetCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> mantleCells;
    const auto advance = [&](bool liveStep) {
        auto* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
        if (commandBuffer == nullptr) {
            return false;
        }
        if (liveStep) {
            const double stepSeconds = engine::world::consumeFrameSimulationDeltaSeconds(world, 1.0 / 60.0);
            simulationEngine.dispatchFrameSimulation(
                commandBuffer, world, stepSeconds, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
        } else {
            simulationEngine.dispatchRadiativeTimeJump(commandBuffer, world, 3600.0);
        }
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        simulationEngine.trackSubmittedFence(fence, false, &world);
        return fence != nullptr && simulationEngine.downloadActivePlanetAndMantleStates(planetCells, mantleCells);
    };
    const auto checkColumns = [&](const char* stage, const auto& expectedBedrock, const auto& expectedOffset) {
        // One centimetre covers the FP32 rounding of several passes on kilometre-scale elevations.
        constexpr double toleranceMeters = 0.01;
        bool passed = true;
        for (std::size_t columnIndex = 0; columnIndex < initialBedrockMeters.size(); ++columnIndex) {
            const double bedrock = planetCells[columnIndex].bedrockElevationMeters;
            const double appliedOffset = mantleCells[columnIndex].isostaticBedrockOffsetMeters;
            const bool columnPassed =
                std::abs(bedrock - expectedBedrock[columnIndex]) <= toleranceMeters &&
                std::abs(appliedOffset - expectedOffset[columnIndex]) <= toleranceMeters;
            std::printf(
                "[test-gpu] #153 %s-first %s column %zu: bedrock %.3f / %.3f m, offset %.3f / %.3f m (%s)\n",
                startWithLiveStep ? "live" : "jump", stage, columnIndex,
                bedrock, expectedBedrock[columnIndex], appliedOffset, expectedOffset[columnIndex],
                columnPassed ? "PASS" : "FAIL"
            );
            passed = passed && columnPassed;
        }
        return passed;
    };

    if (!advance(startWithLiveStep)) {
        return false;
    }
    const bool pulsePassed = checkColumns("pulse", pulseBedrockMeters, pulseAppliedOffsetMeters);
    if (!advance(!startWithLiveStep)) {
        return false;
    }
    const bool holdPassed = checkColumns("hold", pulseBedrockMeters, pulseAppliedOffsetMeters);

    // Remove the forcing from the active planet cells and leave the evolved relief and mantle ledger intact.
    for (std::size_t columnIndex = 0; columnIndex < initialBedrockMeters.size(); ++columnIndex) {
        planetCells[columnIndex].mantleTemperatureDeltaHigh = 0.0f;
        planetCells[columnIndex].mantleTemperatureDeltaLow = 0.0f;
    }
    const auto planetByteCount = static_cast<std::uint32_t>(planetCells.size() * sizeof(planetCells.front()));
    const SDL_GPUTransferBufferCreateInfo uploadDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, planetByteCount, 0U};
    auto* uploadBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &uploadDescription);
    if (uploadBuffer == nullptr) {
        return false;
    }
    const bool forcingRestored = render::simulation::uploadBufferBlocking(
        gpuDevice, simulationEngine.activePlanetCellStateBuffer(), uploadBuffer, planetCells.data(), planetByteCount
    );
    SDL_ReleaseGPUTransferBuffer(gpuDevice, uploadBuffer);
    if (!forcingRestored || !advance(!startWithLiveStep)) {
        return false;
    }
    const bool restoredPassed = checkColumns("restored", initialBedrockMeters, restoredOffsetMeters);
    return pulsePassed && holdPassed && restoredPassed;
}

} // namespace

bool verifyIsostaticReliefBounds(const render::device::GraphicsDevice& graphicsDevice) {
    const bool liveFirstPassed = verifyIsostaticReliefCycle(graphicsDevice, true);
    const bool jumpFirstPassed = verifyIsostaticReliefCycle(graphicsDevice, false);
    return liveFirstPassed && jumpFirstPassed;
}

} // namespace derivean::application::test
