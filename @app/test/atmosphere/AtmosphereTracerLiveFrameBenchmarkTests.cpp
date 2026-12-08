#include "atmosphere/AtmosphereTracerContractTests.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "atmosphere/fixture/AtmosphereTracerTestHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <SDL3/SDL_gpu.h>
#include <chrono>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

bool verifyActiveAtmosphereTracerLiveFrameBenchmark(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 38592ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = true;
    options.initialMeanTemperatureKelvin = 300.0;
    options.referenceFluidDepthMeters = 25.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.enableAtmosphericTracerTransport = true;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    seedLocalizedEruptionPlume(worldState);
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid, worldState.planetConfiguration, worldState.initialPlanetState
    );

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    constexpr std::uint32_t warmupFrameCount = 2U;
    constexpr std::uint32_t measuredFrameCount = 30U;
    const auto submitSingleLiveFrame = [&](bool requestReadback) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        const double stepDeltaSeconds = engine::world::consumeFrameSimulationDeltaSeconds(worldState, 1.0 / 60.0);
        if (!simulationEngine.dispatchFrameSimulation(commandBuffer, worldState, stepDeltaSeconds, requestReadback)) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            simulationEngine.trackSubmittedFence(nullptr);
            return false;
        }
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        simulationEngine.trackSubmittedFence(fence);
        return fence != nullptr;
    };

    for (std::uint32_t warmupIndex = 0U; warmupIndex < warmupFrameCount; ++warmupIndex) {
        if (!submitSingleLiveFrame(false)) {
            simulationEngine.shutdown();
            return false;
        }
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    const auto startTime = std::chrono::steady_clock::now();
    for (std::uint32_t frameIndex = 0U; frameIndex < measuredFrameCount; ++frameIndex) {
        if (!submitSingleLiveFrame(frameIndex + 1U == measuredFrameCount)) {
            simulationEngine.shutdown();
            return false;
        }
    }
    simulationEngine.pollCompletedReadbacks(worldState, true);
    const double meanFrameMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startTime).count() /
        static_cast<double>(measuredFrameCount);
    simulationEngine.shutdown();

    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const bool passed =
        diagnostics.completedStepCount == static_cast<std::uint64_t>(warmupFrameCount + measuredFrameCount) &&
        diagnostics.hasActiveAirborneOrPendingAtmosphereTracer &&
        std::abs(diagnostics.relativeAtmosphereTracerMassDrift) < 1.0e-8 &&
        std::abs(diagnostics.relativeAtmosphereTracerEnthalpyDrift) < 1.0e-8 &&
        std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-8;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-tracer] FAILED (active live frame benchmark): steps=%llu active=%d "
            "tracerDrift=%.2e/%.2e energyDrift=%.2e\n",
            static_cast<unsigned long long>(diagnostics.completedStepCount),
            diagnostics.hasActiveAirborneOrPendingAtmosphereTracer ? 1 : 0,
            diagnostics.relativeAtmosphereTracerMassDrift,
            diagnostics.relativeAtmosphereTracerEnthalpyDrift,
            diagnostics.relativeEnergyBudgetDrift
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-tracer] active #385 live frame (atmosphere+dynamics+tracer, %u cells): "
        "%.3f ms/frame (%u frames), tracerMassDrift=%+.2e, energyDrift=%+.2e\n",
        worldState.planetGrid.totalCellCount,
        meanFrameMilliseconds,
        measuredFrameCount,
        diagnostics.relativeAtmosphereTracerMassDrift,
        diagnostics.relativeEnergyBudgetDrift
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
