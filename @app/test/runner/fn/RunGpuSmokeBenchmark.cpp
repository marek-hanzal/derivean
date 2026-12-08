#include "runner/fn/RunGpuSmokeBenchmark.hpp"

#include "clock/warp/OrbitalJumpPreview.hpp"
#include "runner/fn/RunGpuContractSuites.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {
namespace {

bool runPlanetBenchmark(render::device::GraphicsDevice& graphicsDevice) {
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    render::simulation::GpuSimulationEngine simulation;
    OrbitalJumpPreview preview(graphicsDevice);
    if (!preview.isReady() || !simulation.initialize(graphicsDevice, world)) {
        return false;
    }

    constexpr std::uint32_t frameCount = 30U;
    const auto start = std::chrono::steady_clock::now();
    for (std::uint32_t frameIndex = 0U; frameIndex < frameCount; ++frameIndex) {
        auto* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            return false;
        }
        const double stepSeconds = engine::world::consumeFrameSimulationDeltaSeconds(world, 1.0 / 60.0);
        const bool recorded = simulation.dispatchFrameSimulation(
            commandBuffer, world, stepSeconds, frameIndex + 1U == frameCount
        ) && preview.record(commandBuffer, simulation, world);
        if (!recorded) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            simulation.trackSubmittedFence(nullptr);
            return false;
        }
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        simulation.trackSubmittedFence(fence);
        if (fence == nullptr) {
            return false;
        }
    }
    simulation.pollCompletedReadbacks(world, true);
    const double meanFrameMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count() / frameCount;
    const auto& diagnostics = world.latestPlanetDiagnostics;
    const bool passed = diagnostics.completedStepCount == frameCount &&
        std::abs(diagnostics.relativeMassDrift) < 1.0e-5 &&
        std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-9;
    std::printf(
        "[gpu-tests] live globe: %.3f ms/frame (%u frames), mass drift %+.2e, energy drift %+.2e (%s)\n",
        meanFrameMilliseconds, frameCount, diagnostics.relativeMassDrift, diagnostics.relativeEnergyBudgetDrift,
        passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace

bool runGpuSmokeBenchmark(render::device::GraphicsDevice& graphicsDevice, SDL_Window* window) {
    const bool benchmarkPassed = runPlanetBenchmark(graphicsDevice);
    const auto contracts = runFullGpuContracts({graphicsDevice, window});
    const bool passed = benchmarkPassed && contracts.passed;
    std::printf("[gpu-tests] OK=%s", passed ? "true" : "false");
    printGpuContractSummary(contracts);
    std::printf("\n");
    return passed;
}

} // namespace derivean::application::test
