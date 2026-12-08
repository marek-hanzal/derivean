#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "runner/fn/SubmitSimulationFrame.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test::atmosphere {

namespace {

template <typename Element>
bool buffersBitIdentical(const std::vector<Element>& first, const std::vector<Element>& second) noexcept {
    return !first.empty() && first.size() == second.size() &&
           std::memcmp(first.data(), second.data(), first.size() * sizeof(Element)) == 0;
}

bool executeDynamicsFrame(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds
) {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    if (!simulationEngine.beginFrameSubmission(commandBuffer, worldState)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        simulationEngine.trackSubmittedFence(nullptr);
        return false;
    }
    engine::world::advanceWorldSimulationClock(worldState, stepDeltaSeconds);
    ++worldState.completedSimulationSteps;
    if (!simulationEngine.dispatchFrameSimulation(commandBuffer, worldState, stepDeltaSeconds, true)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        simulationEngine.trackSubmittedFence(nullptr);
        return false;
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    simulationEngine.trackSubmittedFence(fence);
    simulationEngine.pollCompletedReadbacks(worldState, true);
    return fence != nullptr && !simulationEngine.hasUnresolvedFrameSubmission();
}

} // namespace

bool verifyAtmosphereDynamicsNullFenceRollback(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 3845ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = true;
    options.initialMeanTemperatureKelvin = 320.0;
    options.referenceFluidDepthMeters = 200.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;

    engine::world::SimulationWorldState controlWorld = createAtmosphereContractWorld(options);
    engine::world::SimulationWorldState rollbackWorld = createAtmosphereContractWorld(options);

    render::simulation::GpuSimulationEngine controlEngine;
    render::simulation::GpuSimulationEngine rollbackEngine;
    if (!controlEngine.initialize(graphicsDevice, controlWorld) ||
        !rollbackEngine.initialize(graphicsDevice, rollbackWorld)) {
        controlEngine.shutdown();
        rollbackEngine.shutdown();
        return false;
    }

    // Establish identical dynamic multi-substep baseline across both engines.
    constexpr double baselineStepSeconds = 3600.0;
    for (int frameIndex = 0; frameIndex < 2; ++frameIndex) {
        if (!executeDynamicsFrame(graphicsDevice, controlEngine, controlWorld, baselineStepSeconds) ||
            !executeDynamicsFrame(graphicsDevice, rollbackEngine, rollbackWorld, baselineStepSeconds)) {
            controlEngine.shutdown();
            rollbackEngine.shutdown();
            return false;
        }
    }

    std::vector<engine::gpu::GpuPlanetCellState> committedCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> committedMantle;
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> committedAtmosphere;
    if (!rollbackEngine.downloadActivePlanetAndMantleStates(committedCells, committedMantle) ||
        !rollbackEngine.downloadActivePlanetAtmosphereStates(committedAtmosphere)) {
        controlEngine.shutdown();
        rollbackEngine.shutdown();
        return false;
    }
    const auto committedClock = engine::world::readWorldSimulationClock(rollbackWorld);
    const std::uint64_t committedSteps = rollbackWorld.completedSimulationSteps;
    const SDL_GPUBuffer* committedAtmosphereBuffer = rollbackEngine.activePlanetAtmosphereBuffer();

    // Execute a multi-substep dynamics batch (~150 CFL substeps ping-ponging across writable slots) on GPU,
    // then inject null-fence submission failure (#299). The committed pre-frame buffers and clock must survive bit-exact.
    constexpr double rolledBackStepSeconds = 14400.0;
    SDL_GPUCommandBuffer* discardedCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (discardedCommands == nullptr ||
        !rollbackEngine.beginFrameSubmission(discardedCommands, rollbackWorld)) {
        if (discardedCommands != nullptr) {
            SDL_CancelGPUCommandBuffer(discardedCommands);
            rollbackEngine.trackSubmittedFence(nullptr);
        }
        controlEngine.shutdown();
        rollbackEngine.shutdown();
        return false;
    }
    engine::world::advanceWorldSimulationClock(rollbackWorld, rolledBackStepSeconds);
    ++rollbackWorld.completedSimulationSteps;
    const bool recordedDiscarded =
        rollbackEngine.dispatchFrameSimulation(discardedCommands, rollbackWorld, rolledBackStepSeconds, true);
    if (!recordedDiscarded) {
        SDL_CancelGPUCommandBuffer(discardedCommands);
        rollbackEngine.trackSubmittedFence(nullptr);
        controlEngine.shutdown();
        rollbackEngine.shutdown();
        return false;
    }
    SDL_GPUFence* discardedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(discardedCommands);
    const bool discardedExecuted =
        discardedFence != nullptr && SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &discardedFence, 1U);
    if (discardedFence != nullptr) {
        SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), discardedFence);
    }
    rollbackEngine.trackSubmittedFence(nullptr);

    std::vector<engine::gpu::GpuPlanetCellState> restoredCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> restoredMantle;
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> restoredAtmosphere;
    const bool restoredExact =
        discardedExecuted &&
        rollbackEngine.activePlanetAtmosphereBuffer() == committedAtmosphereBuffer &&
        rollbackWorld.completedSimulationSteps == committedSteps &&
        simulation::time::areSimulationClocksEqual(
            engine::world::readWorldSimulationClock(rollbackWorld), committedClock
        ) &&
        rollbackEngine.downloadActivePlanetAndMantleStates(restoredCells, restoredMantle) &&
        rollbackEngine.downloadActivePlanetAtmosphereStates(restoredAtmosphere) &&
        buffersBitIdentical(committedCells, restoredCells) &&
        buffersBitIdentical(committedMantle, restoredMantle) &&
        buffersBitIdentical(committedAtmosphere, restoredAtmosphere);

    // Retry the exact same multi-substep dynamics frame cleanly and verify bit-exact parity vs uninterrupted control.
    const bool retryExecuted =
        restoredExact &&
        executeDynamicsFrame(graphicsDevice, controlEngine, controlWorld, rolledBackStepSeconds) &&
        executeDynamicsFrame(graphicsDevice, rollbackEngine, rollbackWorld, rolledBackStepSeconds);

    std::vector<engine::gpu::GpuPlanetCellState> controlCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> controlMantle;
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> controlAtmosphere;
    std::vector<engine::gpu::GpuPlanetCellState> retriedCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> retriedMantle;
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> retriedAtmosphere;
    const bool retryBitIdentical =
        retryExecuted &&
        controlEngine.downloadActivePlanetAndMantleStates(controlCells, controlMantle) &&
        controlEngine.downloadActivePlanetAtmosphereStates(controlAtmosphere) &&
        rollbackEngine.downloadActivePlanetAndMantleStates(retriedCells, retriedMantle) &&
        rollbackEngine.downloadActivePlanetAtmosphereStates(retriedAtmosphere) &&
        buffersBitIdentical(controlCells, retriedCells) &&
        buffersBitIdentical(controlMantle, retriedMantle) &&
        buffersBitIdentical(controlAtmosphere, retriedAtmosphere) &&
        simulation::time::areSimulationClocksEqual(
            engine::world::readWorldSimulationClock(controlWorld),
            engine::world::readWorldSimulationClock(rollbackWorld)
        );

    controlEngine.shutdown();
    rollbackEngine.shutdown();
    if (!restoredExact || !retryBitIdentical) {
        std::fprintf(
            stderr,
            "[test-atmosphere-dynamics] FAILED (#299 null-fence rollback): discardedExecuted=%d "
            "restoredExact=%d retryBitIdentical=%d\n",
            discardedExecuted ? 1 : 0,
            restoredExact ? 1 : 0,
            retryBitIdentical ? 1 : 0
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-dynamics] #299 null-fence rollback (~150 substeps): restoredBitExact=1 retryBitExact=1\n"
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
