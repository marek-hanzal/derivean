#include "GpuContractTests.hpp"

#include "input/keyboard/fn/HandleDesktopKeyboardEvent.hpp"
#include "input/orbit/fn/OrbitalPointerControls.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {
namespace {

template <typename Element>
bool matches(const std::vector<Element>& first, const std::vector<Element>& second) {
    return !first.empty() && first.size() == second.size() &&
        std::memcmp(first.data(), second.data(), first.size() * sizeof(Element)) == 0;
}

void desktopKey(SDL_Keycode key, engine::world::SimulationWorldState& world, input::DesktopInputState& input) {
    SDL_KeyboardEvent event{};
    event.type = SDL_EVENT_KEY_DOWN;
    event.key = key;
    input::handleDesktopKeyboardEvent(event, world, input);
}

bool recordPlanetFrame(
    SDL_GPUCommandBuffer* commandBuffer,
    render::simulation::GpuSimulationEngine& simulation,
    engine::world::SimulationWorldState& world
) {
    if (!simulation.beginFrameSubmission(commandBuffer, world)) {
        return false;
    }
    const auto count = engine::world::consumeDeterministicMicroStepCount(world);
    for (std::uint32_t index = 0U; index < count; ++index) {
        engine::world::advanceWorldSimulationClock(world, engine::world::kCanonicalMicroStepSeconds);
        ++world.completedSimulationSteps;
        if (!simulation.dispatchFrameSimulation(commandBuffer, world, engine::world::kCanonicalMicroStepSeconds, false)) {
            return false;
        }
    }
    return simulation.dispatchFrameSimulation(commandBuffer, world, 0.0, true);
}

} // namespace

bool verifyPlanetAuthorityAndResetRetry(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine::world;
    auto control = createInitialSimulationWorld(42ULL);
    auto moving = createInitialSimulationWorld(42ULL);
    render::simulation::GpuSimulationEngine controlSimulation;
    render::simulation::GpuSimulationEngine movingSimulation;
    input::DesktopInputState controlInput;
    input::DesktopInputState movingInput;
    if (!controlSimulation.initialize(graphicsDevice, control) || !movingSimulation.initialize(graphicsDevice, moving)) {
        return false;
    }
    auto* device = graphicsDevice.deviceHandle();
    const auto submit = [&](auto* commands, auto& simulation, auto& world) {
        auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
        simulation.trackSubmittedFence(fence, true);
        simulation.pollCompletedReadbacks(world, true);
        return fence != nullptr && !simulation.hasUnresolvedFrameSubmission() &&
            !simulation.hasOrbitalTimeJumpBatchInFlight();
    };
    const auto live = [&](auto& simulation, auto& world) {
        accumulateLiveSimulationTime(world, 4.0 * kCanonicalMicroStepSeconds);
        auto* commands = SDL_AcquireGPUCommandBuffer(device);
        if (commands == nullptr) {
            return false;
        }
        if (!recordPlanetFrame(commands, simulation, world)) {
            SDL_CancelGPUCommandBuffer(commands);
            simulation.trackSubmittedFence(nullptr);
            return false;
        }
        return submit(commands, simulation, world);
    };
    for (int frameIndex = 0; frameIndex < 3; ++frameIndex) {
        desktopKey(SDLK_F, moving, movingInput);
        SDL_MouseMotionEvent motion{};
        motion.xrel = 120.0f;
        motion.yrel = -50.0f;
        input::applyOrbitalPointerDrag(moving.cameraState, motion, 640.0f, 360.0f, 640.0f / 360.0f);
        input::applyOrbitalScroll(moving.cameraState, 2.0f, 640.0f / 360.0f);
        if (!live(controlSimulation, control) || !live(movingSimulation, moving)) {
            return false;
        }
    }

    std::vector<engine::gpu::GpuPlanetCellState> controlPlanet;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> controlMantle;
    std::vector<engine::gpu::GpuPlanetCellState> movingPlanet;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> movingMantle;
    const auto worldsMatch = [&] {
        return controlSimulation.downloadActivePlanetAndMantleStates(controlPlanet, controlMantle) &&
            movingSimulation.downloadActivePlanetAndMantleStates(movingPlanet, movingMantle) &&
            matches(controlPlanet, movingPlanet) && matches(controlMantle, movingMantle) &&
            simulation::time::areSimulationClocksEqual(readWorldSimulationClock(control), readWorldSimulationClock(moving)) &&
            control.completedSimulationSteps == moving.completedSimulationSteps &&
            control.currentPlanetState.completedStepCount == moving.currentPlanetState.completedStepCount &&
            std::abs(moving.latestPlanetDiagnostics.relativeMassDrift) < 1.0e-5 &&
            std::abs(moving.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-9;
    };
    const bool liveMatches = moving.cameraState.orbitalFlatMapEnabled &&
        moving.cameraState.orbitalAzimuthRadians != control.cameraState.orbitalAzimuthRadians &&
        moving.completedSimulationSteps == 12U && worldsMatch();
    const auto oldPlanet = movingPlanet;
    const auto oldMantle = movingMantle;

    desktopKey(SDLK_R, moving, movingInput);
    desktopKey(SDLK_R, control, controlInput);
    constexpr double jumpSeconds = 86400.0;
    queueOrbitalTimeWarpDuration(control, jumpSeconds);
    queueOrbitalTimeWarpDuration(moving, jumpSeconds);
    const auto recordResetAndJump = [&](SDL_GPUCommandBuffer* commands, auto& simulation, auto& world) {
        return commands != nullptr && simulation.dispatchOrbitalTimeWarpBudget(commands, world) > 0U &&
            simulation.dispatchFrameSimulation(commands, world, 0.0, true);
    };
    auto* discardedCommands = SDL_AcquireGPUCommandBuffer(device);
    if (!recordResetAndJump(discardedCommands, movingSimulation, moving)) {
        if (discardedCommands != nullptr) {
            SDL_CancelGPUCommandBuffer(discardedCommands);
            movingSimulation.trackSubmittedFence(nullptr);
        }
        return false;
    }
    // Execute the writes, then inject failure at the fence handoff. The committed buffer pair must survive.
    auto* discardedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(discardedCommands);
    const bool discardedExecuted = discardedFence != nullptr && SDL_WaitForGPUFences(device, true, &discardedFence, 1U);
    if (discardedFence != nullptr) {
        SDL_ReleaseGPUFence(device, discardedFence);
    }
    movingSimulation.trackSubmittedFence(nullptr);
    const bool rolledBack = discardedExecuted && moving.requiresGpuPlanetReset &&
        moving.completedSimulationSteps == 0U && moving.currentPlanetState.completedStepCount == 12U &&
        moving.latestPlanetDiagnostics.completedStepCount == 12U &&
        remainingOrbitalTimeJumpSeconds(moving) == jumpSeconds &&
        movingSimulation.downloadActivePlanetAndMantleStates(movingPlanet, movingMantle) &&
        matches(oldPlanet, movingPlanet) && matches(oldMantle, movingMantle);

    const auto retry = [&](auto& simulation, auto& world) {
        while (hasActiveOrbitalTimeWarpWork(world)) {
            auto* commands = SDL_AcquireGPUCommandBuffer(device);
            if (!recordResetAndJump(commands, simulation, world)) {
                if (commands != nullptr) {
                    SDL_CancelGPUCommandBuffer(commands);
                    simulation.trackSubmittedFence(nullptr);
                }
                return false;
            }
            if (!submit(commands, simulation, world)) {
                return false;
            }
        }
        return !world.requiresGpuPlanetReset && world.lastSyncedPlanetTimeSeconds == jumpSeconds &&
            world.currentPlanetState.completedStepCount == world.completedSimulationSteps;
    };
    const bool retryMatches = retry(controlSimulation, control) && retry(movingSimulation, moving) && worldsMatch();
    std::printf(
        "[test-gpu] #381 live camera independence=%d executed reset+jump rollback=%d retry=%d mass drift=%+.2e budget drift=%+.2e\n",
        liveMatches, rolledBack, retryMatches, moving.latestPlanetDiagnostics.relativeMassDrift,
        moving.latestPlanetDiagnostics.relativeEnergyBudgetDrift
    );
    return liveMatches && rolledBack && retryMatches;
}

} // namespace derivean::application::test
