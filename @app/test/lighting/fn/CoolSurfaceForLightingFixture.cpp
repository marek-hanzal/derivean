#include "lighting/fn/CoolSurfaceForLightingFixture.hpp"

#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <cstdint>
#include <SDL3/SDL_error.h>
#include <cstdio>

namespace derivean::application::test {

bool coolSurfaceForLightingFixture(
    SDL_GPUDevice* gpuDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState
) {
    constexpr double secondsPerJulianYear = 365.25 * 86400.0;
    constexpr double coolingBatchSeconds = 10.0 * secondsPerJulianYear;
    constexpr std::uint32_t coolingBatchCount = 15U;
    constexpr std::uint64_t expectedStepsPerBatch = 120ULL;

    // Fresh worlds start at zero. Each batch executes the same 120 monthly quanta as the
    // corresponding part of the 150-year jump, while bounding the work on a single submission.
    for (std::uint32_t batchIndex = 0U; batchIndex < coolingBatchCount; ++batchIndex) {
        SDL_ClearError();
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
        if (commandBuffer == nullptr) {
            std::fprintf(stderr, "[test-gpu] Lighting cooling batch %u command acquisition failed: %s\n", batchIndex, SDL_GetError());
            return false;
        }
        const std::uint64_t initialStepCount = worldState.completedSimulationSteps;
        const double initialPendingCoolingSeconds = worldState.pendingRadiativeTimeJumpSeconds;
        simulationEngine.dispatchRadiativeTimeJump(commandBuffer, worldState, coolingBatchSeconds);
        if (worldState.pendingRadiativeTimeJumpSeconds > initialPendingCoolingSeconds ||
            worldState.completedSimulationSteps - initialStepCount != expectedStepsPerBatch) {
            std::fprintf(
                stderr, "[test-gpu] Lighting cooling batch %u did not encode all canonical steps: %s\n",
                batchIndex, SDL_GetError()
            );
            if (!SDL_CancelGPUCommandBuffer(commandBuffer)) {
                std::fprintf(stderr, "[test-gpu] Lighting cooling batch %u cancellation failed: %s\n", batchIndex, SDL_GetError());
            }
            simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
            return false;
        }

        SDL_ClearError();
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            std::fprintf(stderr, "[test-gpu] Lighting cooling batch %u submission failed: %s\n", batchIndex, SDL_GetError());
            simulationEngine.trackSubmittedFence(nullptr, false, &worldState);
            return false;
        }
        SDL_ClearError();
        const bool finished = SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
        if (!finished) {
            std::fprintf(stderr, "[test-gpu] Lighting cooling batch %u fence wait failed: %s\n", batchIndex, SDL_GetError());
        }
        simulationEngine.trackSubmittedFence(fence, false, &worldState);
        if (!finished || simulationEngine.hasUnresolvedFrameSubmission() ||
            worldState.completedSimulationSteps - initialStepCount != expectedStepsPerBatch) {
            if (finished) {
                std::fprintf(stderr, "[test-gpu] Lighting cooling batch %u did not commit: %s\n", batchIndex, SDL_GetError());
            }
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test
