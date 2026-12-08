#pragma once

#include "runner/type/GpuDeviceFailureReport.hpp"
#include "runner/type/GpuDeviceHealthStatus.hpp"

#include <SDL3/SDL_gpu.h>
#include <functional>

namespace derivean::application::test {

struct GpuRunnerOperations {
    decltype(&SDL_AcquireGPUCommandBuffer) acquireCommandBuffer = SDL_AcquireGPUCommandBuffer;
    decltype(&SDL_SubmitGPUCommandBufferAndAcquireFence) submitCommandBufferAndAcquireFence =
        SDL_SubmitGPUCommandBufferAndAcquireFence;
    decltype(&SDL_CancelGPUCommandBuffer) cancelCommandBuffer = SDL_CancelGPUCommandBuffer;
    decltype(&SDL_WaitForGPUFences) waitForFences = SDL_WaitForGPUFences;
    decltype(&SDL_ReleaseGPUFence) releaseFence = SDL_ReleaseGPUFence;
    std::function<GpuDeviceHealthStatus(SDL_GPUDevice*, const GpuRunnerOperations&)> confirmDeviceHealth;
    std::function<void(const GpuDeviceFailureReport&)> reportDeviceFailure;
    bool forwardObservedGpuLogs = true;
    bool emitConsoleProgress = true;
};

} // namespace derivean::application::test
