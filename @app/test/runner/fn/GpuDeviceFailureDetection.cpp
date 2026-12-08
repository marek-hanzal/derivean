#include "runner/fn/GpuDeviceFailureDetection.hpp"

#include <SDL3/SDL_error.h>
#include <cstdio>
#include <utility>

namespace derivean::application::test {

std::string resolveObservedGpuError(
    const ScopedGpuErrorObserver& errorObserver,
    std::string_view fallbackError
) {
    const std::string loggedGpuError = errorObserver.firstGpuError();
    if (!loggedGpuError.empty()) {
        return loggedGpuError;
    }
    const char* const currentSdlError = SDL_GetError();
    if (currentSdlError != nullptr && currentSdlError[0] != '\0') {
        return std::string(currentSdlError);
    }
    return std::string(fallbackError);
}

// Pure behavioral GPU device health confirmation via one empty SDL_GPU command-buffer
// acquire -> submit+fence -> wait -> release round trip (SDL3 GPU API, docs/credits.md).
GpuDeviceHealthStatus confirmGpuDeviceHealth(
    SDL_GPUDevice* deviceHandle,
    const GpuRunnerOperations& operations
) {
    if (deviceHandle == nullptr) {
        return {false, "device-handle", "GPU device handle is null"};
    }
    ScopedGpuErrorObserver probeErrorObserver(operations.forwardObservedGpuLogs);
    SDL_ClearError();
    SDL_GPUCommandBuffer* const commandBuffer = operations.acquireCommandBuffer(deviceHandle);
    if (commandBuffer == nullptr) {
        return {
            false,
            "acquire-command-buffer",
            resolveObservedGpuError(probeErrorObserver, "SDL_AcquireGPUCommandBuffer returned null"),
        };
    }

    SDL_ClearError();
    SDL_GPUFence* const fence = operations.submitCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return {
            false,
            "submit-command-buffer",
            resolveObservedGpuError(probeErrorObserver, "SDL_SubmitGPUCommandBufferAndAcquireFence returned null"),
        };
    }

    SDL_ClearError();
    const bool completed = operations.waitForFences(deviceHandle, true, &fence, 1U);
    std::string waitError;
    if (!completed) {
        waitError = resolveObservedGpuError(probeErrorObserver, "SDL_WaitForGPUFences returned false");
    }
    if (operations.releaseFence != nullptr) {
        operations.releaseFence(deviceHandle, fence);
    }
    if (!completed) {
        return {false, "wait-for-fence", waitError};
    }
    return {true, {}, {}};
}

GpuDeviceFailureReport evaluateGpuFailureAfterFailedTarget(
    SDL_GPUDevice* deviceHandle,
    std::string_view targetName,
    std::string_view failurePhase,
    std::string_view observedError,
    const GpuRunnerOperations& operations
) {
    if (deviceHandle == nullptr) {
        return {
            true,
            std::string(targetName),
            "device-handle",
            observedError.empty() ? "GPU device handle is null" : std::string(observedError),
        };
    }

    const GpuDeviceHealthStatus healthStatus = operations.confirmDeviceHealth
        ? operations.confirmDeviceHealth(deviceHandle, operations)
        : confirmGpuDeviceHealth(deviceHandle, operations);
    if (healthStatus.healthy) {
        return {};
    }

    std::string resolvedPhase(failurePhase);
    if (resolvedPhase.empty()) {
        resolvedPhase = healthStatus.failurePhase;
    } else if (!healthStatus.failurePhase.empty() && healthStatus.failurePhase != failurePhase) {
        resolvedPhase.append(" (confirmed via ");
        resolvedPhase.append(healthStatus.failurePhase);
        resolvedPhase.push_back(')');
    }

    std::string originalError;
    if (!observedError.empty()) {
        originalError.assign(observedError);
    } else if (!healthStatus.errorMessage.empty()) {
        originalError = healthStatus.errorMessage;
    } else {
        originalError = "GPU device health check failed";
    }

    return {
        true,
        std::string(targetName),
        std::move(resolvedPhase),
        std::move(originalError),
    };
}

std::string formatGpuDeviceFailureReport(const GpuDeviceFailureReport& report) {
    const std::string_view target = report.targetName.empty() ? "<unknown>" : std::string_view(report.targetName);
    const std::string_view phase = report.failurePhase.empty() ? "<unknown>" : std::string_view(report.failurePhase);
    const std::string_view error = report.originalError.empty() ? "<unavailable>" : std::string_view(report.originalError);
    std::string formatted;
    formatted.reserve(target.size() + phase.size() + error.size() + 128U);
    formatted.append("[test-gpu] FATAL GPU DEVICE FAILURE: target=");
    formatted.append(target);
    formatted.append(" phase=");
    formatted.append(phase);
    formatted.append(" error=");
    formatted.append(error);
    return formatted;
}

void printGpuDeviceFailureReport(const GpuDeviceFailureReport& report) {
    const std::string formatted = formatGpuDeviceFailureReport(report);
    std::fprintf(stderr, "%s\n", formatted.c_str());
    std::fprintf(stderr, "[test-gpu] Aborting remaining GPU work after confirmed unrecoverable device failure.\n");
}

void emitGpuDeviceFailureReport(
    const GpuDeviceFailureReport& report,
    const GpuRunnerOperations& operations
) {
    if (!report.confirmed) {
        return;
    }
    if (operations.reportDeviceFailure) {
        operations.reportDeviceFailure(report);
        return;
    }
    printGpuDeviceFailureReport(report);
}

} // namespace derivean::application::test
