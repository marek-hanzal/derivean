#include "runner/fn/GpuDeviceFailureDetection.hpp"

#include "runner/fn/GpuDeviceErrorClassification.hpp"
#include "runner/service/ScopedGpuErrorObserver.hpp"

#include <SDL3/SDL_error.h>
#include <cstdio>
#include <utility>

namespace derivean::application::test {

GpuDeviceHealthStatus confirmGpuDeviceHealth(
    SDL_GPUDevice* deviceHandle,
    const GpuRunnerOperations& operations
) {
    if (deviceHandle == nullptr) {
        return {false, "device-handle", "GPU device handle is null"};
    }
    ScopedGpuErrorObserver probeErrorObserver(operations.forwardObservedGpuLogs);
    SDL_ClearError();
    SDL_GPUCommandBuffer* commandBuffer = operations.acquireCommandBuffer(deviceHandle);
    if (commandBuffer == nullptr) {
        return {
            false,
            "acquire-command-buffer",
            resolveObservedGpuError(probeErrorObserver, "SDL_AcquireGPUCommandBuffer returned null"),
        };
    }
    if (const std::string fatalAcquireError =
            findFirstUnrecoverableObservedError(probeErrorObserver, readCurrentSdlError());
        !fatalAcquireError.empty()) {
        if (operations.cancelCommandBuffer != nullptr) {
            operations.cancelCommandBuffer(commandBuffer);
        }
        return {false, "acquire-command-buffer", fatalAcquireError};
    }

    SDL_ClearError();
    SDL_GPUFence* fence = operations.submitCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return {
            false,
            "submit-command-buffer",
            resolveObservedGpuError(probeErrorObserver, "SDL_SubmitGPUCommandBufferAndAcquireFence returned null"),
        };
    }
    if (const std::string fatalSubmitError =
            findFirstUnrecoverableObservedError(probeErrorObserver, readCurrentSdlError());
        !fatalSubmitError.empty()) {
        if (operations.releaseFence != nullptr) {
            operations.releaseFence(deviceHandle, fence);
        }
        return {false, "submit-command-buffer", fatalSubmitError};
    }

    SDL_ClearError();
    const bool completed = operations.waitForFences(deviceHandle, true, &fence, 1U);
    // SDL3 Metal waitUntilCompleted returns true without inspecting command-buffer error status
    // (SDL 3.4.20 SDL_gpu_metal.m, docs/credits.md), so evaluate captured GPU errors even on true.
    const std::string waitSdlError = readCurrentSdlError();
    const std::string fatalWaitError = findFirstUnrecoverableObservedError(probeErrorObserver, waitSdlError);
    std::string waitError;
    if (!completed) {
        waitError = resolveObservedGpuError(probeErrorObserver, "SDL_WaitForGPUFences returned false");
    }
    SDL_ClearError();
    if (operations.releaseFence != nullptr) {
        operations.releaseFence(deviceHandle, fence);
    }
    if (!completed) {
        return {false, "wait-for-fence", waitError};
    }
    if (!fatalWaitError.empty()) {
        return {false, "wait-for-fence", fatalWaitError};
    }
    if (const std::string fatalReleaseError =
            findFirstUnrecoverableObservedError(probeErrorObserver, readCurrentSdlError());
        !fatalReleaseError.empty()) {
        return {false, "release-fence", fatalReleaseError};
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
    if (isUnrecoverableGpuErrorMessage(observedError)) {
        return {
            true,
            std::string(targetName),
            std::string(failurePhase),
            std::string(observedError),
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

    if (!observedError.empty()) {
        std::string resolvedError(observedError);
        if (!healthStatus.errorMessage.empty() &&
            isUnrecoverableGpuErrorMessage(healthStatus.errorMessage) &&
            healthStatus.errorMessage != observedError) {
            resolvedError.append(" (confirmed error: ");
            resolvedError.append(healthStatus.errorMessage);
            resolvedError.push_back(')');
        }
        return {
            true,
            std::string(targetName),
            std::move(resolvedPhase),
            std::move(resolvedError),
        };
    }

    return {
        true,
        std::string(targetName),
        std::move(resolvedPhase),
        healthStatus.errorMessage.empty() ? "GPU device health check failed" : healthStatus.errorMessage,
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
