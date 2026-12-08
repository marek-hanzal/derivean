#include "runner/fn/GpuDeviceFailureDetection.hpp"

#include <SDL3/SDL_error.h>
#include <array>
#include <cctype>
#include <cstdio>
#include <utility>

namespace derivean::application::test {
namespace {

std::string toLowercaseAscii(std::string_view input) {
    std::string lowercase;
    lowercase.reserve(input.size());
    for (const char character : input) {
        lowercase.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(character))));
    }
    return lowercase;
}

// Unambiguous device-removal and unrecoverable GPU fault signatures from Microsoft DXGI_ERROR
// (0x887A0005..0x887A0007, 0x887A0020; docs/credits.md), Vulkan/SDL3 GPU backends, and Metal.
// Localized or unlisted driver messages are still caught by the failure-path confirmGpuDeviceHealth probe.
constexpr std::array<std::string_view, 17> unrecoverableGpuErrorTokens{{
    "dxgi_error_device_removed",
    "dxgi_error_device_hung",
    "dxgi_error_device_reset",
    "dxgi_error_driver_internal_error",
    "0x887a0005",
    "0x887a0006",
    "0x887a0007",
    "0x887a0020",
    "device instance has been suspended",
    "device removed",
    "device hung",
    "device reset",
    "vk_error_device_lost",
    "device lost",
    "invalid gpu device",
    "mtlcommandbuffererror",
    "kiogpucommandbuffercallbackerror",
}};

} // namespace

std::string readCurrentSdlError() {
    const char* currentError = SDL_GetError();
    if (currentError == nullptr || currentError[0] == '\0') {
        return {};
    }
    return std::string(currentError);
}

std::string resolveObservedGpuError(
    const ScopedGpuErrorObserver& errorObserver,
    std::string_view fallbackError
) {
    const std::string loggedGpuError = errorObserver.firstGpuError();
    if (!loggedGpuError.empty()) {
        return loggedGpuError;
    }
    const std::string sdlError = readCurrentSdlError();
    if (!sdlError.empty()) {
        return sdlError;
    }
    return std::string(fallbackError);
}

bool isUnrecoverableGpuErrorMessage(std::string_view errorMessage) {
    if (errorMessage.empty()) {
        return false;
    }
    const std::string lowercase = toLowercaseAscii(errorMessage);
    for (const std::string_view token : unrecoverableGpuErrorTokens) {
        if (lowercase.find(token) != std::string::npos) {
            return true;
        }
    }
    return false;
}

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

    SDL_ClearError();
    SDL_GPUFence* fence = operations.submitCommandBufferAndAcquireFence(commandBuffer);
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
    operations.releaseFence(deviceHandle, fence);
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
    bool failureDirectlyConfirmed,
    const GpuRunnerOperations& operations
) {
    if (failureDirectlyConfirmed) {
        return {
            true,
            std::string(targetName),
            std::string(failurePhase),
            observedError.empty() ? "Unrecoverable GPU failure" : std::string(observedError),
        };
    }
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
        return {
            true,
            std::string(targetName),
            std::move(resolvedPhase),
            std::string(observedError),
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
