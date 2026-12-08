#pragma once

#include "runner/service/ScopedGpuErrorObserver.hpp"
#include "runner/type/GpuDeviceFailureReport.hpp"
#include "runner/type/GpuDeviceHealthStatus.hpp"
#include "runner/type/GpuRunnerOperations.hpp"

#include <SDL3/SDL_gpu.h>
#include <string>
#include <string_view>

namespace derivean::application::test {

[[nodiscard]] std::string readCurrentSdlError();

[[nodiscard]] std::string resolveObservedGpuError(
    const ScopedGpuErrorObserver& errorObserver,
    std::string_view fallbackError = {}
);

[[nodiscard]] bool isUnrecoverableGpuErrorMessage(std::string_view errorMessage);

[[nodiscard]] GpuDeviceHealthStatus confirmGpuDeviceHealth(
    SDL_GPUDevice* deviceHandle,
    const GpuRunnerOperations& operations
);

[[nodiscard]] GpuDeviceFailureReport evaluateGpuFailureAfterFailedTarget(
    SDL_GPUDevice* deviceHandle,
    std::string_view targetName,
    std::string_view failurePhase,
    std::string_view observedError,
    bool failureDirectlyConfirmed,
    const GpuRunnerOperations& operations
);

[[nodiscard]] std::string formatGpuDeviceFailureReport(const GpuDeviceFailureReport& report);

void printGpuDeviceFailureReport(const GpuDeviceFailureReport& report);

void emitGpuDeviceFailureReport(
    const GpuDeviceFailureReport& report,
    const GpuRunnerOperations& operations
);

} // namespace derivean::application::test
