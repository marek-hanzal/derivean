#pragma once

#include "runner/type/GpuContractContext.hpp"
#include "runner/type/GpuRunnerContractCounters.hpp"
#include "runner/type/GpuRunnerOperations.hpp"

#include <SDL3/SDL_error.h>
#include <SDL3/SDL_log.h>

namespace derivean::application::test {

inline GpuRunnerContractCounters*& activeRunnerContractCounters() noexcept {
    static GpuRunnerContractCounters* counters = nullptr;
    return counters;
}

inline bool recordFirstRunnerSuitePass(const GpuContractContext&) {
    auto* const counters = activeRunnerContractCounters();
    ++counters->firstSuiteCalls;
    counters->executionOrder.push_back(1);
    return true;
}

inline bool recordSecondRunnerSuitePass(const GpuContractContext&) {
    auto* const counters = activeRunnerContractCounters();
    ++counters->secondSuiteCalls;
    counters->executionOrder.push_back(2);
    return true;
}

inline bool recordThirdRunnerSuitePass(const GpuContractContext&) {
    auto* const counters = activeRunnerContractCounters();
    ++counters->thirdSuiteCalls;
    counters->executionOrder.push_back(3);
    return true;
}

inline bool recordSecondRunnerSuiteOrdinaryFailure(const GpuContractContext&) {
    auto* const counters = activeRunnerContractCounters();
    ++counters->secondSuiteCalls;
    counters->executionOrder.push_back(2);
    SDL_SetError("Injected non-fatal map failure");
    return false;
}

inline bool recordSecondRunnerSuiteDirectDeviceRemoved(const GpuContractContext&) {
    auto* const counters = activeRunnerContractCounters();
    ++counters->secondSuiteCalls;
    counters->executionOrder.push_back(2);
    SDL_SetError("D3D12 submission failed: DXGI_ERROR_DEVICE_HUNG (0x887A0006)");
    return false;
}

inline bool recordSecondRunnerSuiteOpaqueDeviceFailure(const GpuContractContext&) {
    auto* const counters = activeRunnerContractCounters();
    ++counters->secondSuiteCalls;
    counters->executionOrder.push_back(2);
    SDL_LogError(SDL_LOG_CATEGORY_GPU, "Original driver fault before cleanup");
    SDL_SetError("Secondary destructor wait error");
    return false;
}

inline GpuRunnerOperations createIsolatedRunnerOperations(GpuRunnerContractCounters& counters) {
    GpuRunnerOperations operations{};
    operations.forwardObservedGpuLogs = false;
    operations.emitConsoleProgress = false;
    operations.reportDeviceFailure = [&counters](const GpuDeviceFailureReport& report) {
        counters.reportedFailures.push_back(report);
    };
    return operations;
}

} // namespace derivean::application::test
