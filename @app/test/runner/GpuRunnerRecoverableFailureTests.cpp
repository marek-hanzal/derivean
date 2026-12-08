#include "runner/GpuRunnerRecoverableFailureTests.hpp"

#include "runner/fn/GpuDeviceErrorClassification.hpp"
#include "runner/fn/GpuRunnerContractFixture.hpp"
#include "runner/fn/RunGpuContractSuites.hpp"
#include "runner/fn/RunGpuSmokeBenchmark.hpp"

#include <SDL3/SDL_error.h>
#include <array>
#include <cstdio>

namespace derivean::application::test {
namespace {

SDL_GPUCommandBuffer* SDLCALL transientAcquireFailOnceOnSecondCall(SDL_GPUDevice* deviceHandle) {
    auto* const counters = activeRunnerContractCounters();
    ++counters->acquireCalls;
    if (counters->acquireCalls == 2) {
        SDL_SetError("Simulated transient command buffer acquisition failure");
        return nullptr;
    }
    return SDL_AcquireGPUCommandBuffer(deviceHandle);
}

SDL_GPUFence* SDLCALL transientSubmitFailOnceOnFirstCall(SDL_GPUCommandBuffer* commandBuffer) {
    auto* const counters = activeRunnerContractCounters();
    ++counters->submitCalls;
    if (counters->submitCalls == 1) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        SDL_SetError("Simulated transient command queue submit failure");
        return nullptr;
    }
    return SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
}

bool verifyErrorClassificationMatrix() {
    const bool nonFatalClassifiedFalse =
        !isUnrecoverableGpuErrorMessage("MTLCommandBufferErrorDomain ... invalidResource") &&
        !isUnrecoverableGpuErrorMessage("Error Domain=MTLCommandBufferErrorDomain Code=9 \"Invalid Resource\"") &&
        !isUnrecoverableGpuErrorMessage("Error Domain=MTLCommandBufferErrorDomain Code=8 outOfMemory") &&
        !isUnrecoverableGpuErrorMessage("Error Domain=MTLCommandBufferErrorDomain Code=10 memoryless") &&
        !isUnrecoverableGpuErrorMessage("Error Domain=MTLCommandBufferErrorDomain Code=40 future") &&
        !isUnrecoverableGpuErrorMessage("Error Domain=MTLCommandBufferErrorDomain Code=110 future") &&
        !isUnrecoverableGpuErrorMessage("kIOGPUCommandBufferCallbackErrorOutOfMemory") &&
        !isUnrecoverableGpuErrorMessage("SDL_AcquireGPUCommandBuffer returned null") &&
        !isUnrecoverableGpuErrorMessage("SDL_SubmitGPUCommandBufferAndAcquireFence returned null");
    const bool fatalClassifiedTrue =
        isUnrecoverableGpuErrorMessage("MTLCommandBufferErrorDeviceRemoved") &&
        isUnrecoverableGpuErrorMessage("MTLCommandBufferErrorAccessRevoked") &&
        isUnrecoverableGpuErrorMessage("MTLCommandBufferErrorDomain ... deviceRemoved") &&
        isUnrecoverableGpuErrorMessage("MTLCommandBufferErrorDomain ... accessRevoked") &&
        isUnrecoverableGpuErrorMessage("Error Domain=MTLCommandBufferErrorDomain Code=4 \"Ignored\"") &&
        isUnrecoverableGpuErrorMessage("Error Domain=MTLCommandBufferErrorDomain Code=11 \"Removed\"") &&
        isUnrecoverableGpuErrorMessage("kIOGPUCommandBufferCallbackErrorSubmissionsIgnored") &&
        isUnrecoverableGpuErrorMessage("DXGI_ERROR_DEVICE_REMOVED (0x887A0005)") &&
        isUnrecoverableGpuErrorMessage("DXGI_ERROR_DRIVER_INTERNAL_ERROR (0x887A0020)") &&
        isUnrecoverableGpuErrorMessage("VK_ERROR_DEVICE_LOST");
    if (!nonFatalClassifiedFalse || !fatalClassifiedTrue) {
        std::fprintf(stderr, "[test-386] FAIL: GPU error classification matrix mismatch\n");
        return false;
    }
    return true;
}

bool verifyTransientBenchmarkFailuresContinue(const GpuContractContext& context) {
    constexpr std::array<GpuContractSuite, 2> suites{{
        {"first-after-transient-benchmark", "firstAfterTransientBenchmark", recordFirstRunnerSuitePass, true},
        {"second-after-transient-benchmark", "secondAfterTransientBenchmark", recordSecondRunnerSuitePass, true},
    }};
    const auto runBenchmark = [](const GpuContractContext& benchmarkContext, const GpuRunnerOperations& operations) {
        return runPlanetBenchmark(benchmarkContext.graphicsDevice, operations);
    };

    // Single transient Acquire failure in runPlanetBenchmark on a healthy GPU runs health probe and continues.
    {
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.acquireCommandBuffer = transientAcquireFailOnceOnSecondCall;
        operations.submitCommandBufferAndAcquireFence = countingSubmitCommandBuffer;
        operations.waitForFences = countingWaitForFences;

        const GpuSmokeRunResult runResult = executeGpuSmokeRun(context, suites, runBenchmark, operations);
        const bool passed = !runResult.passed &&
            !runResult.abortedByDeviceFailure &&
            !runResult.deviceFailure.confirmed &&
            counters.acquireCalls == 3 &&
            counters.submitCalls == 2 &&
            counters.waitCalls == 1 &&
            counters.firstSuiteCalls == 1 &&
            counters.secondSuiteCalls == 1 &&
            counters.reportedFailures.empty();
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: transient benchmark acquire failure did not continue\n");
            return false;
        }
    }

    // Single transient Submit failure in runPlanetBenchmark on a healthy GPU runs health probe and continues.
    {
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.acquireCommandBuffer = countingAcquireCommandBuffer;
        operations.submitCommandBufferAndAcquireFence = transientSubmitFailOnceOnFirstCall;
        operations.waitForFences = countingWaitForFences;

        const GpuSmokeRunResult runResult = executeGpuSmokeRun(context, suites, runBenchmark, operations);
        const bool passed = !runResult.passed &&
            !runResult.abortedByDeviceFailure &&
            !runResult.deviceFailure.confirmed &&
            counters.acquireCalls == 2 &&
            counters.submitCalls == 2 &&
            counters.waitCalls == 1 &&
            counters.firstSuiteCalls == 1 &&
            counters.secondSuiteCalls == 1 &&
            counters.reportedFailures.empty();
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: transient benchmark submit failure did not continue\n");
            return false;
        }
    }
    return true;
}

bool verifyNonDeviceLossMetalErrorContinues(const GpuContractContext& context) {
    // Non-device-loss Metal command-buffer invalidResource on a healthy GPU probes health and continues.
    constexpr std::array<GpuContractSuite, 3> suites{{
        {"healthy-first", "healthyFirst", recordFirstRunnerSuitePass, true},
        {"metal-invalid-resource", "metalInvalidResource", recordSecondRunnerSuiteMetalInvalidResourceFailure, true},
        {"healthy-after-metal-error", "healthyAfterMetalError", recordThirdRunnerSuitePass, true},
    }};
    GpuRunnerContractCounters counters{};
    activeRunnerContractCounters() = &counters;
    GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
    operations.acquireCommandBuffer = countingAcquireCommandBuffer;
    operations.submitCommandBufferAndAcquireFence = countingSubmitCommandBuffer;
    operations.waitForFences = countingWaitForFences;

    const GpuContractResults results = executeFullGpuContractSuites(suites, context, operations);
    const bool passed = !results.passed &&
        !results.abortedByDeviceFailure &&
        !results.deviceFailure.confirmed &&
        counters.acquireCalls == 1 &&
        counters.submitCalls == 1 &&
        counters.waitCalls == 1 &&
        counters.firstSuiteCalls == 1 &&
        counters.secondSuiteCalls == 1 &&
        counters.thirdSuiteCalls == 1 &&
        counters.reportedFailures.empty();
    if (!passed) {
        std::fprintf(stderr, "[test-386] FAIL: Metal invalidResource on healthy GPU did not continue\n");
        return false;
    }
    return true;
}

} // namespace

bool verifyRecoverableGpuFailures(const GpuContractContext& context) {
    return verifyErrorClassificationMatrix() &&
        verifyTransientBenchmarkFailuresContinue(context) &&
        verifyNonDeviceLossMetalErrorContinues(context);
}

} // namespace derivean::application::test
