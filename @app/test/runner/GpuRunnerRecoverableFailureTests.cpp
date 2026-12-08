#include "runner/GpuRunnerRecoverableFailureTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "runner/fn/GpuDeviceFailureDetection.hpp"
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
        operations.releaseFence = countingReleaseFence;

        const GpuSmokeRunResult runResult = executeGpuSmokeRun(context, suites, runBenchmark, operations);
        const bool passed = !runResult.passed &&
            !runResult.abortedByDeviceFailure &&
            !runResult.deviceFailure.confirmed &&
            counters.acquireCalls == 3 &&
            counters.submitCalls == 2 &&
            counters.waitCalls == 1 &&
            counters.releaseFenceCalls == 1 &&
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
        operations.releaseFence = countingReleaseFence;

        const GpuSmokeRunResult runResult = executeGpuSmokeRun(context, suites, runBenchmark, operations);
        const bool passed = !runResult.passed &&
            !runResult.abortedByDeviceFailure &&
            !runResult.deviceFailure.confirmed &&
            counters.acquireCalls == 2 &&
            counters.submitCalls == 2 &&
            counters.waitCalls == 1 &&
            counters.releaseFenceCalls == 1 &&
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

bool verifyArbitrarySuiteErrorStringsContinueOnHealthyGpu(const GpuContractContext& context) {
    // Error strings are never parsed for abort classification; a healthy GPU probe allows suites to continue.
    {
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
        operations.releaseFence = countingReleaseFence;

        const GpuContractResults results = executeFullGpuContractSuites(suites, context, operations);
        const bool passed = !results.passed &&
            !results.abortedByDeviceFailure &&
            !results.deviceFailure.confirmed &&
            counters.acquireCalls == 1 &&
            counters.submitCalls == 1 &&
            counters.waitCalls == 1 &&
            counters.releaseFenceCalls == 1 &&
            counters.firstSuiteCalls == 1 &&
            counters.secondSuiteCalls == 1 &&
            counters.thirdSuiteCalls == 1 &&
            counters.reportedFailures.empty();
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: Metal invalidResource on healthy GPU did not continue\n");
            return false;
        }
    }

    // Even a device-loss-like text string does not trigger an abort when the real GPU probe confirms health.
    {
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.acquireCommandBuffer = countingAcquireCommandBuffer;
        operations.submitCommandBufferAndAcquireFence = countingSubmitCommandBuffer;
        operations.waitForFences = countingWaitForFences;
        operations.releaseFence = countingReleaseFence;

        const GpuDeviceFailureReport report = evaluateGpuFailureAfterFailedTarget(
            context.graphicsDevice.deviceHandle(),
            "arbitrary-error-suite",
            "suite-execution",
            "DXGI_ERROR_DEVICE_REMOVED (0x887A0005) simulated message on functional GPU",
            operations
        );
        const bool passed = !report.confirmed &&
            counters.acquireCalls == 1 &&
            counters.submitCalls == 1 &&
            counters.waitCalls == 1 &&
            counters.releaseFenceCalls == 1;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: behavioral probe must override arbitrary error text\n");
            return false;
        }
    }
    return true;
}

} // namespace

bool verifyRecoverableGpuFailures(const GpuContractContext& context) {
    return verifyTransientBenchmarkFailuresContinue(context) &&
        verifyArbitrarySuiteErrorStringsContinueOnHealthyGpu(context);
}

} // namespace derivean::application::test
