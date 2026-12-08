#include "GpuRunnerDeviceFailureContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "runner/GpuRunnerContinuationContractTests.hpp"
#include "runner/GpuRunnerProbeFatalLogTests.hpp"
#include "runner/GpuRunnerRecoverableFailureTests.hpp"
#include "runner/GpuRunnerSuiteAbortContractTests.hpp"
#include "runner/fn/GpuDeviceFailureDetection.hpp"
#include "runner/fn/GpuRunnerContractFixture.hpp"
#include "runner/fn/RunGpuSmokeBenchmark.hpp"

#include <SDL3/SDL_error.h>
#include <array>
#include <cstdio>
#include <string>

namespace derivean::application::test {
namespace {

SDL_GPUCommandBuffer* SDLCALL acquireDeviceRemovedOnSecondFrame(SDL_GPUDevice* deviceHandle) {
    auto* const counters = activeRunnerContractCounters();
    ++counters->acquireCalls;
    if (counters->acquireCalls == 2) {
        SDL_SetError("Simulated DXGI_ERROR_DEVICE_REMOVED (0x887A0005) on acquire");
        return nullptr;
    }
    return SDL_AcquireGPUCommandBuffer(deviceHandle);
}

SDL_GPUFence* SDLCALL submitDeviceLostOnFirstFrame(SDL_GPUCommandBuffer* commandBuffer) {
    auto* const counters = activeRunnerContractCounters();
    ++counters->submitCalls;
    SDL_CancelGPUCommandBuffer(commandBuffer);
    SDL_SetError("Simulated VK_ERROR_DEVICE_LOST on submit");
    return nullptr;
}

SDL_GPUFence* SDLCALL submitPersistentOpaqueFailure(SDL_GPUCommandBuffer* commandBuffer) {
    auto* const counters = activeRunnerContractCounters();
    ++counters->submitCalls;
    SDL_CancelGPUCommandBuffer(commandBuffer);
    SDL_SetError("Simulated persistent command queue submit failure");
    return nullptr;
}

bool verifyBenchmarkConfirmedDeviceFailures(const GpuContractContext& context) {
    constexpr std::array<GpuContractSuite, 2> suites{{
        {"first-after-benchmark", "firstAfterBenchmark", recordFirstRunnerSuitePass, true},
        {"second-after-benchmark", "secondAfterBenchmark", recordSecondRunnerSuitePass, true},
    }};
    const auto runBenchmark = [](const GpuContractContext& benchmarkContext, const GpuRunnerOperations& operations) {
        return runPlanetBenchmark(benchmarkContext.graphicsDevice, operations);
    };

    // Unambiguous acquire-command-buffer device removal aborts immediately with zero probe calls.
    {
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.acquireCommandBuffer = acquireDeviceRemovedOnSecondFrame;
        operations.confirmDeviceHealth = [&counters](SDL_GPUDevice*, const GpuRunnerOperations&) {
            ++counters.healthCheckCalls;
            return GpuDeviceHealthStatus{true, {}, {}};
        };

        const GpuSmokeRunResult runResult = executeGpuSmokeRun(context, suites, runBenchmark, operations);
        const std::string formatted = formatGpuDeviceFailureReport(runResult.deviceFailure);
        const bool passed = !runResult.passed &&
            runResult.abortedByDeviceFailure &&
            runResult.deviceFailure.confirmed &&
            runResult.deviceFailure.targetName == "live-globe-benchmark" &&
            runResult.deviceFailure.failurePhase == "acquire-command-buffer" &&
            runResult.deviceFailure.originalError.find("DXGI_ERROR_DEVICE_REMOVED") != std::string::npos &&
            formatted.find("target=live-globe-benchmark") != std::string::npos &&
            formatted.find("phase=acquire-command-buffer") != std::string::npos &&
            formatted.find("DXGI_ERROR_DEVICE_REMOVED") != std::string::npos &&
            counters.firstSuiteCalls == 0 &&
            counters.secondSuiteCalls == 0 &&
            counters.healthCheckCalls == 0 &&
            counters.reportedFailures.size() == 1U;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: benchmark acquire-command-buffer device failure case\n");
            return false;
        }
    }

    // Unambiguous submit-command-buffer device loss aborts immediately with zero probe calls.
    {
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.acquireCommandBuffer = countingAcquireCommandBuffer;
        operations.submitCommandBufferAndAcquireFence = submitDeviceLostOnFirstFrame;
        operations.confirmDeviceHealth = [&counters](SDL_GPUDevice*, const GpuRunnerOperations&) {
            ++counters.healthCheckCalls;
            return GpuDeviceHealthStatus{true, {}, {}};
        };

        const GpuSmokeRunResult runResult = executeGpuSmokeRun(context, suites, runBenchmark, operations);
        const bool passed = !runResult.passed &&
            runResult.abortedByDeviceFailure &&
            runResult.deviceFailure.confirmed &&
            runResult.deviceFailure.targetName == "live-globe-benchmark" &&
            runResult.deviceFailure.failurePhase == "submit-command-buffer" &&
            runResult.deviceFailure.originalError == "Simulated VK_ERROR_DEVICE_LOST on submit" &&
            counters.acquireCalls == 1 &&
            counters.submitCalls == 1 &&
            counters.firstSuiteCalls == 0 &&
            counters.secondSuiteCalls == 0 &&
            counters.healthCheckCalls == 0 &&
            counters.reportedFailures.size() == 1U;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: benchmark submit-command-buffer direct device loss case\n");
            return false;
        }
    }

    // Persistent opaque submit failure confirms via failure-path health probe and aborts remaining suites.
    {
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.acquireCommandBuffer = countingAcquireCommandBuffer;
        operations.submitCommandBufferAndAcquireFence = submitPersistentOpaqueFailure;

        const GpuSmokeRunResult runResult = executeGpuSmokeRun(context, suites, runBenchmark, operations);
        const bool passed = !runResult.passed &&
            runResult.abortedByDeviceFailure &&
            runResult.deviceFailure.confirmed &&
            runResult.deviceFailure.targetName == "live-globe-benchmark" &&
            runResult.deviceFailure.failurePhase == "submit-command-buffer" &&
            runResult.deviceFailure.originalError == "Simulated persistent command queue submit failure" &&
            counters.acquireCalls == 2 &&
            counters.submitCalls == 2 &&
            counters.firstSuiteCalls == 0 &&
            counters.secondSuiteCalls == 0 &&
            counters.reportedFailures.size() == 1U;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: benchmark persistent opaque submit failure probe abort case\n");
            return false;
        }
    }
    return true;
}

} // namespace

bool verifyGpuRunnerDeviceFailureContract(render::device::GraphicsDevice& graphicsDevice) {
    const GpuContractContext context{graphicsDevice, graphicsDevice.windowHandle()};
    const bool benchmarkVerified = verifyBenchmarkConfirmedDeviceFailures(context);
    const bool suiteAbortVerified = benchmarkVerified && verifySuiteDeviceFailureAborts(context);
    const bool recoverableVerified = suiteAbortVerified && verifyRecoverableGpuFailures(context);
    const bool probeFatalVerified = recoverableVerified && verifyHealthProbeFatalLogDetection(context);
    const bool ordinaryAndSelectedVerified =
        probeFatalVerified && verifyOrdinaryFailuresAndSelectedAndHealthyRuns(context);
    activeRunnerContractCounters() = nullptr;
    SDL_ClearError();
    const bool passed = benchmarkVerified &&
        suiteAbortVerified &&
        recoverableVerified &&
        probeFatalVerified &&
        ordinaryAndSelectedVerified;
    std::printf(
        "[test-386] GPU runner device-failure abort, recoverable continuation, probe fatal logs, --only error return, and zero-probe healthy order: %s\n",
        passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace derivean::application::test
