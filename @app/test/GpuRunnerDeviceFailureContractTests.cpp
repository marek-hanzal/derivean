#include "GpuRunnerDeviceFailureContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "runner/GpuRunnerContinuationContractTests.hpp"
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

SDL_GPUCommandBuffer* SDLCALL acquirePersistentFailureFromSecondCall(SDL_GPUDevice* deviceHandle) {
    auto* const counters = activeRunnerContractCounters();
    ++counters->acquireCalls;
    if (counters->acquireCalls == 2) {
        SDL_SetError("Simulated persistent acquire device failure");
        return nullptr;
    }
    if (counters->acquireCalls > 2) {
        SDL_SetError("Simulated probe acquire device failure");
        return nullptr;
    }
    return SDL_AcquireGPUCommandBuffer(deviceHandle);
}

SDL_GPUFence* SDLCALL submitPersistentFailure(SDL_GPUCommandBuffer* commandBuffer) {
    auto* const counters = activeRunnerContractCounters();
    ++counters->submitCalls;
    SDL_CancelGPUCommandBuffer(commandBuffer);
    if (counters->submitCalls == 1) {
        SDL_SetError("Simulated persistent command queue submit failure");
    } else {
        SDL_SetError("Simulated probe submit failure");
    }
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

    // Persistent acquire failure confirmed by behavioral health probe reports original error and runs 0 suites.
    {
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.acquireCommandBuffer = acquirePersistentFailureFromSecondCall;

        const GpuSmokeRunResult runResult = executeGpuSmokeRun(context, suites, runBenchmark, operations);
        const std::string formatted = formatGpuDeviceFailureReport(runResult.deviceFailure);
        const bool passed = !runResult.passed &&
            runResult.abortedByDeviceFailure &&
            runResult.deviceFailure.confirmed &&
            runResult.deviceFailure.targetName == "live-globe-benchmark" &&
            runResult.deviceFailure.failurePhase == "acquire-command-buffer" &&
            runResult.deviceFailure.originalError == "Simulated persistent acquire device failure" &&
            formatted.find("target=live-globe-benchmark") != std::string::npos &&
            formatted.find("phase=acquire-command-buffer") != std::string::npos &&
            formatted.find("Simulated persistent acquire device failure") != std::string::npos &&
            counters.acquireCalls == 3 &&
            counters.firstSuiteCalls == 0 &&
            counters.secondSuiteCalls == 0 &&
            counters.reportedFailures.size() == 1U;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: benchmark persistent acquire device failure case\n");
            return false;
        }
    }

    // Persistent submit failure confirmed by behavioral health probe reports original error and runs 0 suites.
    {
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.acquireCommandBuffer = countingAcquireCommandBuffer;
        operations.submitCommandBufferAndAcquireFence = submitPersistentFailure;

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
            std::fprintf(stderr, "[test-386] FAIL: benchmark persistent submit device failure case\n");
            return false;
        }
    }

    // Null device handle in benchmark aborts immediately with 0 GPU calls and 0 contract suites.
    {
        render::device::GraphicsDevice uninitializedDevice;
        const GpuContractContext uninitializedContext{uninitializedDevice, nullptr};
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.acquireCommandBuffer = countingAcquireCommandBuffer;

        const GpuSmokeRunResult runResult = executeGpuSmokeRun(
            uninitializedContext, suites, runBenchmark, operations
        );
        const bool passed = !runResult.passed &&
            runResult.abortedByDeviceFailure &&
            runResult.deviceFailure.confirmed &&
            runResult.deviceFailure.targetName == "live-globe-benchmark" &&
            runResult.deviceFailure.failurePhase == "device-handle" &&
            counters.acquireCalls == 0 &&
            counters.firstSuiteCalls == 0 &&
            counters.secondSuiteCalls == 0 &&
            counters.reportedFailures.size() == 1U;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: benchmark null device handle abort case\n");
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
    const bool ordinaryAndSelectedVerified =
        recoverableVerified && verifyOrdinaryFailuresAndSelectedAndHealthyRuns(context);
    activeRunnerContractCounters() = nullptr;
    SDL_ClearError();
    const bool passed = benchmarkVerified &&
        suiteAbortVerified &&
        recoverableVerified &&
        ordinaryAndSelectedVerified;
    std::printf(
        "[test-386] GPU runner behavioral device-failure abort, recoverable continuation, --only error return, and zero-probe healthy order: %s\n",
        passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace derivean::application::test
