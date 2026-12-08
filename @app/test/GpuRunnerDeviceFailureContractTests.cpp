#include "GpuRunnerDeviceFailureContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "runner/GpuRunnerContinuationContractTests.hpp"
#include "runner/fn/GpuDeviceFailureDetection.hpp"
#include "runner/fn/GpuRunnerContractFixture.hpp"
#include "runner/fn/RunGpuContractSuites.hpp"
#include "runner/fn/RunGpuSmokeBenchmark.hpp"

#include <SDL3/SDL_error.h>
#include <array>
#include <cstdio>
#include <string>

namespace derivean::application::test {
namespace {

SDL_GPUCommandBuffer* SDLCALL acquireFailOnSecondFrame(SDL_GPUDevice* deviceHandle) {
    auto* const counters = activeRunnerContractCounters();
    ++counters->acquireCalls;
    if (counters->acquireCalls == 2) {
        SDL_SetError("Simulated DXGI_ERROR_DEVICE_REMOVED (0x887A0005) on acquire");
        return nullptr;
    }
    return SDL_AcquireGPUCommandBuffer(deviceHandle);
}

SDL_GPUFence* SDLCALL submitFailOnFirstFrame(SDL_GPUCommandBuffer* commandBuffer) {
    auto* const counters = activeRunnerContractCounters();
    ++counters->submitCalls;
    SDL_CancelGPUCommandBuffer(commandBuffer);
    SDL_SetError("Simulated GPU command queue submit failure");
    return nullptr;
}

SDL_GPUCommandBuffer* SDLCALL countingAcquireCommandBuffer(SDL_GPUDevice* deviceHandle) {
    ++activeRunnerContractCounters()->acquireCalls;
    return SDL_AcquireGPUCommandBuffer(deviceHandle);
}

bool SDLCALL waitFailAfterDrainingRealFence(
    SDL_GPUDevice* deviceHandle,
    bool waitAll,
    SDL_GPUFence* const* fences,
    Uint32 fenceCount
) {
    ++activeRunnerContractCounters()->waitCalls;
    // Drain the real fence first so SDL cleanly retires the probe command buffer before fault injection.
    SDL_WaitForGPUFences(deviceHandle, waitAll, fences, fenceCount);
    SDL_SetError("Secondary probe wait failure");
    return false;
}

bool verifyBenchmarkConfirmedDeviceFailures(const GpuContractContext& context) {
    constexpr std::array<GpuContractSuite, 2> suites{{
        {"first-after-benchmark", "firstAfterBenchmark", recordFirstRunnerSuitePass, true},
        {"second-after-benchmark", "secondAfterBenchmark", recordSecondRunnerSuitePass, true},
    }};
    const auto runBenchmark = [](const GpuContractContext& benchmarkContext, const GpuRunnerOperations& operations) {
        return runPlanetBenchmark(benchmarkContext.graphicsDevice, operations);
    };

    // Controlled acquire-command-buffer failure on frame 1 of the real benchmark.
    {
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.acquireCommandBuffer = acquireFailOnSecondFrame;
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

    // Controlled submit-command-buffer failure on frame 0 of the real benchmark.
    {
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.acquireCommandBuffer = countingAcquireCommandBuffer;
        operations.submitCommandBufferAndAcquireFence = submitFailOnFirstFrame;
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
            runResult.deviceFailure.originalError == "Simulated GPU command queue submit failure" &&
            counters.acquireCalls == 1 &&
            counters.submitCalls == 1 &&
            counters.firstSuiteCalls == 0 &&
            counters.secondSuiteCalls == 0 &&
            counters.healthCheckCalls == 0 &&
            counters.reportedFailures.size() == 1U;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: benchmark submit-command-buffer device failure case\n");
            return false;
        }
    }
    return true;
}

bool verifySuiteDeviceFailureAborts(const GpuContractContext& context) {
    // Opaque suite failure where an earlier GPU log error survives destructor overwrite and health probe fails.
    {
        constexpr std::array<GpuContractSuite, 3> suites{{
            {"healthy-first", "healthyFirst", recordFirstRunnerSuitePass, true},
            {"failing-device-suite", "failingDeviceSuite", recordSecondRunnerSuiteOpaqueDeviceFailure, true},
            {"must-not-run", "mustNotRun", recordThirdRunnerSuitePass, true},
        }};
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.acquireCommandBuffer = countingAcquireCommandBuffer;
        operations.waitForFences = waitFailAfterDrainingRealFence;

        const GpuContractResults results = executeFullGpuContractSuites(suites, context, operations);
        const bool passed = !results.passed &&
            results.abortedByDeviceFailure &&
            results.deviceFailure.confirmed &&
            results.deviceFailure.targetName == "failing-device-suite" &&
            results.deviceFailure.failurePhase == "suite-execution (confirmed via wait-for-fence)" &&
            results.deviceFailure.originalError == "Original driver fault before cleanup" &&
            counters.firstSuiteCalls == 1 &&
            counters.secondSuiteCalls == 1 &&
            counters.thirdSuiteCalls == 0 &&
            counters.acquireCalls == 1 &&
            counters.waitCalls == 1 &&
            counters.reportedFailures.size() == 1U &&
            results.summaryResults.size() == 2U;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: suite opaque device failure with original log preservation\n");
            return false;
        }
    }

    // Unambiguous fatal device-removed error confirms immediately with zero post-failure GPU probe work.
    {
        constexpr std::array<GpuContractSuite, 2> suites{{
            {"direct-hung-suite", "directHungSuite", recordSecondRunnerSuiteDirectDeviceRemoved, true},
            {"must-not-run", "mustNotRun", recordThirdRunnerSuitePass, true},
        }};
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.confirmDeviceHealth = [&counters](SDL_GPUDevice*, const GpuRunnerOperations&) {
            ++counters.healthCheckCalls;
            return GpuDeviceHealthStatus{true, {}, {}};
        };

        const GpuContractResults results = executeFullGpuContractSuites(suites, context, operations);
        const bool passed = !results.passed &&
            results.abortedByDeviceFailure &&
            results.deviceFailure.confirmed &&
            results.deviceFailure.targetName == "direct-hung-suite" &&
            results.deviceFailure.failurePhase == "suite-execution" &&
            results.deviceFailure.originalError.find("DXGI_ERROR_DEVICE_HUNG") != std::string::npos &&
            counters.secondSuiteCalls == 1 &&
            counters.thirdSuiteCalls == 0 &&
            counters.healthCheckCalls == 0 &&
            counters.reportedFailures.size() == 1U;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: direct fatal GPU error zero-probe abort case\n");
            return false;
        }
    }

    // Null GPU device handle aborts before executing any suite or GPU call.
    {
        render::device::GraphicsDevice uninitializedDevice;
        const GpuContractContext uninitializedContext{uninitializedDevice, nullptr};
        constexpr std::array<GpuContractSuite, 1> suites{{
            {"must-not-run", "mustNotRun", recordFirstRunnerSuitePass, true},
        }};
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        const GpuContractResults results = executeFullGpuContractSuites(suites, uninitializedContext, operations);
        const bool passed = !results.passed &&
            results.abortedByDeviceFailure &&
            results.deviceFailure.confirmed &&
            results.deviceFailure.failurePhase == "device-handle" &&
            counters.firstSuiteCalls == 0 &&
            counters.reportedFailures.size() == 1U;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: null device handle abort case\n");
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
    const bool ordinaryAndSelectedVerified =
        suiteAbortVerified && verifyOrdinaryFailuresAndSelectedAndHealthyRuns(context);
    activeRunnerContractCounters() = nullptr;
    SDL_ClearError();
    const bool passed = benchmarkVerified && suiteAbortVerified && ordinaryAndSelectedVerified;
    std::printf(
        "[test-386] GPU runner device-failure abort, ordinary continuation, --only error return, and zero-probe healthy order: %s\n",
        passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace derivean::application::test
