#include "runner/GpuRunnerSuiteAbortContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "runner/fn/GpuDeviceFailureDetection.hpp"
#include "runner/fn/GpuRunnerContractFixture.hpp"
#include "runner/fn/RunGpuContractSuites.hpp"

#include <array>
#include <cstdio>

namespace derivean::application::test {

bool verifySuiteDeviceFailureAborts(const GpuContractContext& context) {
    // Earliest SDL_LOG_CATEGORY_GPU error survives later GPU logs and SDL_SetError overwrite;
    // failing health probe releases its fence and aborts remaining suites with 0 subsequent calls.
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
        operations.submitCommandBufferAndAcquireFence = countingSubmitCommandBuffer;
        operations.waitForFences = waitFailAfterDrainingRealFence;
        operations.releaseFence = countingReleaseFence;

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
            counters.submitCalls == 1 &&
            counters.waitCalls == 1 &&
            counters.releaseFenceCalls == 1 &&
            counters.reportedFailures.size() == 1U &&
            results.summaryResults.size() == 2U;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: suite device failure with original log preservation\n");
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
        operations.acquireCommandBuffer = countingAcquireCommandBuffer;

        const GpuDeviceHealthStatus directHealthStatus = confirmGpuDeviceHealth(nullptr, operations);
        const GpuContractResults results = executeFullGpuContractSuites(suites, uninitializedContext, operations);
        const bool passed = !directHealthStatus.healthy &&
            directHealthStatus.failurePhase == "device-handle" &&
            !results.passed &&
            results.abortedByDeviceFailure &&
            results.deviceFailure.confirmed &&
            results.deviceFailure.failurePhase == "device-handle" &&
            counters.firstSuiteCalls == 0 &&
            counters.acquireCalls == 0 &&
            counters.reportedFailures.size() == 1U;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: null device handle abort case\n");
            return false;
        }
    }

    // Empty original error preserves the failing phase alongside the health-check confirmation phase.
    {
        GpuRunnerContractCounters counters{};
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.confirmDeviceHealth = [](SDL_GPUDevice*, const GpuRunnerOperations&) {
            return GpuDeviceHealthStatus{false, "acquire-command-buffer", "Probe command acquisition failed"};
        };
        const GpuDeviceFailureReport report = evaluateGpuFailureAfterFailedTarget(
            context.graphicsDevice.deviceHandle(),
            "live-globe-benchmark",
            "readback-verification",
            {},
            operations
        );
        const bool passed = report.confirmed &&
            report.targetName == "live-globe-benchmark" &&
            report.failurePhase == "readback-verification (confirmed via acquire-command-buffer)" &&
            report.originalError == "Probe command acquisition failed";
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: empty original error did not preserve failure phase\n");
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test
