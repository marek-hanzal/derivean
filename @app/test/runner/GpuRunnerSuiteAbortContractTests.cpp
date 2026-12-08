#include "runner/GpuRunnerSuiteAbortContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "runner/fn/GpuRunnerContractFixture.hpp"
#include "runner/fn/RunGpuContractSuites.hpp"

#include <SDL3/SDL_error.h>
#include <array>
#include <cstdio>
#include <string_view>

namespace derivean::application::test {
namespace {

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

} // namespace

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

    // Unambiguous DXGI_ERROR_DEVICE_HUNG and Metal accessRevoked both abort immediately with zero probe work.
    for (const bool testMetalAccessRevoked : {false, true}) {
        constexpr std::array<GpuContractSuite, 2> directDeviceRemovalSuites{{
            {"direct-hung-suite", "directHungSuite", recordSecondRunnerSuiteDirectDeviceRemoved, true},
            {"must-not-run", "mustNotRun", recordThirdRunnerSuitePass, true},
        }};
        constexpr std::array<GpuContractSuite, 2> metalAccessRevokedSuites{{
            {"metal-revoked-suite", "metalRevokedSuite", recordSecondRunnerSuiteMetalAccessRevokedFailure, true},
            {"must-not-run", "mustNotRun", recordThirdRunnerSuitePass, true},
        }};
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.confirmDeviceHealth = [&counters](SDL_GPUDevice*, const GpuRunnerOperations&) {
            ++counters.healthCheckCalls;
            return GpuDeviceHealthStatus{true, {}, {}};
        };

        const GpuContractResults results = executeFullGpuContractSuites(
            testMetalAccessRevoked ? metalAccessRevokedSuites : directDeviceRemovalSuites,
            context,
            operations
        );
        const std::string_view expectedErrorToken =
            testMetalAccessRevoked ? "accessRevoked" : "DXGI_ERROR_DEVICE_HUNG";
        const bool passed = !results.passed &&
            results.abortedByDeviceFailure &&
            results.deviceFailure.confirmed &&
            results.deviceFailure.failurePhase == "suite-execution" &&
            results.deviceFailure.originalError.find(expectedErrorToken) != std::string::npos &&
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

} // namespace derivean::application::test
