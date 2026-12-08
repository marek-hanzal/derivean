#include "runner/GpuRunnerProbeFatalLogTests.hpp"

#include "runner/fn/GpuRunnerContractFixture.hpp"
#include "runner/fn/RunGpuContractSuites.hpp"

#include <SDL3/SDL_log.h>
#include <array>
#include <cstdio>
#include <string>

namespace derivean::application::test {
namespace {

SDL_GPUCommandBuffer* SDLCALL acquireNonNullWithFatalAccessRevokedLog(SDL_GPUDevice* deviceHandle) {
    ++activeRunnerContractCounters()->acquireCalls;
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(deviceHandle);
    SDL_LogError(
        SDL_LOG_CATEGORY_GPU,
        "Error Domain=MTLCommandBufferErrorDomain Code=4 \"Access Revoked\" accessRevoked"
    );
    return commandBuffer;
}

SDL_GPUFence* SDLCALL submitNonNullWithFatalDeviceRemovedLog(SDL_GPUCommandBuffer* commandBuffer) {
    ++activeRunnerContractCounters()->submitCalls;
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    SDL_LogError(SDL_LOG_CATEGORY_GPU, "DXGI_ERROR_DEVICE_REMOVED (0x887A0005)");
    return fence;
}

bool SDLCALL waitTrueWithFatalDeviceRemovedLog(
    SDL_GPUDevice* deviceHandle,
    bool waitAll,
    SDL_GPUFence* const* fences,
    Uint32 fenceCount
) {
    ++activeRunnerContractCounters()->waitCalls;
    const bool completed = SDL_WaitForGPUFences(deviceHandle, waitAll, fences, fenceCount);
    SDL_LogError(SDL_LOG_CATEGORY_GPU, "DXGI_ERROR_DEVICE_REMOVED (0x887A0005)");
    return completed;
}

bool SDLCALL waitTrueWithBenignThenFatalLog(
    SDL_GPUDevice* deviceHandle,
    bool waitAll,
    SDL_GPUFence* const* fences,
    Uint32 fenceCount
) {
    ++activeRunnerContractCounters()->waitCalls;
    const bool completed = SDL_WaitForGPUFences(deviceHandle, waitAll, fences, fenceCount);
    SDL_LogError(SDL_LOG_CATEGORY_GPU, "Non-fatal probe diagnostic notice");
    SDL_LogError(SDL_LOG_CATEGORY_GPU, "DXGI_ERROR_DEVICE_REMOVED (0x887A0005)");
    return completed;
}

bool SDLCALL waitTrueWithNonFatalMetalResourceLog(
    SDL_GPUDevice* deviceHandle,
    bool waitAll,
    SDL_GPUFence* const* fences,
    Uint32 fenceCount
) {
    ++activeRunnerContractCounters()->waitCalls;
    const bool completed = SDL_WaitForGPUFences(deviceHandle, waitAll, fences, fenceCount);
    SDL_LogError(SDL_LOG_CATEGORY_GPU, "MTLCommandBufferErrorDomain Code=9 invalidResource");
    return completed;
}

} // namespace

bool verifyHealthProbeFatalLogDetection(const GpuContractContext& context) {
    // Fatal DXGI_ERROR_DEVICE_REMOVED logged during waitForFences while returning true aborts with 0 next calls.
    {
        constexpr std::array<GpuContractSuite, 3> suites{{
            {"healthy-first", "healthyFirst", recordFirstRunnerSuitePass, true},
            {"opaque-fatal-wait-true", "opaqueFatalWaitTrue", recordSecondRunnerSuiteOrdinaryFailure, true},
            {"must-not-run", "mustNotRun", recordThirdRunnerSuitePass, true},
        }};
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.waitForFences = waitTrueWithFatalDeviceRemovedLog;

        const GpuContractResults results = executeFullGpuContractSuites(suites, context, operations);
        const bool passed = !results.passed &&
            results.abortedByDeviceFailure &&
            results.deviceFailure.confirmed &&
            results.deviceFailure.targetName == "opaque-fatal-wait-true" &&
            results.deviceFailure.failurePhase == "suite-execution (confirmed via wait-for-fence)" &&
            results.deviceFailure.originalError.find("Injected non-fatal map failure") != std::string::npos &&
            results.deviceFailure.originalError.find("DXGI_ERROR_DEVICE_REMOVED") != std::string::npos &&
            counters.waitCalls == 1 &&
            counters.thirdSuiteCalls == 0 &&
            counters.reportedFailures.size() == 1U;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: fatal log during true waitForFences did not abort\n");
            return false;
        }
    }

    // Empty-error suite + benign log followed by fatal log inside waitForFences returning true still aborts.
    {
        constexpr std::array<GpuContractSuite, 2> suites{{
            {"empty-error-fatal-wait", "emptyErrorFatalWait", recordSecondRunnerSuiteEmptyFailure, true},
            {"must-not-run", "mustNotRun", recordThirdRunnerSuitePass, true},
        }};
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.waitForFences = waitTrueWithBenignThenFatalLog;

        const GpuContractResults results = executeFullGpuContractSuites(suites, context, operations);
        const bool passed = !results.passed &&
            results.abortedByDeviceFailure &&
            results.deviceFailure.confirmed &&
            results.deviceFailure.targetName == "empty-error-fatal-wait" &&
            results.deviceFailure.failurePhase == "suite-execution (confirmed via wait-for-fence)" &&
            results.deviceFailure.originalError.find("DXGI_ERROR_DEVICE_REMOVED") != std::string::npos &&
            counters.waitCalls == 1 &&
            counters.thirdSuiteCalls == 0 &&
            counters.reportedFailures.size() == 1U;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: benign+fatal log during true waitForFences did not abort\n");
            return false;
        }
    }

    // Fatal log emitted during probe acquire or submit returning non-null still aborts before remaining suites.
    {
        constexpr std::array<GpuContractSuite, 2> suites{{
            {"probe-acquire-fatal", "probeAcquireFatal", recordSecondRunnerSuiteEmptyFailure, true},
            {"must-not-run", "mustNotRun", recordThirdRunnerSuitePass, true},
        }};
        GpuRunnerContractCounters acquireCounters{};
        activeRunnerContractCounters() = &acquireCounters;
        GpuRunnerOperations acquireOperations = createIsolatedRunnerOperations(acquireCounters);
        acquireOperations.acquireCommandBuffer = acquireNonNullWithFatalAccessRevokedLog;
        acquireOperations.submitCommandBufferAndAcquireFence = countingSubmitCommandBuffer;
        const GpuContractResults acquireResults = executeFullGpuContractSuites(suites, context, acquireOperations);

        GpuRunnerContractCounters submitCounters{};
        activeRunnerContractCounters() = &submitCounters;
        GpuRunnerOperations submitOperations = createIsolatedRunnerOperations(submitCounters);
        submitOperations.submitCommandBufferAndAcquireFence = submitNonNullWithFatalDeviceRemovedLog;
        submitOperations.waitForFences = countingWaitForFences;
        const GpuContractResults submitResults = executeFullGpuContractSuites(suites, context, submitOperations);

        const bool passed = acquireResults.abortedByDeviceFailure &&
            acquireResults.deviceFailure.failurePhase == "suite-execution (confirmed via acquire-command-buffer)" &&
            acquireResults.deviceFailure.originalError.find("accessRevoked") != std::string::npos &&
            acquireCounters.acquireCalls == 1 &&
            acquireCounters.submitCalls == 0 &&
            acquireCounters.thirdSuiteCalls == 0 &&
            submitResults.abortedByDeviceFailure &&
            submitResults.deviceFailure.failurePhase == "suite-execution (confirmed via submit-command-buffer)" &&
            submitResults.deviceFailure.originalError.find("DXGI_ERROR_DEVICE_REMOVED") != std::string::npos &&
            submitCounters.submitCalls == 1 &&
            submitCounters.waitCalls == 0 &&
            submitCounters.thirdSuiteCalls == 0;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: fatal log during non-null probe acquire/submit did not abort\n");
            return false;
        }
    }

    // Healthy probe returning true from waitForFences without any fatal log (clean or benign) continues suites.
    for (const bool emitBenignMetalLog : {false, true}) {
        constexpr std::array<GpuContractSuite, 2> suites{{
            {"ordinary-with-healthy-probe", "ordinaryWithHealthyProbe", recordSecondRunnerSuiteOrdinaryFailure, true},
            {"continues-after-probe", "continuesAfterProbe", recordThirdRunnerSuitePass, true},
        }};
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.waitForFences = emitBenignMetalLog ? waitTrueWithNonFatalMetalResourceLog : countingWaitForFences;

        const GpuContractResults results = executeFullGpuContractSuites(suites, context, operations);
        const bool passed = !results.passed &&
            !results.abortedByDeviceFailure &&
            !results.deviceFailure.confirmed &&
            counters.waitCalls == 1 &&
            counters.thirdSuiteCalls == 1 &&
            counters.reportedFailures.empty();
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: healthy probe returning true without fatal log did not continue\n");
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test
