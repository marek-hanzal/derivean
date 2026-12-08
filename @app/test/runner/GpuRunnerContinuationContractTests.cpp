#include "runner/GpuRunnerContinuationContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "runner/fn/GpuRunnerContractFixture.hpp"
#include "runner/fn/RunGpuContractSuites.hpp"
#include "runner/fn/RunGpuSmokeBenchmark.hpp"

#include <array>
#include <cstddef>
#include <cstdio>
#include <string_view>
#include <vector>

namespace derivean::application::test {

bool verifyOrdinaryFailuresAndSelectedAndHealthyRuns(const GpuContractContext& context) {
    // Ordinary contract failure (with an injected non-fatal SDL_SetError) on a real healthy GPU continues.
    {
        constexpr std::array<GpuContractSuite, 3> suites{{
            {"healthy-first", "healthyFirst", recordFirstRunnerSuitePass, true},
            {"ordinary-failure", "ordinaryFailure", recordSecondRunnerSuiteOrdinaryFailure, true},
            {"healthy-after-failure", "healthyAfterFailure", recordThirdRunnerSuitePass, true},
        }};
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        const GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);

        const GpuContractResults results = executeFullGpuContractSuites(suites, context, operations);
        const bool passed = !results.passed &&
            !results.abortedByDeviceFailure &&
            !results.deviceFailure.confirmed &&
            counters.firstSuiteCalls == 1 &&
            counters.secondSuiteCalls == 1 &&
            counters.thirdSuiteCalls == 1 &&
            counters.reportedFailures.empty() &&
            results.summaryResults.size() == 3U &&
            results.summaryResults[0].second &&
            !results.summaryResults[1].second &&
            results.summaryResults[2].second;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: ordinary contract failure on healthy device did not continue\n");
            return false;
        }
    }

    // Ordinary benchmark measurement failure on a healthy device still collects contract suites.
    {
        constexpr std::array<GpuContractSuite, 2> suites{{
            {"healthy-first", "healthyFirst", recordFirstRunnerSuitePass, true},
            {"healthy-second", "healthySecond", recordSecondRunnerSuitePass, true},
        }};
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        const GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        const auto failingMeasurementBenchmark = [](const GpuContractContext&, const GpuRunnerOperations&) {
            return GpuSmokeBenchmarkResult{false, {}};
        };

        const GpuSmokeRunResult runResult = executeGpuSmokeRun(context, suites, failingMeasurementBenchmark, operations);
        const bool passed = !runResult.passed &&
            !runResult.abortedByDeviceFailure &&
            counters.firstSuiteCalls == 1 &&
            counters.secondSuiteCalls == 1 &&
            counters.reportedFailures.empty();
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: ordinary benchmark measurement failure did not continue\n");
            return false;
        }
    }

    // --only unknown/missing selectors, ordinary failure, confirmed device failure, and null device return false.
    {
        constexpr std::array<GpuContractSuite, 2> suites{{
            {"ordinary-only-failure", nullptr, recordSecondRunnerSuiteOrdinaryFailure, false},
            {"device-only-failure", nullptr, recordSecondRunnerSuiteOpaqueDeviceFailure, false},
        }};
        GpuRunnerContractCounters ordinaryCounters{};
        activeRunnerContractCounters() = &ordinaryCounters;
        GpuRunnerOperations ordinaryOperations = createIsolatedRunnerOperations(ordinaryCounters);
        ordinaryOperations.acquireCommandBuffer = countingAcquireCommandBuffer;
        ordinaryOperations.submitCommandBufferAndAcquireFence = countingSubmitCommandBuffer;
        ordinaryOperations.waitForFences = countingWaitForFences;
        ordinaryOperations.releaseFence = countingReleaseFence;

        const bool unknownPassed = executeSelectedGpuContract(suites, "unknown-suite-386", context, ordinaryOperations);
        const bool nullSelectorPassed = executeSelectedGpuContract(suites, nullptr, context, ordinaryOperations);
        const bool emptySelectorPassed = executeSelectedGpuContract(suites, "", context, ordinaryOperations);
        const bool ordinaryPassed =
            executeSelectedGpuContract(suites, "ordinary-only-failure", context, ordinaryOperations);

        GpuRunnerContractCounters fatalCounters{};
        activeRunnerContractCounters() = &fatalCounters;
        GpuRunnerOperations fatalOperations = createIsolatedRunnerOperations(fatalCounters);
        fatalOperations.acquireCommandBuffer = countingAcquireCommandBuffer;
        fatalOperations.submitCommandBufferAndAcquireFence = countingSubmitCommandBuffer;
        fatalOperations.waitForFences = waitFailAfterDrainingRealFence;
        fatalOperations.releaseFence = countingReleaseFence;
        const bool fatalPassed = executeSelectedGpuContract(suites, "device-only-failure", context, fatalOperations);

        render::device::GraphicsDevice uninitializedDevice;
        const GpuContractContext uninitializedContext{uninitializedDevice, nullptr};
        GpuRunnerContractCounters nullDeviceCounters{};
        activeRunnerContractCounters() = &nullDeviceCounters;
        const GpuRunnerOperations nullDeviceOperations = createIsolatedRunnerOperations(nullDeviceCounters);
        const bool nullDevicePassed =
            executeSelectedGpuContract(suites, "ordinary-only-failure", uninitializedContext, nullDeviceOperations);

        const bool passed = !unknownPassed &&
            !nullSelectorPassed &&
            !emptySelectorPassed &&
            !ordinaryPassed &&
            ordinaryCounters.acquireCalls == 1 &&
            ordinaryCounters.waitCalls == 1 &&
            ordinaryCounters.releaseFenceCalls == 1 &&
            ordinaryCounters.reportedFailures.empty() &&
            !fatalPassed &&
            fatalCounters.acquireCalls == 1 &&
            fatalCounters.waitCalls == 1 &&
            fatalCounters.releaseFenceCalls == 1 &&
            fatalCounters.reportedFailures.size() == 1U &&
            fatalCounters.reportedFailures[0].targetName == "device-only-failure" &&
            fatalCounters.reportedFailures[0].failurePhase == "suite-execution (confirmed via wait-for-fence)" &&
            fatalCounters.reportedFailures[0].originalError == "Original driver fault before cleanup" &&
            !nullDevicePassed &&
            nullDeviceCounters.secondSuiteCalls == 0 &&
            nullDeviceCounters.reportedFailures.size() == 1U &&
            nullDeviceCounters.reportedFailures[0].failurePhase == "device-handle";
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: --only error return contract\n");
            return false;
        }
    }

    // Healthy full run preserves exact 28-suite production order with zero device-health probes between passing suites.
    {
        constexpr std::array<GpuContractSuite, 3> suites{{
            {"first", "firstLabel", recordFirstRunnerSuitePass, true},
            {"second", "secondLabel", recordSecondRunnerSuitePass, false},
            {"third", "thirdLabel", recordThirdRunnerSuitePass, true},
        }};
        constexpr std::array<std::string_view, 28> expectedProductionFullLabels{{
            "depthTargetResize296",
            "radiativeSlice1And76",
            "radiativePhaseBoundary352",
            "coldRadiativeWarming353",
            "asyncReadback75",
            "hudFrameTiming297",
            "hudUploadRecovery273",
            "materialInspector361",
            "phaseTransition77",
            "solarSlice3And79",
            "smallAngleCoriolis355",
            "planetaryClock",
            "interiorSlice41And93",
            "temperatureRate158",
            "crustAge167",
            "siderealStarSampling286",
            "orbitalAtmosphere295",
            "orbitalGlobePicking148",
            "flatMap149",
            "crustAgeOverlay327",
            "desktopMapResize313",
            "geologicalWarp97",
            "productionPassPlan136",
            "schedulerRollback107",
            "planetAuthority381",
            "atmosphereRadiation383",
            "atmosphereDynamics384",
            "atmosphereTracer385",
        }};
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.confirmDeviceHealth = [&counters](SDL_GPUDevice*, const GpuRunnerOperations&) {
            ++counters.healthCheckCalls;
            return GpuDeviceHealthStatus{true, {}, {}};
        };

        const GpuContractResults results = executeFullGpuContractSuites(suites, context, operations);
        const auto productionSuites = productionGpuContractSuites();
        std::vector<std::string_view> productionFullLabels;
        for (const auto& suite : productionSuites) {
            if (suite.fullTimingLabel != nullptr) {
                productionFullLabels.emplace_back(suite.fullTimingLabel);
            }
        }
        bool productionOrderMatches = productionFullLabels.size() == expectedProductionFullLabels.size();
        for (std::size_t index = 0U; productionOrderMatches && index < expectedProductionFullLabels.size(); ++index) {
            productionOrderMatches = productionFullLabels[index] == expectedProductionFullLabels[index];
        }
        const bool passed = results.passed &&
            !results.abortedByDeviceFailure &&
            counters.executionOrder == std::vector<int>{1, 2, 3} &&
            counters.healthCheckCalls == 0 &&
            results.summaryResults.size() == 2U &&
            productionOrderMatches;
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: healthy async order and 28-suite production scope check\n");
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test
