#include "runner/GpuRunnerContinuationContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "runner/fn/GpuDeviceFailureDetection.hpp"
#include "runner/fn/GpuRunnerContractFixture.hpp"
#include "runner/fn/RunGpuContractSuites.hpp"
#include "runner/fn/RunGpuSmokeBenchmark.hpp"

#include <array>
#include <cstdio>
#include <string_view>
#include <vector>

namespace derivean::application::test {

bool verifyOrdinaryFailuresAndSelectedAndHealthyRuns(const GpuContractContext& context) {
    // Ordinary contract failure (even with a benign injected SDL_SetError) on a real healthy GPU continues.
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

    // --only unknown selector, ordinary failure, and confirmed device failure all return false cleanly.
    {
        constexpr std::array<GpuContractSuite, 2> suites{{
            {"ordinary-only-failure", nullptr, recordSecondRunnerSuiteOrdinaryFailure, false},
            {"device-only-failure", nullptr, recordSecondRunnerSuiteDirectDeviceRemoved, false},
        }};
        GpuRunnerContractCounters counters{};
        activeRunnerContractCounters() = &counters;
        GpuRunnerOperations operations = createIsolatedRunnerOperations(counters);
        operations.confirmDeviceHealth = [&counters](SDL_GPUDevice*, const GpuRunnerOperations&) {
            ++counters.healthCheckCalls;
            return GpuDeviceHealthStatus{true, {}, {}};
        };

        const bool unknownPassed = executeSelectedGpuContract(suites, "unknown-suite-386", context, operations);
        const bool ordinaryPassed = executeSelectedGpuContract(suites, "ordinary-only-failure", context, operations);
        const int healthChecksBeforeFatal = counters.healthCheckCalls;
        const bool fatalPassed = executeSelectedGpuContract(suites, "device-only-failure", context, operations);
        const bool passed = !unknownPassed &&
            !ordinaryPassed &&
            !fatalPassed &&
            healthChecksBeforeFatal == 1 &&
            counters.healthCheckCalls == 1 &&
            counters.reportedFailures.size() == 1U &&
            counters.reportedFailures[0].targetName == "device-only-failure" &&
            counters.reportedFailures[0].failurePhase == "suite-execution";
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: --only error return contract\n");
            return false;
        }
    }

    // Healthy full run preserves suite order with zero device-health probes between passing suites.
    {
        constexpr std::array<GpuContractSuite, 3> suites{{
            {"first", "firstLabel", recordFirstRunnerSuitePass, true},
            {"second", "secondLabel", recordSecondRunnerSuitePass, false},
            {"third", "thirdLabel", recordThirdRunnerSuitePass, true},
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
        const bool passed = results.passed &&
            !results.abortedByDeviceFailure &&
            counters.executionOrder == std::vector<int>{1, 2, 3} &&
            counters.healthCheckCalls == 0 &&
            results.summaryResults.size() == 2U &&
            productionFullLabels.size() == 25U &&
            productionFullLabels.front() == "depthTargetResize296" &&
            productionFullLabels.back() == "planetAuthority381";
        if (!passed) {
            std::fprintf(stderr, "[test-386] FAIL: healthy async order and production suite scope check\n");
            return false;
        }
    }

    // Empty original error still preserves the failing phase alongside the health-check confirmation phase.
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
            false,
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
