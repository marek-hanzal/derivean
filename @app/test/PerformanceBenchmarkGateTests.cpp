#include "GpuContractTests.hpp"

#include "device/fn/GpuCommandCounters.hpp"
#include "performance-benchmark/constant/BenchmarkRouteConstants.hpp"
#include "performance-benchmark/fn/EvaluateMetricDistribution.hpp"
#include "performance-benchmark/fn/EvaluateRegressionGate.hpp"
#include "performance-benchmark/fn/ParseBenchmarkArguments.hpp"
#include "performance-benchmark/fn/SerializeBenchmarkReport.hpp"
#include "performance-benchmark/fn/SummarizeBenchmarkSamples.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <string_view>
#include <vector>

namespace derivean::application::test {
namespace {

bool nearlyEqual(double actual, double expected, double tolerance = 1.0e-6) noexcept {
    return std::isfinite(actual) && std::abs(actual - expected) <= tolerance;
}

bool verifyDistributionStatistics() {
    std::vector<double> values;
    values.reserve(100U);
    for (int sampleIndex = 100; sampleIndex >= 1; --sampleIndex) {
        values.push_back(static_cast<double>(sampleIndex));
    }
    const auto summary = benchmark::evaluateMetricDistribution(values);
    return nearlyEqual(summary.fiftiethPercentile, 50.0) && nearlyEqual(summary.ninetyNinthPercentile, 99.0) &&
           nearlyEqual(summary.mean, 50.5) && nearlyEqual(summary.minimum, 1.0) && nearlyEqual(summary.maximum, 100.0);
}

bool verifyArgumentParsing() {
    const std::array<std::string_view, 12U> validArguments{{
        "--output",
        ".out/bench/custom.json",
        "--baseline",
        "baseline.json",
        "--width",
        "1920",
        "--height",
        "1080",
        "--frames",
        "90",
        "--warmup",
        "8",
    }};
    const auto parsed = benchmark::parseBenchmarkArguments(validArguments);
    if (!parsed || parsed->resolutionWidthPixels != 1920U || parsed->resolutionHeightPixels != 1080U ||
        parsed->measuredFrameCount != 90U || parsed->warmupFrameCount != 8U || !parsed->baselinePath.has_value() ||
        parsed->outputReportPath != ".out/bench/custom.json" || !parsed->enforceRegressionGate) {
        return false;
    }

    const std::array<std::string_view, 2U> invalidFrames{{"--frames", "0"}};
    const std::array<std::string_view, 1U> unknownFlag{{"--unsupported-flag"}};
    return !benchmark::parseBenchmarkArguments(invalidFrames).has_value() &&
           !benchmark::parseBenchmarkArguments(unknownFlag).has_value();
}

bool verifyDrawCallCounterIsolation() {
    render::device::resetCurrentThreadGpuCommandCounters();
    render::device::recordGpuDrawCall(0U);
    render::device::recordGpuDrawCall(3U);
    render::device::recordGpuDrawCall(2U);
    const auto afterRecord = render::device::readCurrentThreadGpuCommandCounters();
    render::device::resetCurrentThreadGpuCommandCounters();
    const auto afterReset = render::device::readCurrentThreadGpuCommandCounters();
    return afterRecord.drawCallCount == 5U && afterReset.drawCallCount == 0U;
}

bool verifyRegressionGateAndJsonContract() {
    benchmark::BenchmarkReport report{};
    report.schemaVersion = benchmark::benchmarkReportSchemaVersion;
    report.benchmarkName = std::string(benchmark::benchmarkCanonicalName);
    report.gitRevision = "testrev";
    report.platformKey = "macosx-arm64";
    report.gpuDriverName = "metal";
    report.planetInitializationMode = "SandboxShowcase";
    report.peakVideoMemoryBytes = static_cast<std::size_t>(256.0 * benchmark::bytesPerMegabyteBinary);
    report.surfaceGpuMemoryBreakdown.visibilityBufferBytes =
        static_cast<std::size_t>(64.0 * benchmark::bytesPerMegabyteBinary);

    std::vector<benchmark::BenchmarkFrameSample> samples;
    samples.reserve(30U);
    for (std::uint32_t frameIndex = 0U; frameIndex < 30U; ++frameIndex) {
        const auto step = benchmark::evaluateFixedRouteStep(frameIndex, 30U, 0.25);
        samples.push_back(benchmark::BenchmarkFrameSample{
            .cpuMilliseconds = 4.0 + static_cast<double>(frameIndex % 3U) * 0.5,
            .cpuEncodeMilliseconds = 2.0,
            .gpuMilliseconds = 12.0 + static_cast<double>(frameIndex % 4U) * 0.5,
            .drawCallCount = 16U,
            .allocations =
                benchmark::FrameAllocationSnapshot{
                    .operatorNewAllocationCount = 20U,
                    .sdlMemoryAllocationCount = 4U,
                    .allocatedByteCount = 4096U,
                },
            .segmentIndex = step.segmentIndex,
        });
    }
    benchmark::summarizeSamplesIntoReport(samples, report);

    const nlohmann::json existingDocument{
        {"platforms", {{"windows-x64", {{"recordedGitRevision", "winrev"}, {"gpuDriver", "direct3d12"}}}}},
    };
    const nlohmann::json baselineDocument = benchmark::buildRegressionBaselineJsonFromReport(report, &existingDocument);
    if (!baselineDocument["platforms"].contains("windows-x64") ||
        baselineDocument["platforms"]["windows-x64"]["gpuDriver"] != "direct3d12") {
        return false;
    }
    const auto parsedBaseline = benchmark::parseRegressionBaselineJson(baselineDocument, "macosx-arm64");
    const auto fallbackBaseline = benchmark::parseRegressionBaselineJson(baselineDocument, "linux-x64");
    if (!parsedBaseline || !fallbackBaseline || fallbackBaseline->matchedPlatformProfile != "default") {
        return false;
    }

    report.gateResult = benchmark::evaluateRegressionGate(report, *parsedBaseline, "memory-baseline.json");
    if (!report.gateResult.evaluated || !report.gateResult.passed || !report.gateResult.violations.empty()) {
        return false;
    }

    const nlohmann::json reportJson = benchmark::serializeBenchmarkReportToJson(report);
    const bool hasRequiredKeys =
        reportJson.contains("metrics") && reportJson["metrics"].contains("cpuMs") &&
        reportJson["metrics"]["cpuMs"].contains("p50") && reportJson["metrics"]["cpuMs"].contains("p99") &&
        reportJson["metrics"].contains("gpuMs") && reportJson["metrics"]["gpuMs"].contains("p50") &&
        reportJson["metrics"]["gpuMs"].contains("p99") && reportJson["metrics"].contains("vramMB") &&
        reportJson["metrics"].contains("mallocsPerFrame") && reportJson["metrics"]["mallocsPerFrame"].contains("p50") &&
        reportJson["metrics"]["mallocsPerFrame"].contains("p99") && reportJson["metrics"].contains("drawCalls") &&
        reportJson["metrics"]["drawCalls"].contains("p50") && reportJson["metrics"]["drawCalls"].contains("p99") &&
        reportJson.contains("vramBreakdownMB") && reportJson.contains("segments") &&
        reportJson["segments"].size() == benchmark::benchmarkRouteSegmentCount && reportJson.contains("gate") &&
        reportJson["gate"]["passed"] == true;
    if (!hasRequiredKeys) {
        return false;
    }

    // Inject clear regressions across every tracked dimension and verify the gate catches all 8 ceilings.
    benchmark::BenchmarkReport regressedReport = report;
    regressedReport.cpuMilliseconds.fiftiethPercentile = 30.0;
    regressedReport.cpuMilliseconds.ninetyNinthPercentile = 45.0;
    regressedReport.gpuMilliseconds.fiftiethPercentile = 40.0;
    regressedReport.gpuMilliseconds.ninetyNinthPercentile = 60.0;
    regressedReport.peakVideoMemoryBytes = static_cast<std::size_t>(400.0 * benchmark::bytesPerMegabyteBinary);
    regressedReport.allocationsPerFrame.fiftiethPercentile = 120.0;
    regressedReport.allocationsPerFrame.ninetyNinthPercentile = 200.0;
    regressedReport.drawCallsPerFrame.ninetyNinthPercentile = 32.0;

    const auto failedGate = benchmark::evaluateRegressionGate(regressedReport, *parsedBaseline, "memory-baseline.json");
    return failedGate.evaluated && !failedGate.passed && failedGate.violations.size() == 8U;
}

} // namespace

bool verifyPerformanceBenchmarkGate(render::device::GraphicsDevice&) {
    const bool distributionsPassed = verifyDistributionStatistics();
    const bool argumentsPassed = verifyArgumentParsing();
    const bool drawCounterPassed = verifyDrawCallCounterIsolation();
    const bool gateContractPassed = verifyRegressionGateAndJsonContract();
    const bool passed = distributionsPassed && argumentsPassed && drawCounterPassed && gateContractPassed;
    std::printf("[performance-benchmark-gate] distributions=%d arguments=%d drawCounter=%d gateContract=%d pass=%d\n",
                distributionsPassed ? 1 : 0, argumentsPassed ? 1 : 0, drawCounterPassed ? 1 : 0,
                gateContractPassed ? 1 : 0, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::application::test
