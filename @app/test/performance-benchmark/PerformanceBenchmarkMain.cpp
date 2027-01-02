#include "performance-benchmark/constant/BenchmarkRouteConstants.hpp"
#include "performance-benchmark/fn/EvaluateRegressionGate.hpp"
#include "performance-benchmark/fn/ParseBenchmarkArguments.hpp"
#include "performance-benchmark/fn/RunSeed42FixedRouteBenchmark.hpp"
#include "performance-benchmark/fn/SerializeBenchmarkReport.hpp"
#include "performance-benchmark/service/FrameAllocationCounter.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iostream>
#include <optional>
#include <string_view>
#include <vector>

namespace {

void printUsage() {
    std::fprintf(stderr, "Usage: derivean-performance-benchmark [options]\n"
                         "  --output <path>        Write JSON report to <path> (default: .out/bench/latest.json)\n"
                         "  --baseline <path>      Compare measured metrics against regression baseline JSON\n"
                         "  --update-baseline      Overwrite --baseline with freshly measured budgets\n"
                         "  --no-gate              Do not fail process exit code on regression ceiling violations\n"
                         "  --width <pixels>       Offscreen render width (default: 1280)\n"
                         "  --height <pixels>      Offscreen render height (default: 720)\n"
                         "  --frames <count>       Deterministic measured frame count (default: 300)\n"
                         "  --warmup <count>       Warmup frame count before measurement (default: 24)\n"
                         "  --archive <path>       Optional .drvplanet archive instead of Seed 42 SandboxShowcase\n"
                         "  --help                 Print this message\n");
}

void printHumanSummaryToStderr(const derivean::application::benchmark::BenchmarkReport& report) {
    using namespace derivean::application::benchmark;
    const double videoMemoryMegabytes = static_cast<double>(report.peakVideoMemoryBytes) / bytesPerMegabyteBinary;
    std::fprintf(stderr,
                 "[bench] %s (%s / %s / rev=%s) | wall=%.2fs (startup=%.0fms warmup=%.0fms) | "
                 "cpuMs p50=%.2f p99=%.2f | gpuMs p50=%.2f p99=%.2f | vramMB=%.2f | "
                 "mallocsPerFrame p50=%.0f p99=%.0f (mean=%.1f) | drawCalls p50=%.0f p99=%.0f\n",
                 report.benchmarkName.c_str(), report.platformKey.c_str(), report.gpuDriverName.c_str(),
                 report.gitRevision.c_str(), report.measuredWallMilliseconds / 1000.0, report.startupMilliseconds,
                 report.warmupMilliseconds, report.cpuMilliseconds.fiftiethPercentile,
                 report.cpuMilliseconds.ninetyNinthPercentile, report.gpuMilliseconds.fiftiethPercentile,
                 report.gpuMilliseconds.ninetyNinthPercentile, videoMemoryMegabytes,
                 report.allocationsPerFrame.fiftiethPercentile, report.allocationsPerFrame.ninetyNinthPercentile,
                 report.allocationsPerFrame.mean, report.drawCallsPerFrame.fiftiethPercentile,
                 report.drawCallsPerFrame.ninetyNinthPercentile);
    if (report.gateResult.evaluated) {
        std::fprintf(stderr, "[bench] regression-gate: %s (baseline=%s profile=%s violations=%zu)\n",
                     report.gateResult.passed ? "PASS" : "FAIL", report.gateResult.baselinePath.c_str(),
                     report.gateResult.matchedPlatformProfile.c_str(), report.gateResult.violations.size());
        for (const RegressionGateViolation& violation : report.gateResult.violations) {
            std::fprintf(stderr, "[bench]   VIOLATION %s: actual=%.3f %s > maxAllowed=%.3f %s (baseline=%.3f)\n",
                         violation.metricName.c_str(), violation.actualValue, violation.unit.c_str(),
                         violation.maximumAllowedValue, violation.unit.c_str(), violation.baselineValue);
        }
    }
}

struct ScopedSdlVideoSession {
    bool initialized = false;

    ScopedSdlVideoSession() noexcept : initialized(SDL_Init(SDL_INIT_VIDEO)) {
    }

    ~ScopedSdlVideoSession() {
        if (initialized) {
            SDL_Quit();
        }
    }

    ScopedSdlVideoSession(const ScopedSdlVideoSession&) = delete;
    ScopedSdlVideoSession& operator=(const ScopedSdlVideoSession&) = delete;
};

int runBenchmarkCommandLine(int argumentCount, char** argumentValues) {
    using namespace derivean::application::benchmark;

    if (!installSdlAllocationTracking()) {
        std::fprintf(stderr, "[bench] Warning: SDL_SetMemoryFunctions could not be installed: %s\n", SDL_GetError());
    }

    std::vector<std::string_view> arguments;
    arguments.reserve(argumentCount > 1 ? static_cast<std::size_t>(argumentCount - 1) : 0U);
    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        arguments.emplace_back(argumentValues[argumentIndex]);
    }

    auto parsedConfiguration = parseBenchmarkArguments(arguments);
    if (!parsedConfiguration) {
        std::fprintf(stderr, "[bench] Error: %s\n", parsedConfiguration.error().c_str());
        printUsage();
        return 2;
    }
    const BenchmarkConfiguration configuration = std::move(*parsedConfiguration);
    if (configuration.showHelpAndExit) {
        printUsage();
        return 0;
    }

    std::expected<BenchmarkReport, std::string> benchmarkResult;
    {
        const ScopedSdlVideoSession videoSession{};
        if (!videoSession.initialized) {
            std::fprintf(stderr, "[bench] SDL_Init failed: %s\n", SDL_GetError());
            return 1;
        }
        benchmarkResult = runSeed42FixedRouteBenchmark(configuration);
    }
    if (!benchmarkResult) {
        std::fprintf(stderr, "[bench] Benchmark failed: %s\n", benchmarkResult.error().c_str());
        return 1;
    }

    BenchmarkReport report = std::move(*benchmarkResult);
    if (configuration.updateBaselineFile) {
        const std::filesystem::path targetBaselinePath = configuration.baselinePath.value_or(
            std::filesystem::path("@app/test/performance-benchmark/baseline_seed42.json"));
        std::optional<nlohmann::json> existingBaselineDocument;
        if (std::ifstream existingStream(targetBaselinePath); existingStream) {
            try {
                existingBaselineDocument = nlohmann::json::parse(existingStream);
            } catch (...) {
                existingBaselineDocument.reset();
            }
        }
        const nlohmann::json baselineDocument = buildRegressionBaselineJsonFromReport(
            report, existingBaselineDocument ? &(*existingBaselineDocument) : nullptr);
        if (auto writeBaseline = writeJsonDocumentToFile(targetBaselinePath, baselineDocument); !writeBaseline) {
            std::fprintf(stderr, "[bench] Failed writing baseline: %s\n", writeBaseline.error().c_str());
            return 1;
        }
        std::fprintf(stderr, "[bench] Updated regression baseline: %s\n", targetBaselinePath.string().c_str());
    } else if (configuration.baselinePath.has_value()) {
        auto loadedBaseline = loadRegressionBaselineFile(*configuration.baselinePath, report.platformKey);
        if (!loadedBaseline) {
            std::fprintf(stderr, "[bench] Failed loading baseline: %s\n", loadedBaseline.error().c_str());
            return 1;
        }
        report.gateResult = evaluateRegressionGate(report, *loadedBaseline, configuration.baselinePath->string());
    }

    const nlohmann::json reportJson = serializeBenchmarkReportToJson(report);
    if (auto writeReport = writeJsonDocumentToFile(configuration.outputReportPath, reportJson); !writeReport) {
        std::fprintf(stderr, "[bench] Failed writing JSON report: %s\n", writeReport.error().c_str());
        return 1;
    }

    std::cout << reportJson.dump(2) << '\n';
    printHumanSummaryToStderr(report);
    std::fprintf(stderr, "[bench] Saved JSON report: %s\n", configuration.outputReportPath.string().c_str());

    if (configuration.enforceRegressionGate && report.gateResult.evaluated && !report.gateResult.passed) {
        return 1;
    }
    return 0;
}

} // namespace

int main(int argumentCount, char** argumentValues) {
    try {
        return runBenchmarkCommandLine(argumentCount, argumentValues);
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[bench] Unhandled exception: %s\n", failure.what());
        return 1;
    } catch (...) {
        std::fprintf(stderr, "[bench] Unhandled unknown exception.\n");
        return 1;
    }
}
