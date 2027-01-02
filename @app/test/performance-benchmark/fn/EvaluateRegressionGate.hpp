#pragma once

#include "performance-benchmark/constant/BenchmarkRouteConstants.hpp"
#include "performance-benchmark/schema/BenchmarkReport.hpp"
#include "performance-benchmark/schema/RegressionBaseline.hpp"
#include "performance-benchmark/schema/RegressionGateResult.hpp"

#include <cmath>
#include <expected>
#include <filesystem>
#include <fstream>
#include <nlohmann/json.hpp>
#include <string>
#include <string_view>

namespace derivean::application::benchmark {

namespace detail {

[[nodiscard]] inline std::expected<MetricRegressionBudget, std::string> parseMetricBudget(
    const nlohmann::json& budgetObject, std::string_view metricKey) {
    if (!budgetObject.is_object()) {
        return std::unexpected("Baseline budget '" + std::string(metricKey) + "' must be a JSON object.");
    }
    const double baselineValue = budgetObject.value("baseline", -1.0);
    const double relativeMargin = budgetObject.value("relativeMargin", 0.0);
    const double absoluteFloor = budgetObject.value("absoluteFloor", 0.0);
    if (!std::isfinite(baselineValue) || baselineValue < 0.0 || !std::isfinite(relativeMargin) ||
        relativeMargin < 0.0 || !std::isfinite(absoluteFloor) || absoluteFloor < 0.0) {
        return std::unexpected("Baseline budget '" + std::string(metricKey) +
                               "' contains invalid negative/NaN values.");
    }
    return MetricRegressionBudget{
        .baselineValue = baselineValue,
        .relativeMargin = relativeMargin,
        .absoluteFloor = absoluteFloor,
    };
}

inline void checkRegressionCeiling(std::string_view metricName, std::string_view unit, double actualValue,
                                   const MetricRegressionBudget& budget, RegressionGateResult& gateResultInOut) {
    const double maximumAllowed = budget.maximumAllowedValue();
    if (!std::isfinite(actualValue) || actualValue > maximumAllowed) {
        gateResultInOut.passed = false;
        gateResultInOut.violations.push_back(RegressionGateViolation{
            .metricName = std::string(metricName),
            .unit = std::string(unit),
            .actualValue = actualValue,
            .baselineValue = budget.baselineValue,
            .maximumAllowedValue = maximumAllowed,
        });
    }
}

} // namespace detail

// Parses a checked-in performance baseline JSON document and selects the matching platform profile (or "default").
[[nodiscard]] inline std::expected<RegressionBaseline, std::string> parseRegressionBaselineJson(
    const nlohmann::json& document, std::string_view platformKey) {
    if (!document.is_object() || !document.contains("platforms") || !document["platforms"].is_object()) {
        return std::unexpected("Baseline JSON must contain a top-level 'platforms' object.");
    }
    const auto& platforms = document["platforms"];
    std::string matchedProfile;
    if (platforms.contains(std::string(platformKey))) {
        matchedProfile = std::string(platformKey);
    } else if (platforms.contains("default")) {
        matchedProfile = "default";
    } else {
        return std::unexpected("Baseline JSON has neither platform profile '" + std::string(platformKey) +
                               "' nor 'default'.");
    }

    const auto& profile = platforms.at(matchedProfile);
    if (!profile.is_object() || !profile.contains("budgets") || !profile["budgets"].is_object()) {
        return std::unexpected("Baseline platform profile '" + matchedProfile + "' must contain a 'budgets' object.");
    }
    const auto& budgets = profile.at("budgets");
    auto cpuMedian = detail::parseMetricBudget(budgets.value("cpuMsP50", nlohmann::json{}), "cpuMsP50");
    auto cpuNinetyNinth = detail::parseMetricBudget(budgets.value("cpuMsP99", nlohmann::json{}), "cpuMsP99");
    auto gpuMedian = detail::parseMetricBudget(budgets.value("gpuMsP50", nlohmann::json{}), "gpuMsP50");
    auto gpuNinetyNinth = detail::parseMetricBudget(budgets.value("gpuMsP99", nlohmann::json{}), "gpuMsP99");
    auto videoMemory = detail::parseMetricBudget(budgets.value("vramMB", nlohmann::json{}), "vramMB");
    auto allocationsMedian =
        detail::parseMetricBudget(budgets.value("mallocsPerFrameP50", nlohmann::json{}), "mallocsPerFrameP50");
    auto allocationsNinetyNinth =
        detail::parseMetricBudget(budgets.value("mallocsPerFrameP99", nlohmann::json{}), "mallocsPerFrameP99");
    auto drawCallsNinetyNinth =
        detail::parseMetricBudget(budgets.value("drawCallsP99", nlohmann::json{}), "drawCallsP99");

    if (!cpuMedian) {
        return std::unexpected(cpuMedian.error());
    }
    if (!cpuNinetyNinth) {
        return std::unexpected(cpuNinetyNinth.error());
    }
    if (!gpuMedian) {
        return std::unexpected(gpuMedian.error());
    }
    if (!gpuNinetyNinth) {
        return std::unexpected(gpuNinetyNinth.error());
    }
    if (!videoMemory) {
        return std::unexpected(videoMemory.error());
    }
    if (!allocationsMedian) {
        return std::unexpected(allocationsMedian.error());
    }
    if (!allocationsNinetyNinth) {
        return std::unexpected(allocationsNinetyNinth.error());
    }
    if (!drawCallsNinetyNinth) {
        return std::unexpected(drawCallsNinetyNinth.error());
    }

    return RegressionBaseline{
        .schemaVersion = document.value("schemaVersion", benchmarkReportSchemaVersion),
        .matchedPlatformProfile = std::move(matchedProfile),
        .cpuMedianMilliseconds = *cpuMedian,
        .cpuNinetyNinthMilliseconds = *cpuNinetyNinth,
        .gpuMedianMilliseconds = *gpuMedian,
        .gpuNinetyNinthMilliseconds = *gpuNinetyNinth,
        .videoMemoryMegabytes = *videoMemory,
        .allocationsMedianPerFrame = *allocationsMedian,
        .allocationsNinetyNinthPerFrame = *allocationsNinetyNinth,
        .drawCallsNinetyNinthPerFrame = *drawCallsNinetyNinth,
    };
}

[[nodiscard]] inline std::expected<RegressionBaseline, std::string> loadRegressionBaselineFile(
    const std::filesystem::path& baselinePath, std::string_view platformKey) {
    std::ifstream inputStream(baselinePath);
    if (!inputStream) {
        return std::unexpected("Unable to open regression baseline file: " + baselinePath.string());
    }
    try {
        nlohmann::json document = nlohmann::json::parse(inputStream);
        return parseRegressionBaselineJson(document, platformKey);
    } catch (const std::exception& parseError) {
        return std::unexpected("Failed parsing baseline JSON '" + baselinePath.string() + "': " + parseError.what());
    }
}

// Evaluates every performance gate ceiling against a measured report.
[[nodiscard]] inline RegressionGateResult evaluateRegressionGate(const BenchmarkReport& report,
                                                                 const RegressionBaseline& baseline,
                                                                 std::string baselinePathLabel) {
    RegressionGateResult result{
        .evaluated = true,
        .passed = true,
        .baselinePath = std::move(baselinePathLabel),
        .matchedPlatformProfile = baseline.matchedPlatformProfile,
        .violations = {},
    };
    const double videoMemoryMegabytes = static_cast<double>(report.peakVideoMemoryBytes) / bytesPerMegabyteBinary;

    detail::checkRegressionCeiling("cpuMs.p50", "ms", report.cpuMilliseconds.fiftiethPercentile,
                                   baseline.cpuMedianMilliseconds, result);
    detail::checkRegressionCeiling("cpuMs.p99", "ms", report.cpuMilliseconds.ninetyNinthPercentile,
                                   baseline.cpuNinetyNinthMilliseconds, result);
    detail::checkRegressionCeiling("gpuMs.p50", "ms", report.gpuMilliseconds.fiftiethPercentile,
                                   baseline.gpuMedianMilliseconds, result);
    detail::checkRegressionCeiling("gpuMs.p99", "ms", report.gpuMilliseconds.ninetyNinthPercentile,
                                   baseline.gpuNinetyNinthMilliseconds, result);
    detail::checkRegressionCeiling("vramMB", "MB", videoMemoryMegabytes, baseline.videoMemoryMegabytes, result);
    detail::checkRegressionCeiling("mallocsPerFrame.p50", "allocs", report.allocationsPerFrame.fiftiethPercentile,
                                   baseline.allocationsMedianPerFrame, result);
    detail::checkRegressionCeiling("mallocsPerFrame.p99", "allocs", report.allocationsPerFrame.ninetyNinthPercentile,
                                   baseline.allocationsNinetyNinthPerFrame, result);
    detail::checkRegressionCeiling("drawCalls.p99", "calls", report.drawCallsPerFrame.ninetyNinthPercentile,
                                   baseline.drawCallsNinetyNinthPerFrame, result);
    return result;
}

} // namespace derivean::application::benchmark
