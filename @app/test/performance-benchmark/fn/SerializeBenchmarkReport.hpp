#pragma once

#include "performance-benchmark/constant/BenchmarkRouteConstants.hpp"
#include "performance-benchmark/schema/BenchmarkReport.hpp"

#include <cmath>
#include <expected>
#include <filesystem>
#include <fstream>
#include <nlohmann/json.hpp>
#include <string>

namespace derivean::application::benchmark {

namespace detail {

[[nodiscard]] inline double roundToThreeDecimals(double value) noexcept {
    if (!std::isfinite(value)) {
        return 0.0;
    }
    return std::round(value * 1000.0) / 1000.0;
}

[[nodiscard]] inline double bytesToMegabytesRounded(std::size_t byteCount) noexcept {
    return roundToThreeDecimals(static_cast<double>(byteCount) / bytesPerMegabyteBinary);
}

[[nodiscard]] inline nlohmann::json serializeDistribution(const MetricDistributionSummary& summary) {
    return nlohmann::json{
        {"p50", roundToThreeDecimals(summary.fiftiethPercentile)},
        {"p99", roundToThreeDecimals(summary.ninetyNinthPercentile)},
        {"mean", roundToThreeDecimals(summary.mean)},
        {"min", roundToThreeDecimals(summary.minimum)},
        {"max", roundToThreeDecimals(summary.maximum)},
    };
}

[[nodiscard]] inline nlohmann::json makeBudgetJson(double baselineValue, double relativeMargin, double absoluteFloor) {
    return nlohmann::json{
        {"baseline", roundToThreeDecimals(baselineValue)},
        {"relativeMargin", relativeMargin},
        {"absoluteFloor", absoluteFloor},
    };
}

} // namespace detail

// Serializes the full benchmark report to canonical JSON matching the issue #846 metrics contract.
[[nodiscard]] inline nlohmann::json serializeBenchmarkReportToJson(const BenchmarkReport& report) {
    nlohmann::json cpuJson = detail::serializeDistribution(report.cpuMilliseconds);
    cpuJson["encodeP50"] = detail::roundToThreeDecimals(report.cpuEncodeMilliseconds.fiftiethPercentile);
    cpuJson["encodeP99"] = detail::roundToThreeDecimals(report.cpuEncodeMilliseconds.ninetyNinthPercentile);

    nlohmann::json allocationsJson = detail::serializeDistribution(report.allocationsPerFrame);
    allocationsJson["operatorNewMean"] = detail::roundToThreeDecimals(report.meanOperatorNewAllocationsPerFrame);
    allocationsJson["sdlAllocationMean"] = detail::roundToThreeDecimals(report.meanSdlAllocationsPerFrame);
    allocationsJson["allocatedBytesMean"] = detail::roundToThreeDecimals(report.meanAllocatedBytesPerFrame);

    nlohmann::json segmentsArray = nlohmann::json::array();
    for (const BenchmarkSegmentSummary& segment : report.segments) {
        segmentsArray.push_back(nlohmann::json{
            {"name", segment.segmentName},
            {"frames", segment.frameCount},
            {"cpuMs", detail::serializeDistribution(segment.cpuMilliseconds)},
            {"gpuMs", detail::serializeDistribution(segment.gpuMilliseconds)},
            {"mallocsPerFrame", detail::serializeDistribution(segment.allocationsPerFrame)},
            {"drawCalls", detail::serializeDistribution(segment.drawCallsPerFrame)},
        });
    }

    nlohmann::json violationsArray = nlohmann::json::array();
    for (const RegressionGateViolation& violation : report.gateResult.violations) {
        violationsArray.push_back(nlohmann::json{
            {"metric", violation.metricName},
            {"unit", violation.unit},
            {"actual", detail::roundToThreeDecimals(violation.actualValue)},
            {"baseline", detail::roundToThreeDecimals(violation.baselineValue)},
            {"maxAllowed", detail::roundToThreeDecimals(violation.maximumAllowedValue)},
        });
    }

    const auto& breakdown = report.surfaceGpuMemoryBreakdown;
    return nlohmann::json{
        {"schemaVersion", report.schemaVersion},
        {"benchmarkName", report.benchmarkName},
        {"gitRevision", report.gitRevision},
        {"platform", report.platformKey},
        {"gpuDriver", report.gpuDriverName},
        {"configuration",
         {
             {"seed", report.configuration.planetSeed},
             {"planetInitializationMode", report.planetInitializationMode},
             {"surfaceRefinements", report.configuration.surfaceRefinements},
             {"stepCount", benchmarkPlanetStepCount},
             {"targetStep", benchmarkPlanetTargetStep},
             {"resolutionWidthPixels", report.configuration.resolutionWidthPixels},
             {"resolutionHeightPixels", report.configuration.resolutionHeightPixels},
             {"warmupFrames", report.configuration.warmupFrameCount},
             {"measuredFrames", report.configuration.measuredFrameCount},
             {"simulatedDurationSeconds",
              detail::roundToThreeDecimals(static_cast<double>(report.configuration.measuredFrameCount) *
                                           benchmarkRouteStepDeltaSeconds)},
             {"routeStepDeltaSeconds", benchmarkRouteStepDeltaSeconds},
             {"routeStartLatitudeDegrees", detail::roundToThreeDecimals(report.routeStartLatitudeDegrees)},
             {"routeStartLongitudeDegrees", detail::roundToThreeDecimals(report.routeStartLongitudeDegrees)},
             {"routeStartWaterDepthMeters", detail::roundToThreeDecimals(report.routeStartWaterDepthMeters)},
         }},
        {"timing",
         {
             {"startupMilliseconds", detail::roundToThreeDecimals(report.startupMilliseconds)},
             {"warmupMilliseconds", detail::roundToThreeDecimals(report.warmupMilliseconds)},
             {"measuredWallMilliseconds", detail::roundToThreeDecimals(report.measuredWallMilliseconds)},
         }},
        {"metrics",
         {
             {"cpuMs", std::move(cpuJson)},
             {"gpuMs", detail::serializeDistribution(report.gpuMilliseconds)},
             {"vramMB", detail::bytesToMegabytesRounded(report.peakVideoMemoryBytes)},
             {"mallocsPerFrame", std::move(allocationsJson)},
             {"drawCalls", detail::serializeDistribution(report.drawCallsPerFrame)},
         }},
        {"vramBreakdownMB",
         {
             {"visibilityBuffer", detail::bytesToMegabytesRounded(breakdown.visibilityBufferBytes)},
             {"sparseSignedDistance", detail::bytesToMegabytesRounded(breakdown.sparseSignedDistanceBytes)},
             {"liveMesoSurfaceTilePool", detail::bytesToMegabytesRounded(breakdown.liveMesoSurfaceTilePoolBytes)},
             {"adaptiveTerrain", detail::bytesToMegabytesRounded(breakdown.adaptiveTerrainBytes)},
             {"gpuTerrainMeshlets", detail::bytesToMegabytesRounded(breakdown.gpuTerrainMeshletsBytes)},
             {"prismaticColumnMeshlets", detail::bytesToMegabytesRounded(breakdown.prismaticColumnMeshletsBytes)},
             {"gpuFluid", detail::bytesToMegabytesRounded(breakdown.gpuFluidBytes)},
             {"gpuSurfels", detail::bytesToMegabytesRounded(breakdown.gpuSurfelsBytes)},
             {"proceduralPbrTextureCache", detail::bytesToMegabytesRounded(breakdown.proceduralPbrTextureCacheBytes)},
             {"cascadeShadows", detail::bytesToMegabytesRounded(breakdown.cascadeShadowsBytes)},
             {"screenSpaceOcclusion", detail::bytesToMegabytesRounded(breakdown.screenSpaceOcclusionBytes)},
             {"sdfGlobalIllumination", detail::bytesToMegabytesRounded(breakdown.sdfGlobalIlluminationBytes)},
             {"temporalAntialiasing", detail::bytesToMegabytesRounded(breakdown.temporalAntialiasingBytes)},
             {"hdrBloom", detail::bytesToMegabytesRounded(breakdown.hdrBloomBytes)},
             {"surfaceLightingClipmap", detail::bytesToMegabytesRounded(breakdown.surfaceLightingClipmapBytes)},
             {"planetSurfaceSky", detail::bytesToMegabytesRounded(breakdown.planetSurfaceSkyBytes)},
             {"atmosphereLookup", detail::bytesToMegabytesRounded(breakdown.atmosphereLookupBytes)},
             {"volumetricCloudNoise", detail::bytesToMegabytesRounded(breakdown.volumetricCloudNoiseBytes)},
             {"oceanWaveField", detail::bytesToMegabytesRounded(breakdown.oceanWaveFieldBytes)},
             {"dynamicSurfaceVoxels", detail::bytesToMegabytesRounded(breakdown.dynamicSurfaceVoxelsBytes)},
             {"spaceSky", detail::bytesToMegabytesRounded(report.spaceSkyGpuBytes)},
             {"thermalGlobe", detail::bytesToMegabytesRounded(report.thermalGlobeGpuBytes)},
             {"framebufferTargets", detail::bytesToMegabytesRounded(report.framebufferTargetGpuBytes)},
         }},
        {"segments", std::move(segmentsArray)},
        {"gate",
         {
             {"evaluated", report.gateResult.evaluated},
             {"passed", report.gateResult.passed},
             {"baselinePath", report.gateResult.baselinePath},
             {"matchedPlatformProfile", report.gateResult.matchedPlatformProfile},
             {"violations", std::move(violationsArray)},
         }},
    };
}

// Builds a checked-in baseline JSON document from a freshly calibrated benchmark run, preserving any sibling
// platform profiles already present in existingDocument.
[[nodiscard]] inline nlohmann::json buildRegressionBaselineJsonFromReport(
    const BenchmarkReport& report, const nlohmann::json* existingDocument = nullptr) {
    const double videoMemoryMegabytes = static_cast<double>(report.peakVideoMemoryBytes) / bytesPerMegabyteBinary;
    const nlohmann::json platformProfile{
        {"recordedGitRevision", report.gitRevision},
        {"gpuDriver", report.gpuDriverName},
        {"budgets",
         {
             {"cpuMsP50",
              detail::makeBudgetJson(report.cpuMilliseconds.fiftiethPercentile, defaultCpuMedianRelativeMargin,
                                     defaultCpuMedianAbsoluteFloorMilliseconds)},
             {"cpuMsP99",
              detail::makeBudgetJson(report.cpuMilliseconds.ninetyNinthPercentile, defaultCpuNinetyNinthRelativeMargin,
                                     defaultCpuNinetyNinthAbsoluteFloorMilliseconds)},
             {"gpuMsP50",
              detail::makeBudgetJson(report.gpuMilliseconds.fiftiethPercentile, defaultGpuMedianRelativeMargin,
                                     defaultGpuMedianAbsoluteFloorMilliseconds)},
             {"gpuMsP99",
              detail::makeBudgetJson(report.gpuMilliseconds.ninetyNinthPercentile, defaultGpuNinetyNinthRelativeMargin,
                                     defaultGpuNinetyNinthAbsoluteFloorMilliseconds)},
             {"vramMB", detail::makeBudgetJson(videoMemoryMegabytes, defaultVideoMemoryRelativeMargin,
                                               defaultVideoMemoryAbsoluteFloorMegabytes)},
             {"mallocsPerFrameP50",
              detail::makeBudgetJson(report.allocationsPerFrame.fiftiethPercentile, defaultAllocationsRelativeMargin,
                                     defaultAllocationsAbsoluteFloorCount)},
             {"mallocsPerFrameP99",
              detail::makeBudgetJson(report.allocationsPerFrame.ninetyNinthPercentile, defaultAllocationsRelativeMargin,
                                     defaultAllocationsAbsoluteFloorCount)},
             {"drawCallsP99", detail::makeBudgetJson(report.drawCallsPerFrame.ninetyNinthPercentile, 0.0,
                                                     static_cast<double>(defaultDrawCallMarginCount))},
         }},
    };

    nlohmann::json platforms = nlohmann::json::object();
    if (existingDocument != nullptr && existingDocument->is_object() && existingDocument->contains("platforms") &&
        (*existingDocument)["platforms"].is_object()) {
        platforms = (*existingDocument)["platforms"];
    }
    platforms[report.platformKey] = platformProfile;
    platforms["default"] = platformProfile;

    return nlohmann::json{
        {"schemaVersion", benchmarkReportSchemaVersion},
        {"benchmarkName", report.benchmarkName},
        {"notes", "Calibrated Seed 42 headless 5s fixed-route regression gate baseline. Refresh intentionally after "
                  "verified performance sprints via: mise run bench -- --update-baseline"},
        {"platforms", std::move(platforms)},
    };
}

[[nodiscard]] inline std::expected<void, std::string> writeJsonDocumentToFile(const std::filesystem::path& filePath,
                                                                              const nlohmann::json& document) {
    std::error_code directoryError;
    if (filePath.has_parent_path()) {
        std::filesystem::create_directories(filePath.parent_path(), directoryError);
        if (directoryError) {
            return std::unexpected("Could not create parent directory for '" + filePath.string() +
                                   "': " + directoryError.message());
        }
    }
    const std::filesystem::path temporaryPath = filePath.string() + ".tmp";
    {
        std::ofstream outputStream(temporaryPath, std::ios::binary | std::ios::trunc);
        if (!outputStream) {
            return std::unexpected("Could not open JSON output file for writing: " + temporaryPath.string());
        }
        outputStream << document.dump(2) << '\n';
        if (!outputStream.good()) {
            return std::unexpected("Failed writing JSON output file: " + temporaryPath.string());
        }
    }
    std::error_code renameError;
    std::filesystem::rename(temporaryPath, filePath, renameError);
    if (renameError) {
        std::filesystem::remove(temporaryPath, directoryError);
        return std::unexpected("Could not atomically replace '" + filePath.string() + "': " + renameError.message());
    }
    return {};
}

} // namespace derivean::application::benchmark
