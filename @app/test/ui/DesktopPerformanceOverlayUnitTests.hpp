#pragma once

#include "frame-profiler/schema/FrameProfilerSnapshot.hpp"
#include "mcp/fn/DescribeFrameProfiler.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "ui/diagnostics/fn/EvaluatePerformanceMetrics.hpp"
#include "ui/diagnostics/fn/FormatPerformanceOverlay.hpp"

#include <cmath>
#include <cstdio>
#include <string>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyPerformanceOverlayRollingMetricsUnitContracts() {
    ui::PerformanceFrameRingBuffer ringBuffer{};
    const auto emptySummary = ui::evaluatePerformanceRollingSummary(ringBuffer);
    if (emptySummary.sampleCount != 0U || emptySummary.framesPerSecond != 0.0) {
        std::fprintf(stderr, "[perf-overlay-test] Empty rolling summary mismatch.\n");
        return false;
    }

    const auto emptyFormatted = ui::formatPerformanceOverlay(
        emptySummary, ui::PerformanceOverlayContext{
                          .surfaceModeActive = false,
                          .hasPlanet = false,
                          .renderWidthPixels = 1440U,
                          .renderHeightPixels = 900U,
                          .brickPoolUsedCount = 0U,
                          .brickPoolCapacityCount = terrain::sparseSdf::sparseSdfTotalBrickSlotCapacity,
                          .activeMeshletCount = 0U,
                          .activeSurfelCount = 0U,
                          .buildCommitShortHash = {},
                      });
    if (emptyFormatted.performanceLine.find("-- FPS") == std::string::npos ||
        emptyFormatted.rendererLine.find("Adaptive GPU (0 max patches)") == std::string::npos ||
        emptyFormatted.rendererLine.find("1440x900") == std::string::npos ||
        emptyFormatted.contextLine != "No planet · unknown") {
        std::fprintf(stderr, "[perf-overlay-test] Empty/fallback formatting mismatch: '%s' | '%s' | '%s'\n",
                     emptyFormatted.performanceLine.c_str(), emptyFormatted.rendererLine.c_str(),
                     emptyFormatted.contextLine.c_str());
        return false;
    }

    const auto clayFormatted = ui::formatPerformanceOverlay(
        emptySummary, ui::PerformanceOverlayContext{
                          .surfaceModeActive = true,
                          .hasPlanet = true,
                          .clayGeometryMode = true,
                          .planetSeed = 42U,
                          .renderWidthPixels = 1440U,
                          .renderHeightPixels = 900U,
                          .brickPoolUsedCount = 128U,
                          .brickPoolCapacityCount = terrain::sparseSdf::sparseSdfTotalBrickSlotCapacity,
                          .activeMeshletCount = 64U,
                          .activeSurfelCount = 0U,
                          .dominantArchetypeLabel = "Granite",
                          .buildCommitShortHash = "abc1234",
                      });
    if (clayFormatted.contextLine != "Granite · Seed 42 · abc1234 · CLAY") {
        std::fprintf(stderr, "[perf-overlay-test] Clay mode context line mismatch: '%s'\n",
                     clayFormatted.contextLine.c_str());
        return false;
    }

    // 98 samples at 10.0 ms, 1 at 25.0 ms, 1 at 50.0 ms -> avg = 10.55 ms, nearest-rank p99 = 25.0 ms.
    for (int sampleIndex = 0; sampleIndex < 98; ++sampleIndex) {
        ui::recordPerformanceFrameSample(
            ringBuffer, {.frameTimeMilliseconds = 10.0, .cpuWorkMilliseconds = 2.0, .gpuEncodeMilliseconds = 1.0});
    }
    ui::recordPerformanceFrameSample(
        ringBuffer, {.frameTimeMilliseconds = 25.0, .cpuWorkMilliseconds = 6.0, .gpuEncodeMilliseconds = 3.0});
    ui::recordPerformanceFrameSample(
        ringBuffer, {.frameTimeMilliseconds = 50.0, .cpuWorkMilliseconds = 12.0, .gpuEncodeMilliseconds = 6.0});
    const auto summary = ui::evaluatePerformanceRollingSummary(ringBuffer);
    const double expectedAverage = 10.55;
    const double expectedFramesPerSecond = 1000.0 / expectedAverage;
    if (summary.sampleCount != 100U || std::abs(summary.averageFrameTimeMilliseconds - expectedAverage) > 1.0e-9 ||
        std::abs(summary.framesPerSecond - expectedFramesPerSecond) > 1.0e-9 ||
        std::abs(summary.ninetyNinthPercentileFrameTimeMilliseconds - 25.0) > 1.0e-9 ||
        std::abs(summary.averageCpuWorkMilliseconds - 2.14) > 1.0e-9 ||
        std::abs(summary.averageGpuEncodeMilliseconds - 1.07) > 1.0e-9) {
        std::fprintf(stderr,
                     "[perf-overlay-test] 100-sample summary mismatch: n=%u avg=%.4f p99=%.4f cpu=%.4f gpu=%.4f\n",
                     summary.sampleCount, summary.averageFrameTimeMilliseconds,
                     summary.ninetyNinthPercentileFrameTimeMilliseconds, summary.averageCpuWorkMilliseconds,
                     summary.averageGpuEncodeMilliseconds);
        return false;
    }

    // Ring buffer wraparound: overwrite all 120 slots cleanly, evicting early 100 ms spikes.
    ui::resetPerformanceFrameRingBuffer(ringBuffer);
    for (int sampleIndex = 0; sampleIndex < 30; ++sampleIndex) {
        ui::recordPerformanceFrameSample(
            ringBuffer, {.frameTimeMilliseconds = 100.0, .cpuWorkMilliseconds = 40.0, .gpuEncodeMilliseconds = 20.0});
    }
    for (int sampleIndex = 0; sampleIndex < 118; ++sampleIndex) {
        ui::recordPerformanceFrameSample(
            ringBuffer, {.frameTimeMilliseconds = 16.0, .cpuWorkMilliseconds = 3.0, .gpuEncodeMilliseconds = 1.5});
    }
    for (int sampleIndex = 0; sampleIndex < 2; ++sampleIndex) {
        ui::recordPerformanceFrameSample(
            ringBuffer, {.frameTimeMilliseconds = 32.0, .cpuWorkMilliseconds = 8.0, .gpuEncodeMilliseconds = 4.0});
    }
    const auto wrappedSummary = ui::evaluatePerformanceRollingSummary(ringBuffer);
    if (wrappedSummary.sampleCount != ui::performanceOverlaySampleCapacity ||
        std::abs(wrappedSummary.ninetyNinthPercentileFrameTimeMilliseconds - 32.0) > 1.0e-9 ||
        std::abs(wrappedSummary.averageFrameTimeMilliseconds - ((118.0 * 16.0 + 2.0 * 32.0) / 120.0)) > 1.0e-9) {
        std::fprintf(stderr, "[perf-overlay-test] Wraparound summary mismatch: n=%u avg=%.4f p99=%.4f\n",
                     wrappedSummary.sampleCount, wrappedSummary.averageFrameTimeMilliseconds,
                     wrappedSummary.ninetyNinthPercentileFrameTimeMilliseconds);
        return false;
    }

    // Idle gap guard: long idle sleeps fall back to active frame work while real stalls and VSync intervals stay
    // intact.
    const double idleFallback = ui::resolveEffectiveFrameIntervalMilliseconds(4000.0, 4.0, true);
    const double realStall = ui::resolveEffectiveFrameIntervalMilliseconds(700.0, 680.0, true);
    const double vsyncCadence = ui::resolveEffectiveFrameIntervalMilliseconds(16.67, 2.5, true);
    if (std::abs(idleFallback - 4.0) > 1.0e-9 || std::abs(realStall - 700.0) > 1.0e-9 ||
        std::abs(vsyncCadence - 16.67) > 1.0e-9) {
        std::fprintf(stderr, "[perf-overlay-test] Idle gap resolution mismatch: %.3f %.3f %.3f\n", idleFallback,
                     realStall, vsyncCadence);
        return false;
    }

    // Frame profiler F3 overlay formatting & MCP JSON snapshot projection unit checks.
    engine::frameProfiler::FrameProfilerSnapshot syntheticProfiler{};
    syntheticProfiler.compileTimeEnabled = true;
    syntheticProfiler.frameSequenceNumber = 24U;
    syntheticProfiler.rollingFrameSampleCount = 24U;
    syntheticProfiler.lastFrameDurationMilliseconds = 3.8;
    syntheticProfiler.fiftiethPercentileFrameTimeMilliseconds = 3.5;
    syntheticProfiler.ninetyFifthPercentileFrameTimeMilliseconds = 4.1;
    syntheticProfiler.ninetyNinthPercentileFrameTimeMilliseconds = 4.6;
    syntheticProfiler.mallocCountPerFrame = 0U;
    syntheticProfiler.allocatedBytesPerFrame = 0U;
    syntheticProfiler.workQueueUtilization = 0.25;
    syntheticProfiler.workQueueCompletedBatchCount = 2U;
    syntheticProfiler.workQueueThreadCapacity = 4U;
    syntheticProfiler.topCpuZoneCount = 3U;
    syntheticProfiler.topCpuZones[0] = {
        .zoneIdentifier = engine::stringIdentifier::makeCompileTimeStringIdentifier("DesktopFrameTotal"),
        .zoneName = "DesktopFrameTotal",
        .domain = engine::frameProfiler::FrameProfilerZoneDomain::Cpu,
        .lastFrameCallCount = 1U,
        .rollingSampleCount = 24U,
        .lastFrameMilliseconds = 3.8,
        .fiftiethPercentileMilliseconds = 3.5,
        .ninetyNinthPercentileMilliseconds = 4.6,
        .maximumMilliseconds = 4.8,
    };
    syntheticProfiler.topCpuZones[1] = {
        .zoneIdentifier = engine::stringIdentifier::makeCompileTimeStringIdentifier("VisibilityAndTerrainRender"),
        .zoneName = "VisibilityAndTerrainRender",
        .domain = engine::frameProfiler::FrameProfilerZoneDomain::Cpu,
        .lastFrameCallCount = 1U,
        .rollingSampleCount = 24U,
        .lastFrameMilliseconds = 2.1,
        .fiftiethPercentileMilliseconds = 1.9,
        .ninetyNinthPercentileMilliseconds = 2.4,
        .maximumMilliseconds = 2.6,
    };
    syntheticProfiler.topCpuZones[2] = {
        .zoneIdentifier = engine::stringIdentifier::makeCompileTimeStringIdentifier("HudAndRmlUi"),
        .zoneName = "HudAndRmlUi",
        .domain = engine::frameProfiler::FrameProfilerZoneDomain::Cpu,
        .lastFrameCallCount = 1U,
        .rollingSampleCount = 24U,
        .lastFrameMilliseconds = 0.4,
        .fiftiethPercentileMilliseconds = 0.3,
        .ninetyNinthPercentileMilliseconds = 0.5,
        .maximumMilliseconds = 0.6,
    };
    syntheticProfiler.topGpuZoneCount = 2U;
    syntheticProfiler.topGpuZones[0] = {
        .zoneIdentifier = engine::stringIdentifier::makeCompileTimeStringIdentifier("GpuDeferredShading"),
        .zoneName = "GpuDeferredShading",
        .domain = engine::frameProfiler::FrameProfilerZoneDomain::Gpu,
        .lastFrameCallCount = 1U,
        .rollingSampleCount = 24U,
        .lastFrameMilliseconds = 1.1,
        .fiftiethPercentileMilliseconds = 1.0,
        .ninetyNinthPercentileMilliseconds = 1.3,
        .maximumMilliseconds = 1.4,
    };
    syntheticProfiler.topGpuZones[1] = {
        .zoneIdentifier = engine::stringIdentifier::makeCompileTimeStringIdentifier("GpuVirtualShadowMaps"),
        .zoneName = "GpuVirtualShadowMaps",
        .domain = engine::frameProfiler::FrameProfilerZoneDomain::Gpu,
        .lastFrameCallCount = 1U,
        .rollingSampleCount = 24U,
        .lastFrameMilliseconds = 0.5,
        .fiftiethPercentileMilliseconds = 0.4,
        .ninetyNinthPercentileMilliseconds = 0.6,
        .maximumMilliseconds = 0.7,
    };

    const auto profiledLines = ui::formatPerformanceOverlay(summary, ui::PerformanceOverlayContext{
                                                                         .surfaceModeActive = true,
                                                                         .hasPlanet = true,
                                                                         .planetSeed = 42U,
                                                                         .renderWidthPixels = 1280U,
                                                                         .renderHeightPixels = 720U,
                                                                         .buildCommitShortHash = "abc1234",
                                                                         .frameProfiler = syntheticProfiler,
                                                                     });
    if (profiledLines.profilerLine != "Profiler p99 4.6 ms · malloc 0/f (0 B) · WorkQ 25%" ||
        profiledLines.zonesLine != "CPU: Render 2.4, HUD 0.5 · GPU: Deferred 1.3, VSM 0.6 ms") {
        std::fprintf(stderr, "[perf-overlay-test] Profiler line formatting mismatch:\n  profiler='%s'\n  zones='%s'\n",
                     profiledLines.profilerLine.c_str(), profiledLines.zonesLine.c_str());
        return false;
    }

    const auto disabledLines = ui::formatPerformanceOverlay(
        emptySummary, ui::PerformanceOverlayContext{
                          .frameProfiler = engine::frameProfiler::FrameProfilerSnapshot{.compileTimeEnabled = false},
                      });
    if (disabledLines.profilerLine != "Profiler off (0-instr release)" || !disabledLines.zonesLine.empty()) {
        std::fprintf(stderr, "[perf-overlay-test] Disabled profiler line formatting mismatch.\n");
        return false;
    }

    const nlohmann::json profilerJson = describeFrameProfilerSnapshot(syntheticProfiler);
    if (!profilerJson.at("compileTimeEnabled").get<bool>() ||
        profilerJson.at("mallocCountPerFrame").get<std::uint64_t>() != 0U ||
        std::abs(profilerJson.at("workQueueUtilization").get<double>() - 0.25) > 1.0e-9 ||
        std::abs(profilerJson.at("ninetyNinthPercentileFrameTimeMilliseconds").get<double>() - 4.6) > 1.0e-9 ||
        profilerJson.at("topCpuZones").size() != 3U || profilerJson.at("topGpuZones").size() != 2U ||
        profilerJson.at("topCpuZones")[1].at("name").get<std::string>() != "VisibilityAndTerrainRender" ||
        profilerJson.at("topGpuZones")[0].at("name").get<std::string>() != "GpuDeferredShading") {
        std::fprintf(stderr, "[perf-overlay-test] MCP frameProfiler JSON schema mismatch.\n");
        return false;
    }

    return true;
}

} // namespace derivean::application::test
