#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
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

    return true;
}

} // namespace derivean::application::test
