#pragma once

#include "performance-benchmark/constant/BenchmarkRouteConstants.hpp"
#include "performance-benchmark/fn/EvaluateMetricDistribution.hpp"
#include "performance-benchmark/schema/BenchmarkFrameSample.hpp"
#include "performance-benchmark/schema/BenchmarkReport.hpp"
#include "surface-explorer/schema/SurfaceMotion.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <span>
#include <string>
#include <vector>

namespace derivean::application::benchmark {

// Deterministic per-frame camera orientation, cruise speed, and motion input along the fixed Seed 42 route.
struct RouteSegmentStep {
    std::size_t segmentIndex = 0U;
    double cruiseSpeedMetersPerSecond = 18.0;
    double yawRadians = 0.0;
    double pitchRadians = -0.18;
    engine::surfaceExplorer::SurfaceMotion motion{};
};

[[nodiscard]] inline RouteSegmentStep evaluateFixedRouteStep(std::uint32_t frameIndex, std::uint32_t totalFrameCount,
                                                             double initialYawRadians) noexcept {
    const std::uint32_t firstSegmentEnd = std::max(1U, totalFrameCount / 3U);
    const std::uint32_t secondSegmentEnd = std::max(firstSegmentEnd + 1U, (totalFrameCount * 2U) / 3U);
    if (frameIndex < firstSegmentEnd) {
        const double progress = static_cast<double>(frameIndex) / static_cast<double>(firstSegmentEnd);
        return RouteSegmentStep{
            .segmentIndex = 0U,
            .cruiseSpeedMetersPerSecond = 18.0,
            .yawRadians = initialYawRadians + 0.35 * std::sin(progress * std::numbers::pi * 2.0),
            .pitchRadians = -0.18,
            .motion = engine::surfaceExplorer::SurfaceMotion{.forward = 1.0},
        };
    }
    if (frameIndex < secondSegmentEnd) {
        const std::uint32_t span = std::max(1U, secondSegmentEnd - firstSegmentEnd);
        const double progress = static_cast<double>(frameIndex - firstSegmentEnd) / static_cast<double>(span);
        return RouteSegmentStep{
            .segmentIndex = 1U,
            .cruiseSpeedMetersPerSecond = 48.0,
            .yawRadians = initialYawRadians + progress * (0.65 * std::numbers::pi),
            .pitchRadians = -0.22 - 0.06 * std::sin(progress * std::numbers::pi),
            .motion = engine::surfaceExplorer::SurfaceMotion{.forward = 0.7, .vertical = 0.8},
        };
    }
    const std::uint32_t span = std::max(1U, totalFrameCount - secondSegmentEnd);
    const double progress = static_cast<double>(frameIndex - secondSegmentEnd) / static_cast<double>(span);
    return RouteSegmentStep{
        .segmentIndex = 2U,
        .cruiseSpeedMetersPerSecond = 105.0,
        .yawRadians = initialYawRadians + (0.65 * std::numbers::pi) - 0.25 * progress,
        .pitchRadians = -0.24,
        .motion = engine::surfaceExplorer::SurfaceMotion{.forward = 1.0},
    };
}

inline void summarizeSamplesIntoReport(std::span<const BenchmarkFrameSample> samples, BenchmarkReport& reportInOut) {
    std::vector<double> cpuValues;
    std::vector<double> cpuEncodeValues;
    std::vector<double> gpuValues;
    std::vector<double> allocationValues;
    std::vector<double> drawCallValues;
    cpuValues.reserve(samples.size());
    cpuEncodeValues.reserve(samples.size());
    gpuValues.reserve(samples.size());
    allocationValues.reserve(samples.size());
    drawCallValues.reserve(samples.size());

    double operatorNewTotal = 0.0;
    double sdlAllocationTotal = 0.0;
    double allocatedBytesTotal = 0.0;
    for (const BenchmarkFrameSample& sample : samples) {
        cpuValues.push_back(sample.cpuMilliseconds);
        cpuEncodeValues.push_back(sample.cpuEncodeMilliseconds);
        gpuValues.push_back(sample.gpuMilliseconds);
        allocationValues.push_back(static_cast<double>(sample.allocations.totalAllocationCount()));
        drawCallValues.push_back(static_cast<double>(sample.drawCallCount));
        operatorNewTotal += static_cast<double>(sample.allocations.operatorNewAllocationCount);
        sdlAllocationTotal += static_cast<double>(sample.allocations.sdlMemoryAllocationCount);
        allocatedBytesTotal += static_cast<double>(sample.allocations.allocatedByteCount);
    }

    reportInOut.cpuMilliseconds = evaluateMetricDistribution(cpuValues);
    reportInOut.cpuEncodeMilliseconds = evaluateMetricDistribution(cpuEncodeValues);
    reportInOut.gpuMilliseconds = evaluateMetricDistribution(gpuValues);
    reportInOut.allocationsPerFrame = evaluateMetricDistribution(allocationValues);
    reportInOut.drawCallsPerFrame = evaluateMetricDistribution(drawCallValues);
    if (!samples.empty()) {
        const double inverseCount = 1.0 / static_cast<double>(samples.size());
        reportInOut.meanOperatorNewAllocationsPerFrame = operatorNewTotal * inverseCount;
        reportInOut.meanSdlAllocationsPerFrame = sdlAllocationTotal * inverseCount;
        reportInOut.meanAllocatedBytesPerFrame = allocatedBytesTotal * inverseCount;
    }

    reportInOut.segments.clear();
    reportInOut.segments.reserve(benchmarkRouteSegmentCount);
    for (std::size_t segmentIndex = 0U; segmentIndex < benchmarkRouteSegmentCount; ++segmentIndex) {
        std::vector<double> segmentCpu;
        std::vector<double> segmentGpu;
        std::vector<double> segmentAllocations;
        std::vector<double> segmentDrawCalls;
        for (const BenchmarkFrameSample& sample : samples) {
            if (sample.segmentIndex != segmentIndex) {
                continue;
            }
            segmentCpu.push_back(sample.cpuMilliseconds);
            segmentGpu.push_back(sample.gpuMilliseconds);
            segmentAllocations.push_back(static_cast<double>(sample.allocations.totalAllocationCount()));
            segmentDrawCalls.push_back(static_cast<double>(sample.drawCallCount));
        }
        if (segmentCpu.empty()) {
            continue;
        }
        reportInOut.segments.push_back(BenchmarkSegmentSummary{
            .segmentName = std::string(benchmarkRouteSegmentNames[segmentIndex]),
            .frameCount = static_cast<std::uint32_t>(segmentCpu.size()),
            .cpuMilliseconds = evaluateMetricDistribution(segmentCpu),
            .gpuMilliseconds = evaluateMetricDistribution(segmentGpu),
            .allocationsPerFrame = evaluateMetricDistribution(segmentAllocations),
            .drawCallsPerFrame = evaluateMetricDistribution(segmentDrawCalls),
        });
    }
}

} // namespace derivean::application::benchmark
