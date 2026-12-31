#pragma once

#include "ui/diagnostics/constant/PerformanceOverlayConstants.hpp"
#include "ui/diagnostics/schema/PerformanceFrameRingBuffer.hpp"
#include "ui/diagnostics/schema/PerformanceRollingSummary.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::application::ui {

[[nodiscard]] inline double sanitizeNonNegativeMilliseconds(double valueMilliseconds) noexcept {
    return (std::isfinite(valueMilliseconds) && valueMilliseconds > 0.0) ? valueMilliseconds : 0.0;
}

[[nodiscard]] inline double resolveEffectiveFrameIntervalMilliseconds(double frameIntervalMilliseconds,
                                                                      double activeFrameWorkMilliseconds,
                                                                      bool hasPreviousFrameTimestamp) noexcept {
    const double sanitizedActiveWork = std::max(sanitizeNonNegativeMilliseconds(activeFrameWorkMilliseconds),
                                                performanceOverlayMinimumFrameTimeMilliseconds);
    if (!hasPreviousFrameTimestamp || !std::isfinite(frameIntervalMilliseconds) || frameIntervalMilliseconds <= 0.0) {
        return sanitizedActiveWork;
    }
    if (frameIntervalMilliseconds > performanceOverlayIdleGapThresholdMilliseconds &&
        frameIntervalMilliseconds > sanitizedActiveWork * 2.0) {
        return sanitizedActiveWork;
    }
    return std::max(frameIntervalMilliseconds, performanceOverlayMinimumFrameTimeMilliseconds);
}

inline void resetPerformanceFrameRingBuffer(PerformanceFrameRingBuffer& ringBuffer) noexcept {
    ringBuffer.nextWriteIndex = 0U;
    ringBuffer.sampleCount = 0U;
}

inline void recordPerformanceFrameSample(PerformanceFrameRingBuffer& ringBuffer,
                                         const PerformanceFrameSample& sample) noexcept {
    const double sanitizedFrameTime = std::max(sanitizeNonNegativeMilliseconds(sample.frameTimeMilliseconds),
                                               performanceOverlayMinimumFrameTimeMilliseconds);
    ringBuffer.samples[ringBuffer.nextWriteIndex] = PerformanceFrameSample{
        .frameTimeMilliseconds = sanitizedFrameTime,
        .cpuWorkMilliseconds = sanitizeNonNegativeMilliseconds(sample.cpuWorkMilliseconds),
        .gpuEncodeMilliseconds = sanitizeNonNegativeMilliseconds(sample.gpuEncodeMilliseconds),
    };
    ringBuffer.nextWriteIndex = (ringBuffer.nextWriteIndex + 1U) % performanceOverlaySampleCapacity;
    if (ringBuffer.sampleCount < performanceOverlaySampleCapacity) {
        ++ringBuffer.sampleCount;
    }
}

[[nodiscard]] inline PerformanceRollingSummary evaluatePerformanceRollingSummary(
    const PerformanceFrameRingBuffer& ringBuffer) noexcept {
    const std::size_t count = std::min(ringBuffer.sampleCount, performanceOverlaySampleCapacity);
    if (count == 0U) {
        return {};
    }

    std::array<double, performanceOverlaySampleCapacity> sortedFrameTimes{};
    double totalFrameTimeMilliseconds = 0.0;
    double totalCpuWorkMilliseconds = 0.0;
    double totalGpuEncodeMilliseconds = 0.0;
    for (std::size_t sampleIndex = 0U; sampleIndex < count; ++sampleIndex) {
        const PerformanceFrameSample& sample = ringBuffer.samples[sampleIndex];
        sortedFrameTimes[sampleIndex] = sample.frameTimeMilliseconds;
        totalFrameTimeMilliseconds += sample.frameTimeMilliseconds;
        totalCpuWorkMilliseconds += sample.cpuWorkMilliseconds;
        totalGpuEncodeMilliseconds += sample.gpuEncodeMilliseconds;
    }

    std::sort(sortedFrameTimes.begin(), sortedFrameTimes.begin() + static_cast<std::ptrdiff_t>(count));
    const auto ninetyNinthRank = static_cast<std::size_t>(std::ceil(0.99 * static_cast<double>(count)));
    const std::size_t ninetyNinthIndex = std::min(count - 1U, ninetyNinthRank > 0U ? (ninetyNinthRank - 1U) : 0U);

    const double inverseCount = 1.0 / static_cast<double>(count);
    const double averageFrameTimeMilliseconds = totalFrameTimeMilliseconds * inverseCount;
    return PerformanceRollingSummary{
        .sampleCount = static_cast<std::uint32_t>(count),
        .framesPerSecond = averageFrameTimeMilliseconds > 0.0 ? (1000.0 / averageFrameTimeMilliseconds) : 0.0,
        .averageFrameTimeMilliseconds = averageFrameTimeMilliseconds,
        .ninetyNinthPercentileFrameTimeMilliseconds = sortedFrameTimes[ninetyNinthIndex],
        .averageCpuWorkMilliseconds = totalCpuWorkMilliseconds * inverseCount,
        .averageGpuEncodeMilliseconds = totalGpuEncodeMilliseconds * inverseCount,
    };
}

} // namespace derivean::application::ui
