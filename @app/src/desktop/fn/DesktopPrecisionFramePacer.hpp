#pragma once

#include "desktop/constant/DesktopFramePacingConstants.hpp"
#include "desktop/schema/DesktopFramePacingControllerState.hpp"

#include <SDL3/SDL_timer.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::application {

inline void resetFramePacingJitterRingBuffer(DesktopFramePacingJitterRingBuffer& ringBuffer) noexcept {
    ringBuffer.nextWriteIndex = 0U;
    ringBuffer.sampleCount = 0U;
    ringBuffer.ninetyFifthPercentileJitterMilliseconds = 0.0;
    ringBuffer.ninetyNinthPercentileJitterMilliseconds = 0.0;
}

inline void resetDesktopPrecisionFramePacerDeadline(DesktopPrecisionFramePacerState& pacerState) noexcept {
    pacerState.hasDeadline = false;
    pacerState.nextFrameDeadlineNanoseconds = 0ULL;
    pacerState.activeTargetIntervalNanoseconds = 0ULL;
}

inline void evaluateFramePacingJitterPercentiles(DesktopFramePacingJitterRingBuffer& ringBuffer) noexcept {
    const std::size_t count = std::min(ringBuffer.sampleCount, framePacingJitterSampleCapacity);
    if (count == 0U) {
        ringBuffer.ninetyFifthPercentileJitterMilliseconds = 0.0;
        ringBuffer.ninetyNinthPercentileJitterMilliseconds = 0.0;
        return;
    }
    std::array<double, framePacingJitterSampleCapacity> sortedDeviations{};
    for (std::size_t sampleIndex = 0U; sampleIndex < count; ++sampleIndex) {
        sortedDeviations[sampleIndex] = ringBuffer.jitterDeviationsMilliseconds[sampleIndex];
    }
    std::sort(sortedDeviations.begin(), sortedDeviations.begin() + static_cast<std::ptrdiff_t>(count));
    const auto computePercentileIndex = [count](double percentileFraction) noexcept -> std::size_t {
        const auto rank = static_cast<std::size_t>(std::ceil(percentileFraction * static_cast<double>(count)));
        return std::min(count - 1U, rank > 0U ? (rank - 1U) : 0U);
    };
    ringBuffer.ninetyFifthPercentileJitterMilliseconds = sortedDeviations[computePercentileIndex(0.95)];
    ringBuffer.ninetyNinthPercentileJitterMilliseconds = sortedDeviations[computePercentileIndex(0.99)];
}

inline void recordFramePacingJitterSample(DesktopFramePacingJitterRingBuffer& ringBuffer,
                                          double observedIntervalMilliseconds,
                                          double targetIntervalMilliseconds) noexcept {
    if (!std::isfinite(observedIntervalMilliseconds) || !std::isfinite(targetIntervalMilliseconds) ||
        observedIntervalMilliseconds <= 0.0 || targetIntervalMilliseconds <= 0.0) {
        return;
    }
    const double maximumContinuousGapMilliseconds =
        std::max(framePacingJitterMaximumIntervalMilliseconds, targetIntervalMilliseconds * 4.0);
    if (observedIntervalMilliseconds > maximumContinuousGapMilliseconds) {
        return;
    }
    const double absoluteDeviationMilliseconds = std::abs(observedIntervalMilliseconds - targetIntervalMilliseconds);
    ringBuffer.jitterDeviationsMilliseconds[ringBuffer.nextWriteIndex] = absoluteDeviationMilliseconds;
    ringBuffer.nextWriteIndex = (ringBuffer.nextWriteIndex + 1U) % framePacingJitterSampleCapacity;
    if (ringBuffer.sampleCount < framePacingJitterSampleCapacity) {
        ++ringBuffer.sampleCount;
    }
    evaluateFramePacingJitterPercentiles(ringBuffer);
}

// Records a newly presented frame timestamp and updates the rolling p95/p99 cadence jitter ring buffer.
inline void recordDesktopPresentedFrameTimestamp(DesktopPrecisionFramePacerState& pacerState,
                                                 std::uint64_t presentedNanoseconds, double targetIntervalMilliseconds,
                                                 bool accumulateJitterSample) noexcept {
    if (accumulateJitterSample && pacerState.hasLastPresentedFrame &&
        presentedNanoseconds > pacerState.lastPresentedFrameNanoseconds && targetIntervalMilliseconds > 0.0) {
        const double observedIntervalMilliseconds =
            static_cast<double>(presentedNanoseconds - pacerState.lastPresentedFrameNanoseconds) * 1.0e-6;
        recordFramePacingJitterSample(pacerState.jitterRingBuffer, observedIntervalMilliseconds,
                                      targetIntervalMilliseconds);
    }
    pacerState.lastPresentedFrameNanoseconds = presentedNanoseconds;
    pacerState.hasLastPresentedFrame = true;
}

// Outcome of one precision pacing wait step; `interruptedForMcp` signals the caller to service MCP immediately
// before resuming the wait toward the same phase-locked frame deadline.
struct PrecisionFrameWaitOutcome {
    std::uint64_t waitedNanoseconds = 0ULL;
    bool interruptedForMcp = false;
};

// Two-stage hybrid precision frame pacer (coarse OS sleep down to the guard margin, then precision sub-millisecond
// finish via SDL_DelayPrecise; docs/credits.md). Advances the phase-locked deadline without cumulative drift and
// resynchronizes cleanly after any hitch or overrun instead of bursting back-to-back catch-up frames.
template <typename NowNanosecondsFn, typename CoarseSleepNanosecondsFn, typename PreciseDelayNanosecondsFn>
[[nodiscard]] inline PrecisionFrameWaitOutcome waitUntilPrecisionFrameDeadline(
    DesktopPrecisionFramePacerState& pacerState, std::uint64_t targetIntervalNanoseconds, bool interruptibleForMcp,
    NowNanosecondsFn&& nowNanoseconds, CoarseSleepNanosecondsFn&& coarseSleepNanoseconds,
    PreciseDelayNanosecondsFn&& preciseDelayNanoseconds) {
    if (targetIntervalNanoseconds == 0ULL) {
        resetDesktopPrecisionFramePacerDeadline(pacerState);
        return {};
    }

    const std::uint64_t waitStartNanoseconds = nowNanoseconds();
    std::uint64_t currentNanoseconds = waitStartNanoseconds;
    if (!pacerState.hasDeadline || pacerState.activeTargetIntervalNanoseconds != targetIntervalNanoseconds) {
        pacerState.nextFrameDeadlineNanoseconds = currentNanoseconds + targetIntervalNanoseconds;
        pacerState.activeTargetIntervalNanoseconds = targetIntervalNanoseconds;
        pacerState.hasDeadline = true;
        return {};
    }

    while (currentNanoseconds < pacerState.nextFrameDeadlineNanoseconds) {
        const std::uint64_t remainingNanoseconds = pacerState.nextFrameDeadlineNanoseconds - currentNanoseconds;
        if (interruptibleForMcp && remainingNanoseconds > mcpInterruptiblePacerSliceNanoseconds) {
            coarseSleepNanoseconds(mcpInterruptiblePacerSliceNanoseconds);
            const std::uint64_t afterSliceNanoseconds = nowNanoseconds();
            return PrecisionFrameWaitOutcome{
                .waitedNanoseconds = afterSliceNanoseconds > waitStartNanoseconds
                                         ? (afterSliceNanoseconds - waitStartNanoseconds)
                                         : 0ULL,
                .interruptedForMcp = afterSliceNanoseconds < pacerState.nextFrameDeadlineNanoseconds,
            };
        }
        if (remainingNanoseconds > precisionPacerCoarseSleepMarginNanoseconds) {
            const std::uint64_t coarseSleepDuration =
                std::min(remainingNanoseconds - precisionPacerCoarseSleepMarginNanoseconds,
                         precisionPacerMaximumCoarseChunkNanoseconds);
            coarseSleepNanoseconds(coarseSleepDuration);
        } else {
            preciseDelayNanoseconds(remainingNanoseconds);
        }
        const std::uint64_t nextNowNanoseconds = nowNanoseconds();
        if (nextNowNanoseconds <= currentNanoseconds) {
            break;
        }
        currentNanoseconds = nextNowNanoseconds;
    }

    if (currentNanoseconds >= pacerState.nextFrameDeadlineNanoseconds + targetIntervalNanoseconds) {
        pacerState.nextFrameDeadlineNanoseconds = currentNanoseconds + targetIntervalNanoseconds;
    } else {
        pacerState.nextFrameDeadlineNanoseconds += targetIntervalNanoseconds;
    }

    return PrecisionFrameWaitOutcome{
        .waitedNanoseconds =
            currentNanoseconds > waitStartNanoseconds ? (currentNanoseconds - waitStartNanoseconds) : 0ULL,
        .interruptedForMcp = false,
    };
}

[[nodiscard]] inline PrecisionFrameWaitOutcome waitUntilDesktopPrecisionFrameDeadline(
    DesktopPrecisionFramePacerState& pacerState, std::uint64_t targetIntervalNanoseconds, bool interruptibleForMcp) {
    return waitUntilPrecisionFrameDeadline(
        pacerState, targetIntervalNanoseconds, interruptibleForMcp,
        []() noexcept {
            return SDL_GetTicksNS();
        },
        [](std::uint64_t sleepNanoseconds) noexcept {
            SDL_DelayNS(sleepNanoseconds);
        },
        [](std::uint64_t preciseNanoseconds) noexcept {
            SDL_DelayPrecise(preciseNanoseconds);
        });
}

} // namespace derivean::application
