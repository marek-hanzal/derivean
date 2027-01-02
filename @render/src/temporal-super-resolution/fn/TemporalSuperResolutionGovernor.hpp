// Cohesive 10-frame sliding-window TSR/DRS GPU frame-time governor with deadband, asymmetric hysteresis, and
// display refresh-rate ceiling awareness (255 lines).
#pragma once

#include "temporal-super-resolution/constant/TemporalSuperResolutionConstants.hpp"
#include "temporal-super-resolution/fn/TemporalResolutionModeMetadata.hpp"
#include "temporal-super-resolution/schema/TemporalResolutionMode.hpp"

#include <SDL3/SDL_rect.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::render::temporalSuperResolution {

enum class TemporalGovernorAdjustmentDirection : std::int8_t {
    Hold = 0,
    DecreaseScale = -1,
    IncreaseScale = 1,
};

// 10-frame sliding-window GPU frame-time governor state with deadband and asymmetric hysteresis.
struct TemporalSuperResolutionGovernorState {
    TemporalResolutionMode activeMode = TemporalResolutionMode::Native;
    double activeTargetFrameRateHertz = 0.0;
    std::uint32_t lastDisplayWidthPixels = 0U;
    std::uint32_t lastDisplayHeightPixels = 0U;
    float activeRenderScale = maximumTemporalRenderScale;
    float targetRenderScale = maximumTemporalRenderScale;
    std::array<double, temporalGovernorSlidingWindowSampleCount> sampleRingBufferMilliseconds{};
    std::uint32_t writeCursor = 0U;
    std::uint32_t validSampleCount = 0U;
    double slidingAverageGpuMilliseconds = 0.0;
    double lastFrameGpuMilliseconds = 0.0;
    std::uint32_t framesSinceLastAdjustment = 0U;
    std::uint32_t consecutiveReversalCandidateFrames = 0U;
    TemporalGovernorAdjustmentDirection lastAdjustmentDirection = TemporalGovernorAdjustmentDirection::Hold;
    bool initialized = false;
};

[[nodiscard]] constexpr bool isRetinaOrHighResolutionDisplay(std::uint32_t displayWidthPixels,
                                                             std::uint32_t displayHeightPixels) noexcept {
    return displayWidthPixels >= retinaDisplayWidthThresholdPixels ||
           displayHeightPixels >= retinaDisplayHeightThresholdPixels;
}

[[nodiscard]] constexpr double targetFrameMillisecondsForMode(TemporalResolutionMode mode) noexcept {
    switch (mode) {
    case TemporalResolutionMode::Auto60FramesPerSecond:
        return targetSixtyFramesPerSecondMilliseconds;
    case TemporalResolutionMode::Auto120FramesPerSecond:
        return targetOneHundredTwentyFramesPerSecondMilliseconds;
    case TemporalResolutionMode::Native:
    case TemporalResolutionMode::FixedScale:
        return 0.0;
    }
    return 0.0;
}

// Clamps Auto TSR frame budgets cleanly to the active display/battery pacing ceiling when provided, preventing
// the governor from dropping render scale when VSync or battery quiet pacing intentionally caps frame rate.
[[nodiscard]] inline double resolveEffectiveTargetFrameMilliseconds(TemporalResolutionMode mode,
                                                                    double activeTargetFrameRateHertz) noexcept {
    const double baseTargetMilliseconds = targetFrameMillisecondsForMode(mode);
    if (baseTargetMilliseconds <= 0.0) {
        return 0.0;
    }
    if (!std::isfinite(activeTargetFrameRateHertz) || activeTargetFrameRateHertz < 24.0) {
        return baseTargetMilliseconds;
    }
    const double modeTargetHertz = 1000.0 / baseTargetMilliseconds;
    const double effectiveTargetHertz = std::min(modeTargetHertz, activeTargetFrameRateHertz);
    return 1000.0 / std::max(effectiveTargetHertz, 24.0);
}

[[nodiscard]] constexpr float computeInitialRenderScaleForMode(TemporalResolutionMode mode, float fixedRenderScale,
                                                               std::uint32_t displayWidthPixels,
                                                               std::uint32_t displayHeightPixels) noexcept {
    const bool highResolutionDisplay = isRetinaOrHighResolutionDisplay(displayWidthPixels, displayHeightPixels);
    switch (mode) {
    case TemporalResolutionMode::Native:
        return maximumTemporalRenderScale;
    case TemporalResolutionMode::FixedScale:
        return clampTemporalRenderScale(fixedRenderScale);
    case TemporalResolutionMode::Auto60FramesPerSecond:
        return highResolutionDisplay ? retinaDefaultAutoSixtyRenderScale : maximumTemporalRenderScale;
    case TemporalResolutionMode::Auto120FramesPerSecond:
        return highResolutionDisplay ? retinaDefaultAutoOneHundredTwentyRenderScale
                                     : standardDefaultAutoOneHundredTwentyRenderScale;
    }
    return maximumTemporalRenderScale;
}

inline void resetTemporalGovernorWindow(TemporalSuperResolutionGovernorState& stateInOut) noexcept {
    stateInOut.sampleRingBufferMilliseconds.fill(0.0);
    stateInOut.writeCursor = 0U;
    stateInOut.validSampleCount = 0U;
    stateInOut.slidingAverageGpuMilliseconds = 0.0;
    stateInOut.framesSinceLastAdjustment = 0U;
    stateInOut.consecutiveReversalCandidateFrames = 0U;
    stateInOut.lastAdjustmentDirection = TemporalGovernorAdjustmentDirection::Hold;
}

inline void synchronizeTemporalGovernorConfiguration(TemporalSuperResolutionGovernorState& stateInOut,
                                                     TemporalResolutionMode mode, float fixedRenderScale,
                                                     std::uint32_t displayWidthPixels,
                                                     std::uint32_t displayHeightPixels,
                                                     double activeTargetFrameRateHertz = 0.0) noexcept {
    stateInOut.activeTargetFrameRateHertz = activeTargetFrameRateHertz;
    const bool modeChanged = !stateInOut.initialized || stateInOut.activeMode != mode;
    const bool displaySizeChanged = stateInOut.lastDisplayWidthPixels != displayWidthPixels ||
                                    stateInOut.lastDisplayHeightPixels != displayHeightPixels;
    if (modeChanged || displaySizeChanged) {
        stateInOut.activeMode = mode;
        stateInOut.lastDisplayWidthPixels = displayWidthPixels;
        stateInOut.lastDisplayHeightPixels = displayHeightPixels;
        const float initialScale =
            computeInitialRenderScaleForMode(mode, fixedRenderScale, displayWidthPixels, displayHeightPixels);
        stateInOut.activeRenderScale = initialScale;
        stateInOut.targetRenderScale = initialScale;
        resetTemporalGovernorWindow(stateInOut);
        stateInOut.initialized = true;
        return;
    }
    if (mode == TemporalResolutionMode::Native) {
        stateInOut.activeRenderScale = maximumTemporalRenderScale;
        stateInOut.targetRenderScale = maximumTemporalRenderScale;
    } else if (mode == TemporalResolutionMode::FixedScale) {
        const float clampedScale = clampTemporalRenderScale(fixedRenderScale);
        stateInOut.activeRenderScale = clampedScale;
        stateInOut.targetRenderScale = clampedScale;
    }
}

[[nodiscard]] inline float quantizeTemporalRenderScale(float rawScale) noexcept {
    const float clampedScale = clampTemporalRenderScale(rawScale);
    const float quantizedScale = std::round(clampedScale * 200.0f) * 0.005f;
    return clampTemporalRenderScale(quantizedScale);
}

inline void recordTemporalGovernorSample(TemporalSuperResolutionGovernorState& stateInOut,
                                         double observedGpuFrameMilliseconds) noexcept {
    if (!std::isfinite(observedGpuFrameMilliseconds) ||
        observedGpuFrameMilliseconds < temporalGovernorMinimumValidSampleMilliseconds ||
        observedGpuFrameMilliseconds > temporalGovernorMaximumValidSampleMilliseconds) {
        return;
    }

    stateInOut.lastFrameGpuMilliseconds = observedGpuFrameMilliseconds;
    stateInOut.sampleRingBufferMilliseconds[stateInOut.writeCursor] = observedGpuFrameMilliseconds;
    stateInOut.writeCursor = (stateInOut.writeCursor + 1U) % temporalGovernorSlidingWindowSampleCount;
    if (stateInOut.validSampleCount < temporalGovernorSlidingWindowSampleCount) {
        ++stateInOut.validSampleCount;
    }

    double sumMilliseconds = 0.0;
    for (std::uint32_t sampleIndex = 0U; sampleIndex < stateInOut.validSampleCount; ++sampleIndex) {
        sumMilliseconds += stateInOut.sampleRingBufferMilliseconds[sampleIndex];
    }
    stateInOut.slidingAverageGpuMilliseconds =
        stateInOut.validSampleCount > 0U ? (sumMilliseconds / static_cast<double>(stateInOut.validSampleCount)) : 0.0;

    const double targetMilliseconds =
        resolveEffectiveTargetFrameMilliseconds(stateInOut.activeMode, stateInOut.activeTargetFrameRateHertz);
    if (targetMilliseconds <= 0.0 || stateInOut.validSampleCount < temporalGovernorSlidingWindowSampleCount) {
        return;
    }

    ++stateInOut.framesSinceLastAdjustment;
    const double overBudgetThresholdMilliseconds = targetMilliseconds * temporalGovernorOverBudgetThresholdRatio;
    const double headroomThresholdMilliseconds = targetMilliseconds * temporalGovernorHeadroomThresholdRatio;

    if (stateInOut.slidingAverageGpuMilliseconds > overBudgetThresholdMilliseconds) {
        const bool reversingFromIncrease =
            stateInOut.lastAdjustmentDirection == TemporalGovernorAdjustmentDirection::IncreaseScale;
        if (reversingFromIncrease &&
            stateInOut.consecutiveReversalCandidateFrames < temporalGovernorDirectionReversalHoldFrames) {
            ++stateInOut.consecutiveReversalCandidateFrames;
            return;
        }
        if (stateInOut.framesSinceLastAdjustment < temporalGovernorDecreaseCooldownFrames) {
            return;
        }
        const double overloadFraction =
            (stateInOut.slidingAverageGpuMilliseconds - targetMilliseconds) / targetMilliseconds;
        const float decreaseStep = std::clamp(static_cast<float>(overloadFraction * 0.12),
                                              temporalGovernorMinimumDecreaseStep, temporalGovernorMaximumDecreaseStep);
        const float nextScale = quantizeTemporalRenderScale(stateInOut.activeRenderScale - decreaseStep);
        stateInOut.targetRenderScale = nextScale;
        if (nextScale < stateInOut.activeRenderScale) {
            stateInOut.activeRenderScale = nextScale;
            stateInOut.framesSinceLastAdjustment = 0U;
            stateInOut.consecutiveReversalCandidateFrames = 0U;
            stateInOut.lastAdjustmentDirection = TemporalGovernorAdjustmentDirection::DecreaseScale;
        }
    } else if (stateInOut.slidingAverageGpuMilliseconds < headroomThresholdMilliseconds) {
        const bool reversingFromDecrease =
            stateInOut.lastAdjustmentDirection == TemporalGovernorAdjustmentDirection::DecreaseScale;
        if (reversingFromDecrease &&
            stateInOut.consecutiveReversalCandidateFrames < temporalGovernorDirectionReversalHoldFrames) {
            ++stateInOut.consecutiveReversalCandidateFrames;
            return;
        }
        if (stateInOut.framesSinceLastAdjustment < temporalGovernorIncreaseCooldownFrames) {
            return;
        }
        const double headroomFraction =
            (headroomThresholdMilliseconds - stateInOut.slidingAverageGpuMilliseconds) / targetMilliseconds;
        const float increaseStep = std::clamp(static_cast<float>(headroomFraction * 0.08),
                                              temporalGovernorMinimumIncreaseStep, temporalGovernorMaximumIncreaseStep);
        const float nextScale = quantizeTemporalRenderScale(stateInOut.activeRenderScale + increaseStep);
        stateInOut.targetRenderScale = nextScale;
        if (nextScale > stateInOut.activeRenderScale) {
            stateInOut.activeRenderScale = nextScale;
            stateInOut.framesSinceLastAdjustment = 0U;
            stateInOut.consecutiveReversalCandidateFrames = 0U;
            stateInOut.lastAdjustmentDirection = TemporalGovernorAdjustmentDirection::IncreaseScale;
        }
    } else {
        // Inside hysteresis deadband: hold scale steady with zero oscillation.
        stateInOut.consecutiveReversalCandidateFrames = 0U;
        stateInOut.targetRenderScale = stateInOut.activeRenderScale;
    }
}

[[nodiscard]] inline SDL_Rect computeInternalViewportForScale(const SDL_Rect& displayViewport,
                                                              float renderScale) noexcept {
    const std::uint32_t displayWidth = static_cast<std::uint32_t>(std::max(displayViewport.w, 1));
    const std::uint32_t displayHeight = static_cast<std::uint32_t>(std::max(displayViewport.h, 1));
    const float clampedScale = clampTemporalRenderScale(renderScale);
    if (clampedScale >= 0.999f) {
        return SDL_Rect{displayViewport.x, displayViewport.y, static_cast<int>(displayWidth),
                        static_cast<int>(displayHeight)};
    }
    const auto computeScaledDimension = [clampedScale](std::uint32_t displayExtent) noexcept -> std::uint32_t {
        const std::uint32_t minimumExtent = std::min(displayExtent, minimumInternalRenderDimensionPixels);
        auto scaledExtent = static_cast<std::uint32_t>(
            std::lround(static_cast<double>(displayExtent) * static_cast<double>(clampedScale)));
        scaledExtent = std::clamp(scaledExtent, minimumExtent, displayExtent);
        if (scaledExtent >= 2U && scaledExtent < displayExtent) {
            scaledExtent &= ~1U;
            scaledExtent = std::clamp(scaledExtent, minimumExtent, displayExtent);
        }
        return std::max(scaledExtent, 1U);
    };
    return SDL_Rect{
        displayViewport.x,
        displayViewport.y,
        static_cast<int>(computeScaledDimension(displayWidth)),
        static_cast<int>(computeScaledDimension(displayHeight)),
    };
}

} // namespace derivean::render::temporalSuperResolution
