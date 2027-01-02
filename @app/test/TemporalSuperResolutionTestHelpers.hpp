#pragma once

#include "OffscreenGpuReadbackTarget.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet-tour-verifier/fn/DownloadHighDynamicRangeTexture.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "temporal-super-resolution/fn/TemporalSuperResolutionGovernor.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

struct CapturedRgbFrame {
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;
    std::vector<std::uint8_t> rgbPixels{};
};

struct TemporalRenderMeasurement {
    bool succeeded = false;
    double gpuFrameMilliseconds = 0.0;
    double submitWaitMilliseconds = 0.0;
    CapturedRgbFrame rgbFrame{};
};

struct ExactPixelParitySummary {
    std::uint32_t maximumChannelDelta = 0U;
    std::size_t mismatchedPixelCount = 0U;
    std::size_t totalPixelCount = 0U;
};

[[nodiscard]] inline ExactPixelParitySummary compareCapturedRgbExact(const CapturedRgbFrame& firstFrame,
                                                                     const CapturedRgbFrame& secondFrame) noexcept {
    ExactPixelParitySummary summary{};
    if (firstFrame.widthPixels != secondFrame.widthPixels || firstFrame.heightPixels != secondFrame.heightPixels ||
        firstFrame.rgbPixels.empty() || firstFrame.rgbPixels.size() != secondFrame.rgbPixels.size()) {
        summary.maximumChannelDelta = 255U;
        summary.mismatchedPixelCount = 1U;
        return summary;
    }
    summary.totalPixelCount =
        static_cast<std::size_t>(firstFrame.widthPixels) * static_cast<std::size_t>(firstFrame.heightPixels);
    for (std::size_t pixelIndex = 0U; pixelIndex < summary.totalPixelCount; ++pixelIndex) {
        const std::size_t baseOffset = pixelIndex * 3U;
        std::uint32_t pixelMaximumDelta = 0U;
        for (std::size_t channel = 0U; channel < 3U; ++channel) {
            const std::uint8_t leftValue = firstFrame.rgbPixels[baseOffset + channel];
            const std::uint8_t rightValue = secondFrame.rgbPixels[baseOffset + channel];
            const std::uint32_t channelDelta = leftValue >= rightValue
                                                   ? static_cast<std::uint32_t>(leftValue - rightValue)
                                                   : static_cast<std::uint32_t>(rightValue - leftValue);
            pixelMaximumDelta = std::max(pixelMaximumDelta, channelDelta);
        }
        summary.maximumChannelDelta = std::max(summary.maximumChannelDelta, pixelMaximumDelta);
        if (pixelMaximumDelta > 0U) {
            ++summary.mismatchedPixelCount;
        }
    }
    return summary;
}

[[nodiscard]] inline TemporalRenderMeasurement renderTimedTemporalSurfaceFrame(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, OffscreenGpuReadbackTarget& offscreenTarget,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const render::world::SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief* relief,
    render::world::PlanetSurfaceDrawOptions options, std::uint32_t widthPixels, std::uint32_t heightPixels,
    bool downloadRgbSurface) {
    TemporalRenderMeasurement result{};
    if ((offscreenTarget.widthPixels() != widthPixels || offscreenTarget.heightPixels() != heightPixels ||
         offscreenTarget.colorTexture() == nullptr || offscreenTarget.depthTexture() == nullptr) &&
        !offscreenTarget.initialize(graphicsDevice, widthPixels, heightPixels, true)) {
        return result;
    }
    options.depthTargetWidthPixels = widthPixels;
    options.depthTargetHeightPixels = heightPixels;
    options.viewport = SDL_Rect{0, 0, static_cast<int>(widthPixels), static_cast<int>(heightPixels)};

    const auto started = std::chrono::steady_clock::now();
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return result;
    }
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(std::max(heightPixels, 1U));
    const bool drawn = renderer.draw(commandBuffer, offscreenTarget.colorTexture(), offscreenTarget.depthTexture(),
                                     skyTextures, explorer, radiusMeters, aspectRatio, skyLayout, relief, options);
    if (!drawn) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        renderer.finishSubmission(false);
        return result;
    }
    bool submitted = false;
    double submitWaitMilliseconds = 0.0;
    const bool completed = offscreenTarget.submitAndWait(commandBuffer, &submitWaitMilliseconds, &submitted);
    renderer.finishSubmission(submitted && completed);
    if (!completed) {
        return result;
    }
    result.submitWaitMilliseconds = submitWaitMilliseconds;
    result.gpuFrameMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    if (downloadRgbSurface) {
        const std::uint8_t* mappedPixels = offscreenTarget.downloadAndMapPixels();
        if (mappedPixels == nullptr) {
            return result;
        }
        result.rgbFrame.widthPixels = widthPixels;
        result.rgbFrame.heightPixels = heightPixels;
        result.rgbFrame.rgbPixels.resize(static_cast<std::size_t>(widthPixels) *
                                         static_cast<std::size_t>(heightPixels) * 3U);
        for (std::uint32_t row = 0U; row < heightPixels; ++row) {
            for (std::uint32_t column = 0U; column < widthPixels; ++column) {
                const auto rgb = offscreenTarget.readRgb(mappedPixels, column, row);
                const std::size_t destinationOffset =
                    (static_cast<std::size_t>(row) * static_cast<std::size_t>(widthPixels) +
                     static_cast<std::size_t>(column)) *
                    3U;
                result.rgbFrame.rgbPixels[destinationOffset + 0U] = static_cast<std::uint8_t>(rgb[0]);
                result.rgbFrame.rgbPixels[destinationOffset + 1U] = static_cast<std::uint8_t>(rgb[1]);
                result.rgbFrame.rgbPixels[destinationOffset + 2U] = static_cast<std::uint8_t>(rgb[2]);
            }
        }
        offscreenTarget.unmapPixels();
    }
    result.succeeded = true;
    return result;
}

[[nodiscard]] inline double computeMeanAbsoluteRgbDifference(const CapturedRgbFrame& firstFrame,
                                                             const CapturedRgbFrame& secondFrame) noexcept {
    if (firstFrame.widthPixels != secondFrame.widthPixels || firstFrame.heightPixels != secondFrame.heightPixels ||
        firstFrame.rgbPixels.empty() || firstFrame.rgbPixels.size() != secondFrame.rgbPixels.size()) {
        return 255.0;
    }
    double differenceSum = 0.0;
    for (std::size_t index = 0U; index < firstFrame.rgbPixels.size(); ++index) {
        differenceSum += std::abs(static_cast<double>(firstFrame.rgbPixels[index]) -
                                  static_cast<double>(secondFrame.rgbPixels[index]));
    }
    return differenceSum / static_cast<double>(firstFrame.rgbPixels.size());
}

[[nodiscard]] inline double computeMeanGradientSharpness(const CapturedRgbFrame& frame) noexcept {
    if (frame.widthPixels < 3U || frame.heightPixels < 3U || frame.rgbPixels.empty()) {
        return 0.0;
    }
    const auto luminanceAt = [&](std::uint32_t row, std::uint32_t column) noexcept -> double {
        const std::size_t offset = (static_cast<std::size_t>(row) * static_cast<std::size_t>(frame.widthPixels) +
                                    static_cast<std::size_t>(column)) *
                                   3U;
        return 0.2126 * static_cast<double>(frame.rgbPixels[offset + 0U]) +
               0.7152 * static_cast<double>(frame.rgbPixels[offset + 1U]) +
               0.0722 * static_cast<double>(frame.rgbPixels[offset + 2U]);
    };
    double gradientSum = 0.0;
    std::size_t sampleCount = 0U;
    for (std::uint32_t row = 1U; row + 1U < frame.heightPixels; ++row) {
        for (std::uint32_t column = 1U; column + 1U < frame.widthPixels; ++column) {
            const double horizontalGradient = std::abs(luminanceAt(row, column + 1U) - luminanceAt(row, column - 1U));
            const double verticalGradient = std::abs(luminanceAt(row + 1U, column) - luminanceAt(row - 1U, column));
            gradientSum += 0.5 * (horizontalGradient + verticalGradient);
            ++sampleCount;
        }
    }
    return sampleCount > 0U ? (gradientSum / static_cast<double>(sampleCount)) : 0.0;
}

[[nodiscard]] inline bool verifyTemporalGovernorUnitContracts() {
    using namespace render::temporalSuperResolution;
    const auto runProfile = [](TemporalResolutionMode mode, double overloadMilliseconds, double deadbandMilliseconds,
                               double headroomMilliseconds, const char* label) -> bool {
        TemporalSuperResolutionGovernorState governor{};
        synchronizeTemporalGovernorConfiguration(governor, mode, defaultFixedTemporalRenderScale, 2880U, 1800U);
        const float initialScale = governor.activeRenderScale;
        for (int frameIndex = 0; frameIndex < 36; ++frameIndex) {
            recordTemporalGovernorSample(governor, overloadMilliseconds);
        }
        const float overloadedScale = governor.activeRenderScale;
        const double overloadedAverage = governor.slidingAverageGpuMilliseconds;

        // Feed deadband frames after window stabilizes and verify zero oscillation.
        for (int warmupIndex = 0; warmupIndex < 12; ++warmupIndex) {
            recordTemporalGovernorSample(governor, deadbandMilliseconds);
        }
        const float deadbandStartScale = governor.activeRenderScale;
        std::uint32_t deadbandChanges = 0U;
        for (int frameIndex = 0; frameIndex < 30; ++frameIndex) {
            const float previousScale = governor.activeRenderScale;
            recordTemporalGovernorSample(governor, deadbandMilliseconds);
            if (governor.activeRenderScale != previousScale) {
                ++deadbandChanges;
            }
        }

        // Feed sustained headroom and verify smooth recovery upward without downward reversals.
        std::uint32_t recoveryReversals = 0U;
        for (int frameIndex = 0; frameIndex < 120; ++frameIndex) {
            const float previousScale = governor.activeRenderScale;
            recordTemporalGovernorSample(governor, headroomMilliseconds);
            if (governor.activeRenderScale < previousScale) {
                ++recoveryReversals;
            }
        }
        const float recoveredScale = governor.activeRenderScale;

        const bool passed = std::abs(initialScale - 0.75f) < 1.0e-4f &&
                            overloadedScale <= minimumTemporalRenderScale + 1.0e-4f &&
                            std::abs(overloadedAverage - overloadMilliseconds) < 1.0e-6 && deadbandChanges == 0U &&
                            deadbandStartScale == overloadedScale && recoveryReversals == 0U && recoveredScale >= 0.95f;
        std::printf("[tsr-test] governor(%s) init=%.2f overload=%.2f(avg=%.2fms) deadbandChanges=%u "
                    "recovered=%.2f reversals=%u -> %s\n",
                    label, initialScale, overloadedScale, overloadedAverage, deadbandChanges, recoveredScale,
                    recoveryReversals, passed ? "PASS" : "FAIL");
        return passed;
    };
    return runProfile(TemporalResolutionMode::Auto60FramesPerSecond, 22.0, 15.2, 9.0, "Auto60") &&
           runProfile(TemporalResolutionMode::Auto120FramesPerSecond, 11.5, 7.5, 4.5, "Auto120");
}

} // namespace derivean::application::test
