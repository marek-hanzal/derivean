#pragma once

#include "branchless-math/fn/CompilerAssumptions.hpp"
#include "temporal-super-resolution/constant/TemporalSuperResolutionConstants.hpp"
#include "temporal-super-resolution/schema/TemporalResolutionMode.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <string_view>

namespace derivean::render::temporalSuperResolution {

[[nodiscard]] constexpr float clampTemporalRenderScale(float requestedRenderScale) noexcept {
    if (!(requestedRenderScale >= minimumTemporalRenderScale) &&
        !(requestedRenderScale <= maximumTemporalRenderScale)) {
        return defaultFixedTemporalRenderScale;
    }
    return std::clamp(requestedRenderScale, minimumTemporalRenderScale, maximumTemporalRenderScale);
}

[[nodiscard]] constexpr std::string_view temporalResolutionModeIdentifier(TemporalResolutionMode mode) noexcept {
    switch (mode) {
    case TemporalResolutionMode::Native:
        return "native";
    case TemporalResolutionMode::FixedScale:
        return "fixed";
    case TemporalResolutionMode::Auto60FramesPerSecond:
        return "auto60";
    case TemporalResolutionMode::Auto120FramesPerSecond:
        return "auto120";
    }
    engine::branchlessMath::markUnreachable();
}

[[nodiscard]] constexpr std::string_view temporalResolutionModeLabel(TemporalResolutionMode mode) noexcept {
    switch (mode) {
    case TemporalResolutionMode::Native:
        return "Native";
    case TemporalResolutionMode::FixedScale:
        return "Fixed";
    case TemporalResolutionMode::Auto60FramesPerSecond:
        return "Auto 60";
    case TemporalResolutionMode::Auto120FramesPerSecond:
        return "Auto 120";
    }
    engine::branchlessMath::markUnreachable();
}

[[nodiscard]] constexpr std::string_view temporalResolutionModeCompactTag(TemporalResolutionMode mode) noexcept {
    switch (mode) {
    case TemporalResolutionMode::Native:
        return "Native";
    case TemporalResolutionMode::FixedScale:
        return "Fixed";
    case TemporalResolutionMode::Auto60FramesPerSecond:
        return "Auto60";
    case TemporalResolutionMode::Auto120FramesPerSecond:
        return "Auto120";
    }
    engine::branchlessMath::markUnreachable();
}

[[nodiscard]] constexpr std::optional<TemporalResolutionMode> parseTemporalResolutionMode(
    std::string_view identifier) noexcept {
    if (identifier == "native") {
        return TemporalResolutionMode::Native;
    }
    if (identifier == "fixed") {
        return TemporalResolutionMode::FixedScale;
    }
    if (identifier == "auto60") {
        return TemporalResolutionMode::Auto60FramesPerSecond;
    }
    if (identifier == "auto120") {
        return TemporalResolutionMode::Auto120FramesPerSecond;
    }
    return std::nullopt;
}

[[nodiscard]] constexpr TemporalResolutionMode nextTemporalResolutionMode(TemporalResolutionMode currentMode) noexcept {
    switch (currentMode) {
    case TemporalResolutionMode::Native:
        return TemporalResolutionMode::FixedScale;
    case TemporalResolutionMode::FixedScale:
        return TemporalResolutionMode::Auto60FramesPerSecond;
    case TemporalResolutionMode::Auto60FramesPerSecond:
        return TemporalResolutionMode::Auto120FramesPerSecond;
    case TemporalResolutionMode::Auto120FramesPerSecond:
        return TemporalResolutionMode::Native;
    }
    engine::branchlessMath::markUnreachable();
}

} // namespace derivean::render::temporalSuperResolution
