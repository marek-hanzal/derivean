#pragma once

#include "device/schema/DisplayOutputMode.hpp"
#include "device/schema/FramePacingPolicy.hpp"
#include "temporal-super-resolution/constant/TemporalSuperResolutionConstants.hpp"
#include "temporal-super-resolution/schema/TemporalResolutionMode.hpp"

namespace derivean::application {

// Shared desktop display, pacing, and audio preferences owned by PlanetViewportState and mirrored into PlanetFrame.
struct PlanetPresentationPreferences {
    render::temporalSuperResolution::TemporalResolutionMode temporalResolutionMode =
        render::temporalSuperResolution::TemporalResolutionMode::Auto60FramesPerSecond;
    float temporalFixedRenderScale = render::temporalSuperResolution::defaultFixedTemporalRenderScale;
    render::device::FramePacingPolicy framePacingPolicy = render::device::FramePacingPolicy::AdaptiveDisplayRefresh;
    render::device::QuietLaptopModeSetting quietLaptopModeSetting = render::device::QuietLaptopModeSetting::Automatic;
    render::device::HighDynamicRangePreference highDynamicRangePreference =
        render::device::HighDynamicRangePreference::Automatic;
    bool audioEnabled = true;

    [[nodiscard]] bool operator==(const PlanetPresentationPreferences&) const noexcept = default;
};

} // namespace derivean::application
