#pragma once

#include "device/schema/SwapchainColorSpaceConfiguration.hpp"
#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"

#include <cstdint>
#include <optional>

namespace derivean::render::filmicPostProcess {

enum class AgxLookPreset : std::uint32_t {
    Punchy = 0U,
    Neutral = 1U,
};

// Per-frame filmic post-process controls consumed by FilmicPostProcess::applyAndResolve.
struct FilmicPostProcessParameters {
    float bloomIntensity = defaultDualKawaseBloomIntensity;
    float veilingGlareIntensity = defaultPhysicalVeilingGlareIntensity;
    float manualExposureScale = 1.0f;
    // Positive advances asymmetric exponential adaptation; <= 0 snaps immediately on auto-exposure frames.
    float frameDeltaSeconds = 0.0f;
    float minimumExposureScale = defaultAutoExposureMinimumScale;
    float maximumExposureScale = defaultAutoExposureMaximumScale;
    float targetKeyLuminance = defaultAutoExposureTargetKeyLuminance;
    float darkToLightAdaptationTimeConstantSeconds = defaultDarkToLightAdaptationTimeConstantSeconds;
    float lightToDarkAdaptationTimeConstantSeconds = defaultLightToDarkAdaptationTimeConstantSeconds;
    float lowHistogramPercentile = defaultHistogramLowPercentile;
    float highHistogramPercentile = defaultHistogramHighPercentile;
    AgxLookPreset lookPreset = AgxLookPreset::Punchy;
    bool autoExposureEnabled = false;
    bool snapExposureImmediately = false;
    bool blueNoiseDitherEnabled = true;
    // Optional explicit spatiotemporal blue-noise frame index override; unset uses FilmicPostProcess's rolling counter.
    std::optional<std::uint32_t> blueNoiseDitherFrameIndexOverride = std::nullopt;
    // Optional explicit display output mode and luminance override; unset inherits live GraphicsDevice swapchain HDR
    // state when destinationFormat matches the swapchain, or defaults strictly to StandardDynamicRange otherwise.
    std::optional<device::SwapchainColorSpaceConfiguration> displayOutputOverride = std::nullopt;
};

} // namespace derivean::render::filmicPostProcess
