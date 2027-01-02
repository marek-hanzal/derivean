#pragma once

#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"

#include <cstdint>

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
};

} // namespace derivean::render::filmicPostProcess
