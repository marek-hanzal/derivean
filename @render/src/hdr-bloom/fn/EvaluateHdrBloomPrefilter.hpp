#pragma once

#include "hdr-bloom/constant/HdrBloomSettings.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Exact CPU mirror of HdrBloomCommon.slang applyPhysicalBloomSoftKnee for unit verification.
[[nodiscard]] inline glm::vec3 evaluatePhysicalHdrBloomPrefilter(
    glm::vec3 exposedLinearRadiance, float thresholdRadiance = hdrBloomThresholdRadiance,
    float softKneeRadiance = hdrBloomSoftKneeRadiance) noexcept {
    const glm::vec3 clamped{
        std::isfinite(exposedLinearRadiance.r)
            ? std::clamp(exposedLinearRadiance.r, 0.0f, hdrSceneMaximumHalfFloatRadiance)
            : 0.0f,
        std::isfinite(exposedLinearRadiance.g)
            ? std::clamp(exposedLinearRadiance.g, 0.0f, hdrSceneMaximumHalfFloatRadiance)
            : 0.0f,
        std::isfinite(exposedLinearRadiance.b)
            ? std::clamp(exposedLinearRadiance.b, 0.0f, hdrSceneMaximumHalfFloatRadiance)
            : 0.0f,
    };
    const float peakChannel = std::max({clamped.r, clamped.g, clamped.b});
    if (peakChannel <= 1.0e-6f) {
        return {0.0f, 0.0f, 0.0f};
    }
    const float kneeFloor = thresholdRadiance - softKneeRadiance;
    const float softRamp = std::clamp(peakChannel - kneeFloor, 0.0f, 2.0f * softKneeRadiance);
    const float softContribution = (softRamp * softRamp) / (4.0f * softKneeRadiance);
    const float extracted = std::max(softContribution, peakChannel - thresholdRadiance);
    return clamped * (std::max(extracted, 0.0f) / peakChannel);
}

[[nodiscard]] inline float evaluateHdrBloomKarisWeight(glm::vec3 color) noexcept {
    const float luminance = 0.2126f * color.r + 0.7152f * color.g + 0.0722f * color.b;
    return 1.0f / (1.0f + 0.18f * std::max(luminance, 0.0f));
}

} // namespace derivean::render::world
