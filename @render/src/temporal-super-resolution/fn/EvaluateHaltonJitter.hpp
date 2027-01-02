#pragma once

#include "temporal-super-resolution/constant/TemporalSuperResolutionConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>

namespace derivean::render::temporalSuperResolution {

struct TemporalSubpixelJitterSample {
    glm::vec2 jitterPixels{0.0f, 0.0f};
    glm::vec2 jitterViewportCoordinates{0.0f, 0.0f};
    glm::vec2 jitterNormalizedDeviceCoordinates{0.0f, 0.0f};
    std::uint32_t phaseIndex = 0U;
    std::uint32_t phaseCount = minimumTemporalJitterPhaseCount;
};

// Radical inverse in integer base for low-discrepancy Halton (2, 3) sub-pixel sampling (Halton 1960; docs/credits.md).
[[nodiscard]] constexpr float evaluateHaltonRadicalInverse(std::uint32_t oneBasedIndex,
                                                           std::uint32_t primeBase) noexcept {
    const float inverseBase = 1.0f / static_cast<float>(primeBase);
    float fraction = inverseBase;
    float radicalValue = 0.0f;
    std::uint32_t remaining = oneBasedIndex;
    while (remaining > 0U) {
        const std::uint32_t digit = remaining % primeBase;
        radicalValue += static_cast<float>(digit) * fraction;
        remaining /= primeBase;
        fraction *= inverseBase;
    }
    return radicalValue;
}

[[nodiscard]] consteval std::array<glm::vec2, maximumTemporalJitterPhaseCount>
generateHaltonSubpixelJitterPixelsTable() noexcept {
    std::array<glm::vec2, maximumTemporalJitterPhaseCount> table{};
    for (std::uint32_t phaseIndex = 0U; phaseIndex < maximumTemporalJitterPhaseCount; ++phaseIndex) {
        const std::uint32_t oneBasedSampleIndex = phaseIndex + 1U;
        table[phaseIndex] = glm::vec2{
            evaluateHaltonRadicalInverse(oneBasedSampleIndex, 2U) - 0.5f,
            evaluateHaltonRadicalInverse(oneBasedSampleIndex, 3U) - 0.5f,
        };
    }
    return table;
}

// Compile-time precomputed Halton (2, 3) sub-pixel jitter offsets in [-0.5, 0.5] stored strictly in .rodata.
inline constexpr std::array<glm::vec2, maximumTemporalJitterPhaseCount> haltonSubpixelJitterPixelsTable =
    generateHaltonSubpixelJitterPixelsTable();

static_assert([]() consteval {
    for (const glm::vec2& offset : haltonSubpixelJitterPixelsTable) {
        if (offset.x < -0.5f || offset.x > 0.5f || offset.y < -0.5f || offset.y > 0.5f) {
            return false;
        }
    }
    return haltonSubpixelJitterPixelsTable[0U].x == 0.0f;
}());

// Scales Halton cycle length inversely with renderScale^2 (8 at 100%, 14 at 75%, 16 at 60%).
[[nodiscard]] inline std::uint32_t computeTemporalJitterPhaseCount(float renderScale) noexcept {
    const float clampedScale = std::clamp(renderScale, minimumTemporalRenderScale, maximumTemporalRenderScale);
    const double scaledCount =
        static_cast<double>(minimumTemporalJitterPhaseCount) / static_cast<double>(clampedScale * clampedScale);
    const auto roundedCount = static_cast<std::uint32_t>(std::lround(scaledCount));
    return std::clamp(roundedCount, minimumTemporalJitterPhaseCount, maximumTemporalJitterPhaseCount);
}

[[nodiscard]] inline TemporalSubpixelJitterSample evaluateTemporalSubpixelJitter(
    std::uint32_t rawFrameCounter, float renderScale, std::uint32_t internalWidthPixels,
    std::uint32_t internalHeightPixels) noexcept {
    const std::uint32_t phaseCount = computeTemporalJitterPhaseCount(renderScale);
    const std::uint32_t phaseIndex = rawFrameCounter % phaseCount;
    const glm::vec2 jitterPixels = haltonSubpixelJitterPixelsTable[phaseIndex];
    const float inverseInternalWidth =
        internalWidthPixels > 0U ? (1.0f / static_cast<float>(internalWidthPixels)) : 0.0f;
    const float inverseInternalHeight =
        internalHeightPixels > 0U ? (1.0f / static_cast<float>(internalHeightPixels)) : 0.0f;
    const glm::vec2 jitterViewportCoordinates{
        jitterPixels.x * inverseInternalWidth,
        jitterPixels.y * inverseInternalHeight,
    };
    // NDC +Y points upward while pixel/viewport +Y points downward.
    const glm::vec2 jitterNormalizedDeviceCoordinates{
        2.0f * jitterViewportCoordinates.x,
        -2.0f * jitterViewportCoordinates.y,
    };
    return TemporalSubpixelJitterSample{
        .jitterPixels = jitterPixels,
        .jitterViewportCoordinates = jitterViewportCoordinates,
        .jitterNormalizedDeviceCoordinates = jitterNormalizedDeviceCoordinates,
        .phaseIndex = phaseIndex,
        .phaseCount = phaseCount,
    };
}

// Applies sub-pixel NDC translation directly to an unjittered eye-relative view-projection matrix:
// clip_jittered.xy = clip_unjittered.xy + jitterNdc.xy * clip_unjittered.w.
[[nodiscard]] inline glm::mat4 applyTemporalProjectionJitter(const glm::mat4& unjitteredViewProjection,
                                                             glm::vec2 jitterNormalizedDeviceCoordinates) noexcept {
    glm::mat4 clipTranslation(1.0f);
    clipTranslation[3][0] = jitterNormalizedDeviceCoordinates.x;
    clipTranslation[3][1] = jitterNormalizedDeviceCoordinates.y;
    return clipTranslation * unjitteredViewProjection;
}

} // namespace derivean::render::temporalSuperResolution
