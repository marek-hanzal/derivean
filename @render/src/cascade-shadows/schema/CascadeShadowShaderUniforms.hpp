#pragma once

#include "cascade-shadows/constant/CascadeShadowSettings.hpp"

#include <array>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Fragment shader uniform payload for 4-cascade directional shadow sampling and screen-space occlusion lookup.
struct alignas(16) CascadeShadowShaderUniforms {
    // Eye-relative chart-space (pointMeters - eyeMeters) to standard [0, 1] orthographic light clip-space matrices.
    std::array<glm::mat4, cascadeShadowLayerCount> lightViewProjectionMatrices{};
    // Per cascade: x = splitFarMeters, y = worldUnitsPerTexel, z = depthRangeMeters, w = normalOffsetScale.
    std::array<glm::vec4, cascadeShadowLayerCount> cascadeMetrics{};
    // x = shadowActiveFlag (> 0.5), y = activeLightSelector (0 = none, 1 = sun, 2 = moon),
    // z = horizonBlendStartMeters, w = horizonBlendEndMeters.
    glm::vec4 activeAndBlendParameters{0.0f, 0.0f, cascadeShadowHorizonBlendStartMeters,
                                       cascadeShadowHorizonBlendEndMeters};
    // xyz = camera forward unit vector in chart axes, w = inverseShadowMapResolution.
    glm::vec4 cameraForwardAndInverseResolution{0.0f, 0.0f, -1.0f,
                                                1.0f / static_cast<float>(cascadeShadowMapResolution)};
    // x = inverseDoubleHalfWidth, y = inverseDoubleHalfHeight, z = screenOcclusionActiveFlag (> 0.5),
    // w = sdfGlobalIlluminationActiveFlag (> 0.5).
    glm::vec4 screenOcclusionCoordinateScaleAndActive{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(CascadeShadowShaderUniforms) == 368U);

} // namespace derivean::render::world
