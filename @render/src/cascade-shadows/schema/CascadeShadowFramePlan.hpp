#pragma once

#include "cascade-shadows/constant/CascadeShadowSettings.hpp"
#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"

#include <array>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// CPU-side cascade shadow plan computed once per frame before recording the 4-layer depth shadow passes.
struct CascadeShadowFramePlan {
    CascadeShadowShaderUniforms shaderUniforms{};
    bool shadowPassActive = false;
    glm::dvec3 activeLightDirectionUnit{0.0, 1.0, 0.0};
    std::array<double, cascadeShadowLayerCount> boundingSphereRadiiMeters{};
    std::array<double, cascadeShadowLayerCount> worldUnitsPerTexel{};
    std::array<glm::dvec2, cascadeShadowLayerCount> snappedLightCentersMeters{};
    std::array<double, cascadeShadowLayerCount> snappedLightDepthCentersMeters{};
};

} // namespace derivean::render::world
