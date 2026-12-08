#pragma once

#include "surface/visibility/type/ResidentSurfaceRenderFrame.hpp"

#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

struct WorldRenderView {
    const glm::mat4& viewProjectionMatrix;
    const glm::vec3& cameraPositionMeters;
    const glm::vec3& shadingDirectionUnit;
    const glm::uvec2& viewportSizePixels;
    ResidentSurfaceRenderFrame surfaceFrame;
    float cameraAltitudeMeters;
    float displayPixelScale;
    std::uint32_t targetHorizonTier;
    bool isOrbitalGlobe;
    bool drawLocalSurfaceDomains;
};

} // namespace derivean::render::world
