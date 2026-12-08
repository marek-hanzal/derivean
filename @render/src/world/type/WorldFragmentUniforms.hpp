#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) WorldFragmentUniforms {
    glm::vec4 shadingDirection{0.0f};               // xyz = sun direction in planet coordinates
    glm::vec4 cameraExposureAndLightingScale{0.0f}; // x = exposure, y = pressure scale, z = solar irradiance scale
    glm::vec4 orbitalDisplayFlags{0.0f};            // x = unlit, y = globe display radius
    glm::vec4 orbitalFlatParams{0.0f};              // x = flat map, y = central longitude in radians
    glm::vec4 orbitalDiagnosticParameters{0.0f};    // x = overlay mode, y = inverse log crust-age scale
};
static_assert(sizeof(WorldFragmentUniforms) == 80U);

} // namespace derivean::render::world
