#pragma once

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

struct RegionalSurfaceCell {
    glm::dvec3 worldDirection;
    glm::dvec2 scoreGradientPerMeter;
    float elevationMeters;
};

} // namespace derivean::render::world
