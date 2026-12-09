#pragma once

#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::render::world {

struct RegionalSurfacePlane {
    glm::dvec2 normal;
    double offsetMeters;
    std::uint32_t neighbor;
};

} // namespace derivean::render::world
