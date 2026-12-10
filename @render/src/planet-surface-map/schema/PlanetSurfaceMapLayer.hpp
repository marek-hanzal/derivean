#pragma once

#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

struct PlanetSurfaceMapLayer {
    std::vector<double> values;
    std::vector<glm::vec4> colors;
    double minimum = 0.0;
    double maximum = 0.0;
};

} // namespace derivean::render::world
