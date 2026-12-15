#pragma once

#include <glm/vec4.hpp>
#include <string>
#include <vector>

namespace derivean::render::world {

struct PlanetSurfaceMapLayer {
    std::string label;
    std::string unit;
    double minimumValue = 0.0;
    double maximumValue = 1.0;
    // xyz = sRGB diagnostic palette color, w = raw scalar value.
    std::vector<glm::vec4> colorsAndScalars;
};

} // namespace derivean::render::world
