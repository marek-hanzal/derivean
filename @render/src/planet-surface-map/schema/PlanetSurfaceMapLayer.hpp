#pragma once

#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"

#include <array>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct PlanetSurfaceMapLayer {
    std::array<double, ::derivean::simulation::postImpact::postImpactPlanetRegionCount> values{};
    std::array<glm::vec4, ::derivean::simulation::postImpact::postImpactPlanetRegionCount> colors{};
    double minimum = 0.0;
    double maximum = 0.0;
};

} // namespace derivean::render::world
