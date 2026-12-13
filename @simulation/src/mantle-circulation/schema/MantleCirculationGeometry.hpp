#pragma once

#include "mantle-circulation/schema/CirculationEdge.hpp"
#include "mantle-circulation/schema/CirculationLayer.hpp"

#include <vector>

namespace derivean::simulation::planet {

struct MantleCirculationGeometry {
    std::uint32_t columns{};
    std::vector<CirculationLayer> layers;
    std::vector<CirculationEdge> edges;
};

} // namespace derivean::simulation::planet
