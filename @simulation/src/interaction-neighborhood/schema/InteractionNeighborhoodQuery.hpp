#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <cstdint>

namespace derivean::simulation {
struct InteractionNeighborhoodQuery {
    std::uint32_t owner;
    world::Vector3Double centerMeters;
    double searchRadiusMeters; // Finite and strictly positive.
    // The closed numerical/contact crop must fit inside the search sphere.
    world::SpaceBox supportMeters;
};
} // namespace derivean::simulation
