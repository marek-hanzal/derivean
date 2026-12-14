#pragma once
#include "gravity-interaction/schema/GravityInteraction.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"

namespace derivean::simulation::gravity {
struct RepeatedPair {
    world::MaterialVolume firstShape;
    world::MaterialVolume secondShape;
    world::Vector3Double separationMeters;
    double firstRadiusMeters{};
    double secondRadiusMeters{};
    GravityInteraction unitInteraction;
};
} // namespace derivean::simulation::gravity
