#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"

namespace derivean::simulation::gravity {
// Geometry relative to the S01 centroid. No intermediate point in planet coordinates is needed.
struct GravityBody {
    world::MaterialVolume centeredVolume;
    world::Vector3Double centroidMeters;
    double radiusMeters;
    double massKilograms;
};
} // namespace derivean::simulation::gravity
