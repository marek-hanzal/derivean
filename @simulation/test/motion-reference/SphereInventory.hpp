#pragma once
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::simulation::test::motionReference {
struct SphereInventory {
    unsigned angularLevel;
    unsigned radialLayers;
    double pressureMultiplier;
    world::Vector3Double velocityMetersPerSecond;
};

world::MatterView initialSphere(const SphereInventory& inventory);
} // namespace derivean::simulation::test::motionReference
