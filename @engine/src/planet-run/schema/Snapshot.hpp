#pragma once
#include "seeded-planet/schema/Initialization.hpp"
#include "surface-height/schema/SurfaceReference.hpp"

namespace derivean::engine::planetRun {
// Every column follows the S01 point order of this exact sample.
struct Snapshot {
    std::uint64_t runIdentity;
    seededPlanet::Store::View sample;
    std::vector<simulation::thermodynamics::ThermodynamicState> material;
    simulation::gravity::GravityMechanics mechanics;
    std::vector<std::size_t> layerByPoint;
    world::SurfaceReference reference;
};
} // namespace derivean::engine::planetRun
