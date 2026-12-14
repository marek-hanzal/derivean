#pragma once
#include "gravity/schema/GravityMechanics.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "surface-height/schema/SurfaceReference.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"
#include <span>

namespace derivean::engine::planetView {
// Borrow material and mechanics from the same retained snapshot for the duration of a call.
struct Source {
    world::MatterView matter;
    std::span<const simulation::thermodynamics::ThermodynamicState> material;
    const simulation::gravity::GravityMechanics& mechanics;
    world::SurfaceReference reference;
};
} // namespace derivean::engine::planetView
