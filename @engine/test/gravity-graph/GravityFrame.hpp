#pragma once
#include "gravity/fn/Gravity.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "thermodynamic-graph/fn/ReadThermodynamics.hpp"

namespace derivean::engine::test {
struct GravityFrame {
    world::MatterView matter;
    simulation::gravity::GravityView field;
    simulation::gravity::GravitySample reading;
    simulation::thermal::ThermodynamicView readings;
};
} // namespace derivean::engine::test
