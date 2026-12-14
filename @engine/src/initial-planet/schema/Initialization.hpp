#pragma once
#include "hydrostatic/schema/Initialization.hpp"
#include "initial-planet/schema/Balance.hpp"
#include "initial-planet/schema/Parameters.hpp"

namespace derivean::engine::initialPlanet {
using hydrostatic::Store;

struct Initialization {
    hydrostatic::Initialization planet;
    simulation::initialPlanet::Parameters parameters;
    Balance balance;
};
} // namespace derivean::engine::initialPlanet
