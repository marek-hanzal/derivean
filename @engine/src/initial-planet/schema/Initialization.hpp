#pragma once
#include "hydrostatic/schema/Initialization.hpp"
#include "initial-equilibrium/schema/LayerTotals.hpp"
#include "initial-planet/schema/Balance.hpp"
#include "initial-planet/schema/Parameters.hpp"

namespace derivean::engine::initialPlanet {
using hydrostatic::Store;

struct Initialization {
    hydrostatic::Initialization planet;
    simulation::initialPlanet::Parameters parameters;
    Balance balance;
    // The spherical prescription remains in planet.radial. The occupied totals describe the actual 3D sample.
    std::vector<simulation::initialEquilibrium::LayerTotals> occupied;
    std::size_t relaxationIterations{};
};
} // namespace derivean::engine::initialPlanet
