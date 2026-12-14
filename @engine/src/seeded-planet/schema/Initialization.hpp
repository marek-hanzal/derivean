#pragma once
#include "hydrostatic/schema/Initialization.hpp"
#include "initial-mixing-regions/schema/Settings.hpp"
#include "initial-planet/schema/Parameters.hpp"
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::seededPlanet {
using hydrostatic::Store;

// The released sample alone enters S03. Derived columns refer to its final S01 point order.
struct Initialization {
    Store::View sample;
    std::vector<simulation::thermodynamics::ThermodynamicState> material;
    std::vector<std::size_t> layerByPoint;
    simulation::gravity::GravityMechanics mechanics;
    simulation::initialMixing::Settings settings;
    std::uint32_t version;
    simulation::initialPlanet::Parameters parameters;
    std::size_t shellCount;
    unsigned surfaceRefinements;
    double emptyMarginMeters;
    double maximumRelativeForceResidual;
};
} // namespace derivean::engine::seededPlanet
