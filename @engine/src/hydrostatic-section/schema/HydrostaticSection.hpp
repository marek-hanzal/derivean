#pragma once

#include "hydrostatics/schema/HydrostaticSample.hpp"

namespace derivean::engine {

// One radial sample for every direction on the current slice, with fixed points for comparison.
struct HydrostaticSection {
    simulation::planet::HydrostaticSample selected;
    simulation::planet::HydrostaticSample surface;
    simulation::planet::HydrostaticSample boundary;
    simulation::planet::HydrostaticSample center;
};

} // namespace derivean::engine
