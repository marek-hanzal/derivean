#pragma once
#include "hydrostatic/schema/MaterialResponse.hpp"
#include "hydrostatic/schema/RadialLayer.hpp"

namespace derivean::simulation::hydrostatic {
struct RadialInput {
    std::vector<world::ComponentMass> inventory;
    std::vector<RadialLayer> layers;
    MaterialLaw material;
    double initialCentralPressurePascals;
    std::size_t maximumIterations;
    double relativeTolerance;
};
} // namespace derivean::simulation::hydrostatic
