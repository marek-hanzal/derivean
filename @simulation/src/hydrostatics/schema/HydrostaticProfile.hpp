#pragma once

#include "hydrostatics/schema/HydrostaticShell.hpp"

#include <vector>

namespace derivean::simulation::planet {

struct HydrostaticProfile {
    std::vector<HydrostaticShell> shells;
};

} // namespace derivean::simulation::planet
