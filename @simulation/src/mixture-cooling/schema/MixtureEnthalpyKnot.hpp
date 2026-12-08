#pragma once

#include "mixture-cooling/schema/SpecificEnthalpyLimits.hpp"

#include <vector>

namespace derivean::simulation::mixtureCooling {

struct MixtureEnthalpyKnot {
    double temperatureKelvin;
    std::vector<SpecificEnthalpyLimits> constituents;
};

} // namespace derivean::simulation::mixtureCooling
