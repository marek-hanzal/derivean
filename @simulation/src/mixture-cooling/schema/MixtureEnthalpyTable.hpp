#pragma once

#include "mixture-cooling/schema/MixtureEnthalpyKnot.hpp"

#include <vector>

namespace derivean::simulation::mixtureCooling {

struct MixtureEnthalpyTable {
    double referenceTemperatureKelvin;
    std::vector<double> liquidSpecificHeats;
    std::vector<MixtureEnthalpyKnot> knots;
};

} // namespace derivean::simulation::mixtureCooling
