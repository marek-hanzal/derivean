#pragma once

#include "buoyancy-spectrum/schema/BuoyancyOperator.hpp"

#include <array>
#include <vector>

namespace derivean::simulation::planet {

struct BuoyancySpectrum {
    BuoyancyOperator transform;
    std::vector<std::array<double, 3>> coefficients;
    std::array<double, 2> constantMeters{};
};

} // namespace derivean::simulation::planet
