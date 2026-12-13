#pragma once

#include "relief-potential/schema/ReliefFactors.hpp"

#include <array>
#include <memory>
#include <vector>

namespace derivean::simulation::planet {

struct BuoyancySpectrum {
    std::shared_ptr<const ReliefFactors> factors;
    std::vector<std::array<double, 3>> coefficients;
    std::array<double, 2> constantMeters{};
};

} // namespace derivean::simulation::planet
