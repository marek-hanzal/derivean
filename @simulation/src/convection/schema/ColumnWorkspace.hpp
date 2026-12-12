#pragma once

#include "chemistry/schema/ElementMasses.hpp"

#include <vector>

namespace derivean::simulation::convection {

struct ColumnWorkspace {
    double maximumNormalizedRatePerSecond = 0.0;
    std::vector<double> masses;
    std::vector<double> specificEnthalpies;
    std::vector<double> predictedEnthalpies;
    std::vector<chemistry::ElementMasses> massFractions;
    std::vector<double> areas;
    std::vector<double> transfers;
    std::vector<double> fractions;
};

} // namespace derivean::simulation::convection
