#pragma once

#include "relief-potential/schema/ReliefFactors.hpp"

#include <array>
#include <memory>
#include <vector>

namespace derivean::simulation::planet {

struct ReliefWorkspace {
    std::shared_ptr<const ReliefFactors> factors;
    std::vector<std::array<double, 2>> centered;
    std::vector<std::array<double, 2>> candidate;
    std::vector<std::array<double, 2>> potential;
};

} // namespace derivean::simulation::planet
