#pragma once

#include <vector>

namespace derivean::simulation::planet {

struct PlateBalanceWorkspace {
    std::vector<double> inverseDiagonal;
    std::vector<double> forcing;
    std::vector<double> residual;
    std::vector<double> direction;
    std::vector<double> product;
};

} // namespace derivean::simulation::planet
