#pragma once

#include "buoyancy-spectrum/schema/BuoyancyOperator.hpp"

namespace derivean::simulation::planet {

// Elimination record for the grounded operator. Row and column factors share a
// sparsity pattern, but each direction retains its own numerical coefficients.
struct ReliefFactors {
    BuoyancyOperator transform;
    std::vector<std::uint32_t> pivots;
    std::vector<std::uint32_t> starts;
    std::vector<std::uint32_t> neighbors;
    std::vector<double> inverseDiagonal;
    std::vector<double> lower;
    std::vector<double> upper;
};

} // namespace derivean::simulation::planet
