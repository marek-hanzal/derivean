#pragma once

#include <cstdint>
#include <vector>

namespace derivean::simulation::planet {

// X = I - 2 L / bound, with dimensionless L = -R² times the surface Laplacian.
// Each compressed row starts with its diagonal, followed by distinct neighbours.
struct BuoyancyOperator {
    double bound{};
    std::vector<std::uint32_t> starts;
    std::vector<std::uint32_t> indices;
    std::vector<double> weights;
};

} // namespace derivean::simulation::planet
