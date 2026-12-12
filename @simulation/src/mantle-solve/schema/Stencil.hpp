#pragma once

#include <cstddef>
#include <vector>

namespace derivean::simulation::mantle {

// Column-major storage. Each row represents storage*x + sum(incoming*(x-neighbour)).
// The two directions of one edge occupy successive blocks of 'depths' coefficients.
struct Stencil {
    std::size_t depths = 0;
    std::vector<std::size_t> firstSide;
    std::vector<std::size_t> sides;
    std::vector<std::size_t> neighbour;
    std::vector<double> storage;
    std::vector<double> above;
    std::vector<double> below;
    std::vector<double> incoming;
    std::vector<std::size_t> parentColumn;
    std::vector<std::size_t> parentSide;

    std::vector<double> inversePivot;
    std::vector<double> lowerFactor;
    std::vector<double> upperFactor;
    std::vector<double> residual;
    std::vector<double> correction;
    std::vector<double> load;
};

} // namespace derivean::simulation::mantle
