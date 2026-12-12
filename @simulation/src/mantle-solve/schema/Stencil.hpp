#pragma once

#include <cstddef>
#include <memory>
#include <vector>

namespace derivean::simulation::mantle {

class ColumnTeam;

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
    std::vector<std::size_t> firstChild;
    std::vector<std::size_t> children;
    std::vector<std::size_t> parentSide;

    std::vector<double> inversePivot;
    std::vector<double> lowerFactor;
    std::vector<double> upperFactor;
    std::vector<double> residual;
    std::vector<double> correction;
    std::vector<double> load;
    std::shared_ptr<ColumnTeam> team;
    std::vector<std::size_t> waveStarts;
    std::vector<std::size_t> sweepColumns;
};

} // namespace derivean::simulation::mantle
