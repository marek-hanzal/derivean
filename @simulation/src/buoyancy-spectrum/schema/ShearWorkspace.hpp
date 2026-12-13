#pragma once

#include <array>
#include <vector>

namespace derivean::simulation::planet {

struct ShearWorkspace {
    std::vector<std::array<double, 2>> previous;
    std::vector<std::array<double, 2>> current;
    // Unit-density work in square metres per square second, per deep layer.
    std::vector<std::array<double, 2>> projected;
};

} // namespace derivean::simulation::planet
