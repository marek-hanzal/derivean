#pragma once

#include <string>
#include <utility>
#include <vector>

namespace derivean::world {

// A recipe shared by portions in this snapshot. No quantities are stored here.
struct MaterialComposition {
    std::vector<std::pair<std::string, double>> massFractions;
};

} // namespace derivean::world
