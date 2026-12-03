#pragma once

#include "planet/type/Planet.hpp"

#include <cstdint>
#include <vector>

namespace derivean::ocean {

struct MarineWorkspace {
    std::vector<double> head;
    std::vector<double> nextMarine;
    std::vector<int32_t> label;
    std::vector<int32_t> basin;
};

MarineWorkspace& marineWorkspace();
bool trySettleGlobalOceanFast(planet::Planet& planet, bool calculateTides, bool publishGeometry);

} // namespace derivean::ocean
