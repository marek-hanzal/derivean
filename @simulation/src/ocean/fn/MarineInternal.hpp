#pragma once

#include "ocean/fn/Marine.hpp"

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
bool trySettleGlobalOceanFast(const StandingWaterInput& input, bool calculateTides, bool publishGeometry);

} // namespace derivean::ocean
