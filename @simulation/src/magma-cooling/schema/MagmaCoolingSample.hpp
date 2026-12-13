#pragma once

#include "silicate-thermal/schema/SilicateMeltingInterval.hpp"

namespace derivean::simulation::planet {

struct MagmaCoolingSample {
    double seconds{};
    double joulesPerKilogram{};
    SilicateMeltingInterval interval{};
};

} // namespace derivean::simulation::planet
