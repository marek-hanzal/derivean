#pragma once

#include "silicate-thermal/schema/SilicateMeltingInterval.hpp"

namespace derivean::simulation::planet {

// Only pressure and melting limits are common to different stocks at this radius.
struct SupportSample {
    double radiusMeters{};
    double pressurePascals{};
    SilicateMeltingInterval interval{};
};

} // namespace derivean::simulation::planet
