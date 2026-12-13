#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

// At most 2^64 distinct portions with fewer than 2^127 local mass counts each.
struct HydrostaticMassCount {
    world::UnsignedCount low{};
    std::uint64_t high{};
};

} // namespace derivean::simulation::planet
