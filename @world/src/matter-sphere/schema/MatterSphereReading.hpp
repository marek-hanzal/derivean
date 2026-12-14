#pragma once
#include "matter-sphere/schema/MatterSphereHit.hpp"
#include <cstdint>
#include <vector>

namespace derivean::world {
struct MatterSphereReading {
    std::vector<std::uint32_t> candidates;
    std::vector<MatterSphereHit> hits;
};
} // namespace derivean::world
