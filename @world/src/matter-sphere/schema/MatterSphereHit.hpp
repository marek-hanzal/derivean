#pragma once
#include <cstdint>

namespace derivean::world {
struct MatterSphereHit {
    std::uint32_t point;
    bool positiveVolume;
};
} // namespace derivean::world
