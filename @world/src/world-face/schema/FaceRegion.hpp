#pragma once

#include "world-volume/schema/VolumeBounds.hpp"

#include <cstdint>

namespace derivean::world {

struct FaceRegion {
    std::uint32_t block{};
    unsigned side{};
    VolumeBounds bounds;
};

} // namespace derivean::world
