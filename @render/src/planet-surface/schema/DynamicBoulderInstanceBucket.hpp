#pragma once

#include <cstdint>

namespace derivean::render::world {

struct DynamicBoulderInstanceBucket {
    std::uint32_t firstInstance = 0U;
    std::uint32_t instanceCount = 0U;
};

} // namespace derivean::render::world
