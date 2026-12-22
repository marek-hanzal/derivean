#pragma once

#include <cstdint>

namespace derivean::render::world {

// Grid-space rectangular region queued for parallel CPU heightfield/albedo/emission clipmap texel baking.
struct SurfaceClipmapGridRegionTask {
    std::uint32_t ringIndex = 0U;
    std::int64_t startGridX = 0;
    std::int64_t startGridY = 0;
    std::uint32_t widthTexels = 0U;
    std::uint32_t heightTexels = 0U;
    bool sampleActiveFlow = false;
};

} // namespace derivean::render::world
