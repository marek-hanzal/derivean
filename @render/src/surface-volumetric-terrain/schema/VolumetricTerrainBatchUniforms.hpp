#pragma once

#include <cstdint>

namespace derivean::render::world {

// Per-brick vertex pull base offset pushed to vertex uniform slot 1 (b1, space1) for indexed 16-bit brick draws.
struct alignas(16) VolumetricTerrainBatchUniforms {
    std::uint32_t baseVertexOffset = 0U;
    std::uint32_t reservedZero = 0U;
    std::uint32_t reservedOne = 0U;
    std::uint32_t reservedTwo = 0U;
};

static_assert(sizeof(VolumetricTerrainBatchUniforms) == 16U);

} // namespace derivean::render::world
