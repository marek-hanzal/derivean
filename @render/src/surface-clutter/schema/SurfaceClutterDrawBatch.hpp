#pragma once

#include <cstdint>

namespace derivean::render::world {

// One indexed instanced draw slice covering a single (archetypeIndex, levelOfDetailIndex) bucket (<= 48 batches total).
struct SurfaceClutterDrawBatch {
    std::uint32_t archetypeIndex = 0U;
    std::uint32_t levelOfDetailIndex = 0U;
    std::uint32_t baseVertex = 0U;
    std::uint32_t firstIndex = 0U;
    std::uint32_t indexCount = 0U;
    std::uint32_t firstInstance = 0U;
    std::uint32_t instanceCount = 0U;
};

} // namespace derivean::render::world
