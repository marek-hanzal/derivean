#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Byte-free contiguous slice offsets of one cached static surface chunk inside StaticSurfaceChunkCache::arena.
struct StaticSurfaceChunkSlice {
    glm::vec4 chunk{};
    std::uint32_t uniformRoofOffset = 0U;
    std::uint32_t uniformRoofWordCount = 0U;
    std::uint32_t transitionRoofOffset = 0U;
    std::uint32_t transitionRoofWordCount = 0U;
    std::uint32_t mixedRoofOffset = 0U;
    std::uint32_t mixedRoofWordCount = 0U;
    std::uint32_t gapOffset = 0U;
    std::uint32_t gapWordCount = 0U;
    std::uint32_t nearWallOffset = 0U;
    std::uint32_t nearWallWordCount = 0U;
    std::uint32_t farWallOffset = 0U;
    std::uint32_t farWallWordCount = 0U;
    std::uint32_t uniformChunkCount = 0U;
    std::uint32_t transitionChunkCount = 0U;
    std::uint32_t mixedChunkCount = 0U;
};

} // namespace derivean::render::world
