#pragma once

#include <cstdint>

namespace derivean::render::world {

struct SurfaceGeometryDrawCounts {
    std::uint32_t uniformChunkCount = 0U;
    std::uint32_t transitionChunkCount = 0U;
    std::uint32_t mixedChunkCount = 0U;
    std::uint32_t heightfieldChunkCount = 0U;
    std::uint32_t gapCount = 0U;
    std::uint32_t wallCount = 0U;
    std::uint32_t waterSurfaceChunkCount = 0U;
    std::uint32_t waterVoxelRoofChunkCount = 0U;
    std::uint32_t waterWallCount = 0U;
    std::uint32_t transitionRoofOffsetWords = 0U;
    std::uint32_t mixedRoofOffsetWords = 0U;
    std::uint32_t heightfieldRoofOffsetWords = 0U;
    std::uint32_t gapOffsetWords = 0U;
    std::uint32_t wallOffsetWords = 0U;
    std::uint32_t waterSurfaceOffsetWords = 0U;
    std::uint32_t waterVoxelRoofOffsetWords = 0U;
    std::uint32_t waterWallOffsetWords = 0U;
    std::uint32_t totalWordCount = 0U;
};

} // namespace derivean::render::world
