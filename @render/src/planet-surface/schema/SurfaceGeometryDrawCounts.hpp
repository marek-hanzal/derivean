#pragma once

#include <cstdint>

namespace derivean::render::world {

struct SurfaceGeometryDrawCounts {
    std::uint32_t uniformChunkCount = 0U;
    std::uint32_t transitionChunkCount = 0U;
    std::uint32_t mixedChunkCount = 0U;
    std::uint32_t heightfieldChunkCount = 0U;
    std::uint32_t regularHeightfieldChunkCount = 0U;
    std::uint32_t transitionHeightfieldChunkCount = 0U;
    std::uint32_t gapCount = 0U;
    std::uint32_t wallCount = 0U;
    std::uint32_t waterSurfaceChunkCount = 0U;
    std::uint32_t interiorWaterSurfaceChunkCount = 0U;
    std::uint32_t shorelineWaterSurfaceChunkCount = 0U;
    std::uint32_t waterVoxelRoofChunkCount = 0U;
    std::uint32_t waterWallCount = 0U;
    std::uint32_t uniformRoofOffsetWords = 0U;
    std::uint32_t transitionRoofOffsetWords = 0U;
    std::uint32_t mixedRoofOffsetWords = 0U;
    std::uint32_t heightfieldRoofOffsetWords = 0U;
    std::uint32_t regularHeightfieldOffsetWords = 0U;
    std::uint32_t transitionHeightfieldOffsetWords = 0U;
    std::uint32_t gapOffsetWords = 0U;
    std::uint32_t wallOffsetWords = 0U;
    std::uint32_t waterSurfaceOffsetWords = 0U;
    std::uint32_t interiorWaterSurfaceOffsetWords = 0U;
    std::uint32_t shorelineWaterSurfaceOffsetWords = 0U;
    std::uint32_t waterVoxelRoofOffsetWords = 0U;
    std::uint32_t waterWallOffsetWords = 0U;
    std::uint32_t totalWordCount = 0U;
    bool usesArenaIndirection = false;
};

} // namespace derivean::render::world
