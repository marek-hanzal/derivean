#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <cstddef>

namespace derivean::render::world {

inline constexpr std::size_t surfaceChunkDrawWords = 2U;
inline constexpr std::size_t surfaceGapDrawWords = 3U;
// Word 0: chart edge (start, end), Word 1: corner elevations, Word 2: material/attributes,
// Word 3: continuous geomorph targets (startContinuousMeters, endContinuousMeters, slopeEast, slopeSouth).
inline constexpr std::size_t surfaceWallDrawWords = 4U;
inline constexpr std::size_t heightfieldVerticesPerSide = engine::surfaceExplorer::cellsPerSurfaceChunkSide + 1U;
inline constexpr std::size_t heightfieldPaddedVerticesPerSide = heightfieldVerticesPerSide + 2U;
inline constexpr std::size_t heightfieldVertexAttributeWords =
    (heightfieldVerticesPerSide * heightfieldVerticesPerSide + 3U) / 4U;
inline constexpr std::size_t heightfieldPaddedElevationWords =
    (heightfieldPaddedVerticesPerSide * heightfieldPaddedVerticesPerSide + 3U) / 4U;
// Word 0: chunk header, followed by 16x16 quantized elevations, temperatures, packed albedos,
// and 19x19 padded continuous corner elevations (1-cell ghost border for symmetric central-difference normals
// matching heightfield chunks seamlessly across all chunk edges).
inline constexpr std::size_t mixedSurfaceChunkDrawWords =
    1U +
    3U * (engine::surfaceExplorer::cellsPerSurfaceChunkSide * engine::surfaceExplorer::cellsPerSurfaceChunkSide / 4U) +
    heightfieldPaddedElevationWords;
// Word 0: chunk header (west, north, edge, encodedEdgeFlags).
// Word 1: cascade blend parameters (blendStartMeters, blendEndMeters, blendEnabledFlag, 0.0).
// Followed by primary and secondary stage payloads, each containing 19x19 padded elevations (1-cell ghost border for
// symmetric central-difference normals), 17x17 temperatures, and 17x17 packed albedos.
inline constexpr std::size_t heightfieldStageWords =
    heightfieldPaddedElevationWords + 2U * heightfieldVertexAttributeWords;
inline constexpr std::size_t heightfieldSurfaceChunkDrawWords = 2U + 2U * heightfieldStageWords;
// Word 0: chunk header (west, north, edge, encodedEdgeFlags).
// Words 1..91: 19x19 padded pure continuous liquid waterSurfaceElevationMeters.
// Words 92..164: 17x17 safe-float packed water attributes (PackWaterSurfaceAttributes.hpp).
inline constexpr std::size_t waterSurfaceChunkDrawWords =
    1U + heightfieldPaddedElevationWords + heightfieldVertexAttributeWords;
inline constexpr std::size_t waterVoxelRoofCellWords =
    engine::surfaceExplorer::cellsPerSurfaceChunkSide * engine::surfaceExplorer::cellsPerSurfaceChunkSide / 4U;
// Word 0: chunk header (west, north, edge, encodedEdgeFlags).
// Words 1..64: 16x16 quantized liquid water top elevations (m).
// Words 65..128: 16x16 safe-float packed water attributes (PackWaterSurfaceAttributes.hpp).
// Words 129..219: 19x19 padded pure continuous liquid waterSurfaceElevationMeters for distance geomorphing.
inline constexpr std::size_t waterVoxelRoofChunkDrawWords =
    1U + 2U * waterVoxelRoofCellWords + heightfieldPaddedElevationWords;
// Word 0: chart edge (start, end), Word 1: corner elevations, Word 2: (packedWaterAttributes, spacingMeters, 0,
// packedFlags), Word 3: continuous geomorph targets (startContinuousMeters, endContinuousMeters, slopeEast,
// slopeSouth).
inline constexpr std::size_t waterWallDrawWords = surfaceWallDrawWords;
static_assert(heightfieldVerticesPerSide == 17U);
static_assert(heightfieldPaddedVerticesPerSide == 19U);
static_assert(heightfieldVertexAttributeWords == 73U);
static_assert(heightfieldPaddedElevationWords == 91U);
static_assert(mixedSurfaceChunkDrawWords == 284U);
static_assert(heightfieldStageWords == 237U);
static_assert(heightfieldSurfaceChunkDrawWords == 476U);
static_assert(waterSurfaceChunkDrawWords == 165U);
static_assert(waterVoxelRoofCellWords == 64U);
static_assert(waterVoxelRoofChunkDrawWords == 220U);
static_assert(waterWallDrawWords == 4U);
// Only the finest chunk level renders discrete voxels; every coarser level renders a continuous stitched heightfield.
inline constexpr float continuousHeightfieldMinimumChunkMeters =
    static_cast<float>(2 * engine::surfaceExplorer::smallestSurfaceChunkMeters);
// Chunks <= 32 m emit two-pass opaque seabed / sea-ice keels + pure continuous translucent water overlays;
// chunks >= 64 m render combined water in Pass 1 identically to Phase 1.
inline constexpr float maximumTranslucentWaterChunkMeters = 32.0f;

} // namespace derivean::render::world
