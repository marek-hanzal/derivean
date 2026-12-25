#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <cstddef>

namespace derivean::render::world {

inline constexpr std::size_t surfaceChunkDrawWords = 2U;
inline constexpr std::size_t surfaceGapDrawWords = 3U;
inline constexpr std::size_t heightfieldVerticesPerSide = engine::surfaceExplorer::cellsPerSurfaceChunkSide + 1U;
inline constexpr std::size_t heightfieldPaddedVerticesPerSide = heightfieldVerticesPerSide + 2U;
inline constexpr std::size_t heightfieldVertexAttributeWords =
    (heightfieldVerticesPerSide * heightfieldVerticesPerSide + 3U) / 4U;
inline constexpr std::size_t heightfieldPaddedElevationWords =
    (heightfieldPaddedVerticesPerSide * heightfieldPaddedVerticesPerSide + 3U) / 4U;
// Word 0: chunk header (west, north, edge, encodedEdgeFlags).
// Word 1: chunk-center geological strike (east, south) + safe-float packed 4x6-bit rock fabric weights + (coherence,
// dip). Words 2..238: single-stage payload containing 19x19 padded elevations (1-cell ghost border for symmetric
// central-difference normals), 17x17 temperatures, and 17x17 packed albedos.
inline constexpr std::size_t heightfieldStageWords =
    heightfieldPaddedElevationWords + 2U * heightfieldVertexAttributeWords;
inline constexpr std::size_t heightfieldSurfaceChunkDrawWords = 2U + heightfieldStageWords;
// Word 0: chunk header (west, north, edge, encodedEdgeFlags).
// Words 1..91: 19x19 padded pure continuous liquid waterSurfaceElevationMeters.
// Words 92..164: 17x17 safe-float packed water attributes (PackWaterSurfaceAttributes.hpp).
// Words 165..201: 17x17 dual-vertex safe-float packed chart-space horizontal water velocity (145 pairs -> 37 vec4).
inline constexpr std::size_t waterSurfaceVelocityOffsetWords =
    1U + heightfieldPaddedElevationWords + heightfieldVertexAttributeWords;
inline constexpr std::size_t waterSurfaceVelocityPairScalars =
    (heightfieldVerticesPerSide * heightfieldVerticesPerSide + 1U) / 2U;
inline constexpr std::size_t waterSurfaceVelocityWords = (waterSurfaceVelocityPairScalars + 3U) / 4U;
inline constexpr std::size_t waterSurfaceChunkDrawWords = waterSurfaceVelocityOffsetWords + waterSurfaceVelocityWords;
static_assert(heightfieldVerticesPerSide == 17U);
static_assert(heightfieldPaddedVerticesPerSide == 19U);
static_assert(heightfieldVertexAttributeWords == 73U);
static_assert(heightfieldPaddedElevationWords == 91U);
static_assert(heightfieldStageWords == 237U);
static_assert(heightfieldSurfaceChunkDrawWords == 239U);
static_assert(waterSurfaceVelocityOffsetWords == 165U);
static_assert(waterSurfaceVelocityPairScalars == 145U);
static_assert(waterSurfaceVelocityWords == 37U);
static_assert(waterSurfaceChunkDrawWords == 202U);
// Chunks <= 32 m emit two-pass opaque seabed + pure continuous translucent water overlays;
// chunks >= 64 m render combined water in Pass 1 identically to Phase 1.
inline constexpr float maximumTranslucentWaterChunkMeters = 32.0f;

} // namespace derivean::render::world
