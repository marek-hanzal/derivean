#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <cstddef>

namespace derivean::render::world {

inline constexpr std::size_t surfaceChunkDrawWords = 2U;
inline constexpr std::size_t surfaceGapDrawWords = 3U;
inline constexpr std::size_t surfaceWallDrawWords = 4U;
inline constexpr std::size_t mixedSurfaceChunkDrawWords =
    1U +
    3U * (engine::surfaceExplorer::cellsPerSurfaceChunkSide * engine::surfaceExplorer::cellsPerSurfaceChunkSide / 4U);

} // namespace derivean::render::world
