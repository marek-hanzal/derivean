#pragma once
#include <cstddef>

namespace derivean::engine::terrainStream {
// One set of 4 m display tiles. A face occupies 16 bytes in the prepared renderer, before material textures.
inline constexpr std::size_t maximumSurfaceTiles = 4096;
inline constexpr std::size_t maximumSurfaceBytes = 96 * 1024 * 1024;
inline constexpr std::size_t maximumSurfaceFaces = 3 * 1024 * 1024;
} // namespace derivean::engine::terrainStream
