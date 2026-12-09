#pragma once

#include <cstddef>

namespace derivean::render::world {

inline constexpr std::size_t regionalSurfacePlanesPerCell = 6U;
inline constexpr std::size_t surfaceChunkDrawWords = 2U;
inline constexpr std::size_t surfaceWallDrawWords = 4U;

} // namespace derivean::render::world
