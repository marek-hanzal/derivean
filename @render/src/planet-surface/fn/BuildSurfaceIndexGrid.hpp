#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

inline constexpr std::uint32_t surfaceVerticesPerSide = engine::surfaceExplorer::cellsPerSurfaceChunkSide + 1U;
inline constexpr std::uint32_t surfaceGridIndicesCount =
    engine::surfaceExplorer::cellsPerSurfaceChunkSide * engine::surfaceExplorer::cellsPerSurfaceChunkSide * 6U;

[[nodiscard]] constexpr std::array<std::uint16_t, surfaceGridIndicesCount> buildSurfaceIndexGrid() noexcept {
    std::array<std::uint16_t, surfaceGridIndicesCount> indices{};
    std::size_t index = 0U;
    for (std::uint32_t row = 0U; row < engine::surfaceExplorer::cellsPerSurfaceChunkSide; ++row) {
        for (std::uint32_t column = 0U; column < engine::surfaceExplorer::cellsPerSurfaceChunkSide; ++column) {
            const auto corner = static_cast<std::uint16_t>(row * surfaceVerticesPerSide + column);
            const auto nextRow = static_cast<std::uint16_t>(corner + surfaceVerticesPerSide);
            indices[index++] = corner;
            indices[index++] = nextRow;
            indices[index++] = static_cast<std::uint16_t>(corner + 1U);
            indices[index++] = static_cast<std::uint16_t>(corner + 1U);
            indices[index++] = nextRow;
            indices[index++] = static_cast<std::uint16_t>(nextRow + 1U);
        }
    }
    return indices;
}

} // namespace derivean::render::world
