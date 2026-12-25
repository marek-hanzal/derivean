#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

inline constexpr std::uint32_t surfaceVerticesPerSide = engine::surfaceExplorer::cellsPerSurfaceChunkSide + 1U;
inline constexpr std::uint32_t surfaceGridIndicesCount =
    engine::surfaceExplorer::cellsPerSurfaceChunkSide * engine::surfaceExplorer::cellsPerSurfaceChunkSide * 6U;
inline constexpr std::uint32_t surfaceSkirtIndicesCount = 4U * engine::surfaceExplorer::cellsPerSurfaceChunkSide * 6U;
inline constexpr std::uint32_t surfaceHeightfieldWithSkirtIndicesCount =
    surfaceGridIndicesCount + surfaceSkirtIndicesCount;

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

// Appends outward-facing perimeter skirt triangles referencing skirt vertices [289..356] (4 sides x 17 corners)
// matching the SW-NE roof winding so oblique horizon or slope micro-cracks never expose background sky pixels.
[[nodiscard]] constexpr std::array<std::uint16_t, surfaceHeightfieldWithSkirtIndicesCount>
buildSurfaceIndexGridWithSkirts() noexcept {
    constexpr auto roofIndices = buildSurfaceIndexGrid();
    std::array<std::uint16_t, surfaceHeightfieldWithSkirtIndicesCount> indices{};
    std::size_t index = 0U;
    for (const std::uint16_t roofIndex : roofIndices) {
        indices[index++] = roofIndex;
    }
    constexpr std::uint32_t cellsPerSide = engine::surfaceExplorer::cellsPerSurfaceChunkSide;
    constexpr std::uint32_t roofVertexCount = surfaceVerticesPerSide * surfaceVerticesPerSide;
    const auto appendSkirtQuad = [&](std::uint16_t topFirst, std::uint16_t topSecond, std::uint16_t bottomFirst,
                                     std::uint16_t bottomSecond) noexcept {
        indices[index++] = topFirst;
        indices[index++] = bottomFirst;
        indices[index++] = topSecond;
        indices[index++] = topSecond;
        indices[index++] = bottomFirst;
        indices[index++] = bottomSecond;
    };
    for (std::uint32_t segment = 0U; segment < cellsPerSide; ++segment) {
        // Side 0: west border (x = 0, outward normal -X).
        const auto westTopFirst = static_cast<std::uint16_t>(segment * surfaceVerticesPerSide);
        const auto westTopSecond = static_cast<std::uint16_t>((segment + 1U) * surfaceVerticesPerSide);
        const auto westBottomFirst = static_cast<std::uint16_t>(roofVertexCount + segment);
        const auto westBottomSecond = static_cast<std::uint16_t>(roofVertexCount + segment + 1U);
        appendSkirtQuad(westTopFirst, westTopSecond, westBottomFirst, westBottomSecond);

        // Side 1: east border (x = cellsPerSide, outward normal +X).
        const auto eastTopFirst = static_cast<std::uint16_t>((segment + 1U) * surfaceVerticesPerSide + cellsPerSide);
        const auto eastTopSecond = static_cast<std::uint16_t>(segment * surfaceVerticesPerSide + cellsPerSide);
        const auto eastBottomFirst =
            static_cast<std::uint16_t>(roofVertexCount + surfaceVerticesPerSide + segment + 1U);
        const auto eastBottomSecond = static_cast<std::uint16_t>(roofVertexCount + surfaceVerticesPerSide + segment);
        appendSkirtQuad(eastTopFirst, eastTopSecond, eastBottomFirst, eastBottomSecond);

        // Side 2: north border (y = 0, outward normal -Z).
        const auto northTopFirst = static_cast<std::uint16_t>(segment + 1U);
        const auto northTopSecond = static_cast<std::uint16_t>(segment);
        const auto northBottomFirst =
            static_cast<std::uint16_t>(roofVertexCount + 2U * surfaceVerticesPerSide + segment + 1U);
        const auto northBottomSecond =
            static_cast<std::uint16_t>(roofVertexCount + 2U * surfaceVerticesPerSide + segment);
        appendSkirtQuad(northTopFirst, northTopSecond, northBottomFirst, northBottomSecond);

        // Side 3: south border (y = cellsPerSide, outward normal +Z).
        const auto southTopFirst = static_cast<std::uint16_t>(cellsPerSide * surfaceVerticesPerSide + segment);
        const auto southTopSecond = static_cast<std::uint16_t>(cellsPerSide * surfaceVerticesPerSide + segment + 1U);
        const auto southBottomFirst =
            static_cast<std::uint16_t>(roofVertexCount + 3U * surfaceVerticesPerSide + segment);
        const auto southBottomSecond =
            static_cast<std::uint16_t>(roofVertexCount + 3U * surfaceVerticesPerSide + segment + 1U);
        appendSkirtQuad(southTopFirst, southTopSecond, southBottomFirst, southBottomSecond);
    }
    return indices;
}

} // namespace derivean::render::world
