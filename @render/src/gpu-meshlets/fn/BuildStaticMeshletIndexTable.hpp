#pragma once

#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"

#include <array>
#include <cstdint>

namespace derivean::render::gpuMeshlets {

// Builds the single shared 576-index (1,152-byte) uint16 local meshlet index buffer for an 8x8 quad surface grid
// (81 vertices, 128 counter-clockwise upward triangles) plus 32 clockwise downward perimeter skirt quads (64 outward
// triangles). Reused across ALL Band B/C terrain meshlets and ALL GPU fluid meshlets via single-command indirect draw!
[[nodiscard]] inline std::array<std::uint16_t, gpuTerrainMeshletTotalIndexCount>
buildStaticMeshletIndexTable() noexcept {
    std::array<std::uint16_t, gpuTerrainMeshletTotalIndexCount> indices{};
    std::uint32_t cursor = 0U;
    const auto appendTriangle = [&](std::uint32_t a, std::uint32_t b, std::uint32_t c) noexcept {
        indices[cursor++] = static_cast<std::uint16_t>(a);
        indices[cursor++] = static_cast<std::uint16_t>(b);
        indices[cursor++] = static_cast<std::uint16_t>(c);
    };
    const auto surfaceVertex = [](std::uint32_t eastIndex, std::uint32_t southIndex) noexcept -> std::uint32_t {
        return southIndex * gpuTerrainMeshletGridPointsPerSide + eastIndex;
    };

    // 1. 8x8 surface quads (128 upward +Y counter-clockwise triangles).
    for (std::uint32_t southIndex = 0U; southIndex < gpuTerrainMeshletQuadsPerSide; ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < gpuTerrainMeshletQuadsPerSide; ++eastIndex) {
            const std::uint32_t v00 = surfaceVertex(eastIndex, southIndex);
            const std::uint32_t v10 = surfaceVertex(eastIndex + 1U, southIndex);
            const std::uint32_t v01 = surfaceVertex(eastIndex, southIndex + 1U);
            const std::uint32_t v11 = surfaceVertex(eastIndex + 1U, southIndex + 1U);
            appendTriangle(v00, v01, v10);
            appendTriangle(v10, v01, v11);
        }
    }

    // 2. 32 clockwise perimeter skirt quads (64 outward-facing triangles).
    // Skirt vertex k in [0..31] maps clockwise:
    //   0..7:   North edge (east = k, south = 0)
    //   8..15:  East edge  (east = 8, south = k - 8)
    //   16..23: South edge (east = 8 - (k - 16), south = 8)
    //   24..31: West edge  (east = 0, south = 8 - (k - 24))
    const auto skirtTopVertex = [&](std::uint32_t skirtOffset) noexcept -> std::uint32_t {
        if (skirtOffset < gpuTerrainMeshletQuadsPerSide) {
            return surfaceVertex(skirtOffset, 0U);
        }
        if (skirtOffset < 2U * gpuTerrainMeshletQuadsPerSide) {
            return surfaceVertex(gpuTerrainMeshletQuadsPerSide, skirtOffset - gpuTerrainMeshletQuadsPerSide);
        }
        if (skirtOffset < 3U * gpuTerrainMeshletQuadsPerSide) {
            return surfaceVertex(gpuTerrainMeshletQuadsPerSide - (skirtOffset - 2U * gpuTerrainMeshletQuadsPerSide),
                                 gpuTerrainMeshletQuadsPerSide);
        }
        return surfaceVertex(0U, gpuTerrainMeshletQuadsPerSide - (skirtOffset - 3U * gpuTerrainMeshletQuadsPerSide));
    };

    for (std::uint32_t skirtIndex = 0U; skirtIndex < gpuTerrainMeshletSkirtVertexCount; ++skirtIndex) {
        const std::uint32_t nextSkirtIndex = (skirtIndex + 1U) % gpuTerrainMeshletSkirtVertexCount;
        const std::uint32_t topFirst = skirtTopVertex(skirtIndex);
        const std::uint32_t topSecond = skirtTopVertex(nextSkirtIndex);
        const std::uint32_t bottomFirst = gpuTerrainMeshletSurfaceVertexCount + skirtIndex;
        const std::uint32_t bottomSecond = gpuTerrainMeshletSurfaceVertexCount + nextSkirtIndex;
        appendTriangle(topFirst, topSecond, bottomFirst);
        appendTriangle(topSecond, bottomSecond, bottomFirst);
    }

    return indices;
}

} // namespace derivean::render::gpuMeshlets
