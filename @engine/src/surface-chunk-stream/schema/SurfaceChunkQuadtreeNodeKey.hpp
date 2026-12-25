#pragma once

#include <compare>
#include <cstdint>

namespace derivean::engine::surfaceExplorer {

struct SurfaceChunkQuadtreeNodeKey {
    std::int32_t westMeters = 0;
    std::int32_t northMeters = 0;
    std::int32_t edgeMeters = 0;

    [[nodiscard]] friend bool operator==(const SurfaceChunkQuadtreeNodeKey&,
                                         const SurfaceChunkQuadtreeNodeKey&) noexcept = default;
    [[nodiscard]] friend auto operator<=>(const SurfaceChunkQuadtreeNodeKey&,
                                          const SurfaceChunkQuadtreeNodeKey&) noexcept = default;
};

} // namespace derivean::engine::surfaceExplorer
