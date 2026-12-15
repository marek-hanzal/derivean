#pragma once

#include <cstdint>

namespace derivean::render::world {

struct SurfaceChunkCacheKey {
    std::int32_t westMeters = 0;
    std::int32_t northMeters = 0;
    std::int32_t edgeMeters = 0;
    std::uint8_t encodedEdgeFlags = 0U;

    [[nodiscard]] bool operator==(const SurfaceChunkCacheKey&) const noexcept = default;
};

} // namespace derivean::render::world
