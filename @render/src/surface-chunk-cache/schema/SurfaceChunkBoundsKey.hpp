#pragma once

#include <cstdint>

namespace derivean::render::world {

struct SurfaceChunkBoundsKey {
    std::int32_t westMeters = 0;
    std::int32_t northMeters = 0;
    std::int32_t edgeMeters = 0;

    [[nodiscard]] bool operator==(const SurfaceChunkBoundsKey&) const noexcept = default;
};

} // namespace derivean::render::world
