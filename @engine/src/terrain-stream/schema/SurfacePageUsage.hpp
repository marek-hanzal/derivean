#pragma once
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainStream {
struct SurfacePageUsage {
    std::size_t faces = 0;
    std::size_t textureBound = 0;
    std::size_t extraChannels = 0;
    std::uint32_t members = 0;

    bool operator==(const SurfacePageUsage&) const = default;
};
} // namespace derivean::engine::terrainStream
