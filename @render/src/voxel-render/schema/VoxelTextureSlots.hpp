#pragma once
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::render {
// Flight slots carry a single ordinal or a reference to connected local volume points.
struct VoxelTextureSlots {
    std::unordered_multimap<std::uint64_t, std::uint32_t> byTexture;
    std::vector<std::int32_t> owners;
    std::vector<std::uint16_t> connected;
};
} // namespace derivean::render
