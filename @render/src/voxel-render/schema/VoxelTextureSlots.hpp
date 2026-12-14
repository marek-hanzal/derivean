#pragma once
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::render {
// Only a flight atlas carries a source ordinal for each slot.
struct VoxelTextureSlots {
    std::unordered_multimap<std::uint64_t, std::uint32_t> byTexture;
    std::vector<std::uint32_t> owners;
};
} // namespace derivean::render
