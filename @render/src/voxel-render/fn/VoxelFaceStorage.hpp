#pragma once
#include "voxel-render/schema/VoxelTerrain.hpp"
#include <span>

namespace derivean::render {
[[nodiscard]] inline std::span<const std::byte> faceStorage(const VoxelTerrain& terrain) {
    return terrain.pageFaces.empty() ? std::as_bytes(std::span(terrain.faces))
                                     : std::as_bytes(std::span(terrain.pageFaces));
}

[[nodiscard]] inline std::size_t faceCount(const VoxelTerrain& terrain) {
    return terrain.pageFaces.empty() ? terrain.faces.size() : terrain.pageFaces.size();
}
} // namespace derivean::render
