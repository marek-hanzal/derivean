#pragma once
#include "voxel-grid/constant/VoxelScale.hpp"
#include "voxel-render/schema/VoxelTerrain.hpp"
#include <algorithm>
#include <span>

namespace derivean::render {
[[nodiscard]] inline std::span<const std::byte> faceStorage(const VoxelTerrain& terrain) {
    return terrain.pageFaces.empty() ? std::as_bytes(std::span(terrain.faces))
                                     : std::as_bytes(std::span(terrain.pageFaces));
}

[[nodiscard]] inline std::size_t voxelStorageBytes(const VoxelTerrain& terrain) {
    return faceStorage(terrain).size() + terrain.materialTexels.size() * sizeof(float);
}

[[nodiscard]] inline std::size_t faceCount(const VoxelTerrain& terrain) {
    return terrain.pageFaces.empty() ? terrain.faces.size() : terrain.pageFaces.size();
}

// Only cells that actually contribute a wall can receive light. Empty parts of an 8 m page
// must not compete for shadow candidates when the same wall switches to native detail.
inline void includeReceiver(VoxelTerrain& terrain, engine::voxelGrid::VoxelIndex cell) {
    auto& [lower, upper] = terrain.receiverBounds;
    if (lower.coordinateX == upper.coordinateX) {
        lower = upper = cell;
    }
    lower.coordinateX = std::min(lower.coordinateX, cell.coordinateX);
    lower.coordinateY = std::min(lower.coordinateY, cell.coordinateY);
    lower.coordinateZ = std::min(lower.coordinateZ, cell.coordinateZ);
    upper.coordinateX = std::max(upper.coordinateX, cell.coordinateX + 1);
    upper.coordinateY = std::max(upper.coordinateY, cell.coordinateY + 1);
    upper.coordinateZ = std::max(upper.coordinateZ, cell.coordinateZ + 1);
}

// Read exactly the instance consumed by FlightPage.vert.slang or FlightVoxel.vert.slang.
// Coordinates are relative to voxelCornerMeters(terrain.origin). The low three bits are the face ordinal.
[[nodiscard]] inline VoxelFaceInstance voxelFaceAt(const VoxelTerrain& terrain, std::size_t index) {
    if (terrain.pageFaces.empty()) {
        return terrain.faces.at(index);
    }
    const auto word = terrain.pageFaces.at(index);
    const auto offset = [word](unsigned shift) {
        return static_cast<float>((word >> shift) & 63U) * static_cast<float>(engine::voxelGrid::VoxelEdgeMeters);
    };
    return {{offset(0), offset(6), offset(12)}, word >> 18U};
}

[[nodiscard]] inline bool completeVoxelStorage(const VoxelTerrain& terrain) {
    return (terrain.faces.empty() || terrain.pageFaces.empty()) && terrain.materialTextureWidth &&
           terrain.materialTextureWidth <= VoxelTextureWidth && terrain.materialTextureHeight &&
           terrain.materialTextureHeight <= VoxelTextureMaximumHeight &&
           terrain.materialTexels.size() ==
               terrain.materialTextureWidth * terrain.materialTextureHeight * ChannelsPerVoxelTexel;
}
} // namespace derivean::render
