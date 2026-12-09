#pragma once

#include "surface-voxel-box/schema/SurfaceVoxelBox.hpp"
#include "surface-voxel-mesh/schema/SurfaceVoxelFace.hpp"

#include <span>

namespace derivean::render::world {

[[nodiscard]] inline std::size_t writeSurfaceVoxelBoxFaces(std::span<SurfaceVoxelFace> faces,
    const engine::surfaceExplorer::SurfaceVoxelBox& box, float material, bool exposedUnderside = false) noexcept {
    const auto west = static_cast<float>(box.minimumMeters.x);
    const auto east = static_cast<float>(box.maximumMeters.x);
    const auto north = static_cast<float>(box.minimumMeters.y);
    const auto south = static_cast<float>(box.maximumMeters.y);
    const auto bottom = static_cast<float>(box.lowerElevationMeters);
    const auto top = static_cast<float>(box.upperElevationMeters);
    faces[0] = {{west, north, east, south}, {top, top, 0.0f, material}};
    faces[1] = {{west, north, west, south}, {bottom, top, -1.0f, material}};
    faces[2] = {{east, north, east, south}, {bottom, top, 1.0f, material}};
    faces[3] = {{west, north, east, north}, {bottom, top, -1.0f, material}};
    faces[4] = {{west, south, east, south}, {bottom, top, 1.0f, material}};
    if (!exposedUnderside) return 5;
    faces[5] = {{west, north, east, south}, {bottom, bottom, -2.0f, material}};
    return 6;
}

} // namespace derivean::render::world
