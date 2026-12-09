#pragma once

#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-voxel-box-mesh/fn/WriteSurfaceVoxelBoxFaces.hpp"

namespace derivean::render::world {

[[nodiscard]] inline std::size_t buildSurfaceDropFaces(const engine::surfaceExplorer::SurfaceRelief& relief,
    std::span<SurfaceVoxelFace, maximumSurfaceDropFaces> faces) noexcept {
    using namespace engine::surfaceExplorer;
    if (!relief.dropPlacement) return 0;
    const auto& placement = *relief.dropPlacement;
    const auto [anchor, block] = buildSurfaceDropBoxes(placement, readSurfaceVoxelBaseElevationMeters(relief, placement.fallingCell));
    constexpr float material = static_cast<float>(::derivean::simulation::postImpact::postImpactPatchCenterIndex + 1);
    const auto anchorFaces = writeSurfaceVoxelBoxFaces(faces, anchor, material);
    return anchorFaces + writeSurfaceVoxelBoxFaces(faces.subspan(anchorFaces), block, material, placement.blockBaseLayer > 0);
}

} // namespace derivean::render::world
