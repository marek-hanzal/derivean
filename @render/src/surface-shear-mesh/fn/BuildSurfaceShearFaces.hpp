#pragma once

#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-voxel-box-mesh/fn/WriteSurfaceVoxelBoxFaces.hpp"

#include <span>

namespace derivean::render::world {

// The occupied rows use the same boxes as the ground query. Internal cell faces are excluded.
[[nodiscard]] inline std::size_t buildSurfaceShearFaces(const engine::surfaceExplorer::SurfaceRelief& relief,
    std::span<SurfaceVoxelFace, maximumSurfaceShearFaces> faces) noexcept {
    using namespace engine::surfaceExplorer;
    if (!relief.shearPlacement) return 0;
    const auto& placement = *relief.shearPlacement;
    const auto base = readSurfaceVoxelBaseElevationMeters(relief, placement.initialDrivenCell);
    const auto [carrier, driven, follower] = buildSurfaceShearBoxes(placement, base);
    std::size_t next = 0;
    const auto append = [&](const SurfaceVoxelBox& box, float material) {
        next += writeSurfaceVoxelBoxFaces(faces.subspan(next), box, material);
    };
    append(carrier, static_cast<float>(::derivean::simulation::postImpact::postImpactPatchColumnCount + 1));
    constexpr float solidMaterial = static_cast<float>(::derivean::simulation::postImpact::postImpactPatchCenterIndex + 1);
    if (placement.followerOffsetCells == placement.drivenOffsetCells) {
        append({follower.minimumMeters, driven.maximumMeters, driven.lowerElevationMeters, driven.upperElevationMeters}, solidMaterial);
    } else {
        append(driven, solidMaterial);
        append(follower, solidMaterial);
    }
    return next;
}

} // namespace derivean::render::world
