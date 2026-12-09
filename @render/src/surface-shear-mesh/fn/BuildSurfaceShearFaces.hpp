#pragma once

#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-voxel-mesh/schema/SurfaceVoxelFace.hpp"

#include <span>

namespace derivean::render::world {

// The occupied rows use the same boxes as the ground query. Internal cell faces are excluded.
[[nodiscard]] inline std::size_t buildSurfaceShearFaces(const engine::surfaceExplorer::SurfaceRelief& relief,
    std::span<SurfaceVoxelFace, maximumSurfaceShearFaces> faces) noexcept {
    using namespace engine::surfaceExplorer;
    if (!relief.shearPlacement) return 0;
    const auto& placement = *relief.shearPlacement;
    const auto base = surfaceVoxelColumnElevationMeters(readSurfaceVoxelColumn(relief,
        readShearFixtureCellCenterMeters(placement.initialDrivenCell)));
    const auto [carrier, driven, follower] = buildSurfaceShearBoxes(placement, base);
    std::size_t next = 0;
    const auto append = [&](const SurfaceShearBox& box, float material) {
        const auto west = static_cast<float>(box.minimumMeters.x);
        const auto east = static_cast<float>(box.maximumMeters.x);
        const auto north = static_cast<float>(box.minimumMeters.y);
        const auto south = static_cast<float>(box.maximumMeters.y);
        const auto bottom = static_cast<float>(box.lowerElevationMeters);
        const auto top = static_cast<float>(box.upperElevationMeters);
        faces[next++] = {{west, north, east, south}, {top, top, 0.0f, material}};
        faces[next++] = {{west, north, west, south}, {bottom, top, -1.0f, material}};
        faces[next++] = {{east, north, east, south}, {bottom, top, 1.0f, material}};
        faces[next++] = {{west, north, east, north}, {bottom, top, -1.0f, material}};
        faces[next++] = {{west, south, east, south}, {bottom, top, 1.0f, material}};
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
