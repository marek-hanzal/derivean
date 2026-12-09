#pragma once

#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-voxel-box-mesh/fn/WriteSurfaceVoxelBoxFaces.hpp"

namespace derivean::render::world {

[[nodiscard]] inline std::size_t buildSurfaceStripFaces(const engine::surfaceExplorer::SurfaceRelief& relief,
    std::span<SurfaceVoxelFace, maximumSurfaceStripFaces> faces) noexcept {
    using namespace engine::surfaceExplorer;
    if (!relief.stripPlacement) return 0;
    const auto& placement = *relief.stripPlacement;
    const auto [shortSupport, longSupport, strip] = buildSurfaceStripBoxes(placement,
        readSurfaceVoxelBaseElevationMeters(relief, placement.firstStripCell));
    constexpr float material = static_cast<float>(::derivean::simulation::postImpact::postImpactPatchCenterIndex + 1);
    auto written = writeSurfaceVoxelBoxFaces(faces, shortSupport, material);
    written += writeSurfaceVoxelBoxFaces(faces.subspan(written), longSupport, material);
    return written + writeSurfaceVoxelBoxFaces(faces.subspan(written), strip, material, placement.blockBaseLayer > 0);
}

} // namespace derivean::render::world
