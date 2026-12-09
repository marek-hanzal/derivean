#pragma once

#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-voxel-mesh/schema/SurfaceVoxelFace.hpp"

#include <glm/vec3.hpp>
#include <span>

namespace derivean::render::world {

struct SurfaceHeatingPatch {
    engine::surfaceExplorer::SurfaceRelief relief;
    std::array<glm::vec3, ::derivean::simulation::postImpact::postImpactPatchColumnCount> emission;
    // A standalone scene can supply occupied faces in this patch's chart for the current draw.
    std::span<const SurfaceVoxelFace> fixtureFaces{};
    std::span<const glm::vec3> fixtureCellEmissions{};
};

} // namespace derivean::render::world
