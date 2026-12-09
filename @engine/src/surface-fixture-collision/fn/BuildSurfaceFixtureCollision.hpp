#pragma once

#include "surface-voxel-box/schema/SurfaceVoxelBox.hpp"

#include <Jolt/Jolt.h>
#include <Jolt/Physics/Collision/Shape/Shape.h>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceExplorer;
struct SurfaceRelief;

[[nodiscard]] JPH::RefConst<JPH::Shape> buildSurfaceFixtureCollision(const SurfaceExplorer& explorer,
    const SurfaceRelief& relief, double radiusMeters, glm::dvec2 originMeters);

} // namespace derivean::engine::surfaceExplorer
