#pragma once

#include <Jolt/Jolt.h>
#include <Jolt/Physics/Collision/Shape/Shape.h>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceExplorer;
struct SurfaceRelief;

[[nodiscard]] JPH::RefConst<JPH::Shape> buildSurfaceCollisionTile(const SurfaceExplorer& explorer,
                                                                  const SurfaceRelief* relief, double radiusMeters,
                                                                  glm::ivec2 minimumCell);

} // namespace derivean::engine::surfaceExplorer
