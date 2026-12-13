#pragma once

#include "surface-collision-tile/schema/SurfaceCollisionPatch.hpp"

#include <Jolt/Core/TempAllocator.h>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer {

struct SurfaceExplorer;
struct SurfaceRelief;

[[nodiscard]] SurfaceCollisionTile readSurfaceCollisionTile(const SurfaceExplorer& explorer,
                                                            const SurfaceRelief* relief, double radiusMeters,
                                                            glm::ivec2 minimumCell);
[[nodiscard]] JPH::RefConst<JPH::Shape> buildSurfaceCollisionPatch(const SurfaceCollisionPatch& patch,
                                                                   JPH::TempAllocator& allocator);

[[nodiscard]] JPH::RefConst<JPH::Shape> buildSurfaceCollisionTile(const SurfaceExplorer& explorer,
                                                                  const SurfaceRelief* relief, double radiusMeters,
                                                                  glm::ivec2 minimumCell);

} // namespace derivean::engine::surfaceExplorer
