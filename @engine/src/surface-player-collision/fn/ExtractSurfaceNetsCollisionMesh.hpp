#pragma once

#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <Jolt/Jolt.h>

#include <Jolt/Physics/Collision/Shape/Shape.h>

#include <cstddef>

namespace derivean::engine::surfaceExplorer {

struct ExtractedCollisionShapeSummary {
    JPH::ShapeRefC shape;
    std::size_t vertexCount = 0U;
    std::size_t triangleCount = 0U;
};

// Lightweight Surface Nets isosurface extractor (Gibson 1998; docs/credits.md) turning a 144 KiB GPU-evaluated
// LocalSignedDistanceCollisionField directly into a static JPH::MeshShape for Jolt CharacterVirtual traversal
// across overhangs, ceilings, arches, and crevasses with zero C++ VolumeStack mirror.
[[nodiscard]] ExtractedCollisionShapeSummary buildSurfaceNetsCollisionShape(
    const LocalSignedDistanceCollisionField& field);

} // namespace derivean::engine::surfaceExplorer
