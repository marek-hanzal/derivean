#pragma once

#include "surface-flow-patch/schema/PersistentSurfaceFlowPointSample.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Queries authoritative height, mobile depth, temperature, and east/south unit discharge [m^2/s]
// at unitDirection strictly from its unique canonical owning tile across hot cache, cold archive,
// and persisted cross-tile seams (completely independent of active tile or camera path).
[[nodiscard]] PersistentSurfaceFlowPointSample samplePersistentSurfaceFlowAtDirection(
    const PersistentSurfaceFlowStore& store, glm::dvec3 unitDirection, double planetRadiusMeters) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
