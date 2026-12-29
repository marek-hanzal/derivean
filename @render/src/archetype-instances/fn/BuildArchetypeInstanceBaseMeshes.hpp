#pragma once

#include "archetype-instances/schema/ArchetypeInstanceMeshLibrary.hpp"

namespace derivean::render::archetypeInstances {

// Builds the deterministic untextured 3D procedural base mesh library for all 6 canonical micro-clutter categories
// (1U..6U): faceted angular rocks/crust blocks, smooth oblate river/shoreline cobbles, and 7-blade 3D vegetation tufts.
[[nodiscard]] ArchetypeInstanceMeshLibrary buildArchetypeInstanceMeshLibrary();

// Returns a process-wide immutable reference to the deterministic CPU base mesh library (built once on first use).
[[nodiscard]] const ArchetypeInstanceMeshLibrary& acquireSharedArchetypeInstanceMeshLibrary();

} // namespace derivean::render::archetypeInstances
