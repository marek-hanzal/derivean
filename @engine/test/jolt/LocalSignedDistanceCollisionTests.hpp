#pragma once

namespace derivean::engine::test {

// Verifies Phase 2 (#615) 144 KiB LocalSignedDistanceCollisionField binary16 packing, trilinear sampling,
// Surface Nets 3D overhang/arch extraction, Jolt CharacterVirtual navigation beneath a 3D rock arch, and
// watertight convex procedural rock boulder mesh generation.
[[nodiscard]] bool checkLocalSignedDistanceCollisionAndRockMeshes();

} // namespace derivean::engine::test
