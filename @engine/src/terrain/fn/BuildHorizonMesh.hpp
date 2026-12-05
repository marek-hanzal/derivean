#pragma once

#include "planet/type/World.hpp"
#include "terrain/type/HorizonMesh.hpp"

namespace derivean::geomorphology {
struct CascadeSampleProvider;
} // namespace derivean::geomorphology

namespace derivean {

// Builds an authoritative concentric stepped-ring 3D distant terrain & ocean horizon mesh centered on
// `(centerX, centerZ)` in `anchor`'s local tangent frame (Losasso & Hoppe 2004 geometry clipmap rings).
// Every vertex elevation and material is sampled strictly from `planet::samplePlanetTerrain` with exact
// ECEF spherical curvature projection and T-junction-free 2:1 ring stitching. Thread-safe on immutable `planet`.
HorizonMeshData buildHorizonMesh(const planet::Planet& planet,
                                 const geometry::TangentAnchor& anchor,
                                 double centerX,
                                 double centerZ,
                                 const HorizonMeshConfig& config = {},
                                 const geomorphology::CascadeSampleProvider* cascade = nullptr);

} // namespace derivean
