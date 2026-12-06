#pragma once

#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "voxel/type/LocalVoxelPatch.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/SurfaceMeshData.hpp"

namespace derivean::engine::voxel {

// Builds the continuous spherical planet surface around SurfaceAnchor:
// - Ring 0: authoritative 0.125 m (1/8 m) voxels with 1/16 (7.8125 mm) vertical surface layers
// - Rings 1..16: seamless concentric 3D cubes (0.25 m up to 8,192 m) extending 262 km to the
//   true curved planetary horizon, sampled via seam-free Delaunay barycentric interpolation.
void buildPlanetSurfaceRingsMesh(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    LocalVoxelPatch& localVoxelPatch,
    const SurfaceAnchor& surfaceAnchor,
    SurfaceMeshData& meshOut
);

} // namespace derivean::engine::voxel
