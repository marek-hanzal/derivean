#pragma once

#include "fluid/service/FluidWorkerPool.hpp"
#include "fluid/type/NestedFluidCascade.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/SurfaceMeshData.hpp"

namespace derivean::engine::voxel {

// Builds the continuous spherical planet surface around SurfaceAnchor in parallel across worker threads:
// - Ring 0: authoritative 0.125 m (1/8 m) voxels with 1/16 (7.8125 mm) vertical surface layers
// - Rings 1..11: live simulated finite-volume magma swells (0.25 m to 256 m) spanning 16.384 km
// - Rings 12..16: seamless curved planetary horizon (512 m to 8,192 m) reaching 262 km.
void buildPlanetSurfaceRingsMesh(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    fluid::NestedFluidCascade& fluidCascade,
    const SurfaceAnchor& surfaceAnchor,
    fluid::FluidWorkerPool& workerPool,
    SurfaceMeshData& meshOut
);

} // namespace derivean::engine::voxel
