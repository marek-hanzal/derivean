#pragma once

#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "voxel/type/SurfaceAnchor.hpp"
#include "voxel/type/SurfaceMeshData.hpp"

namespace derivean::engine::globe {

inline constexpr float orbitalGlobeRenderRadius = 10.0f;

// Converts the authoritative SCVT VoronoiSphereGrid and PlanetState into a 3D orbital globe mesh
// of hexagonal and pentagonal Voronoi cells carrying real temperature, elevation, and flow speed.
void buildPlanetGlobeMesh(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& planetState,
    const voxel::SurfaceAnchor& landedAnchor,
    voxel::SurfaceMeshData& meshOut
);

} // namespace derivean::engine::globe
