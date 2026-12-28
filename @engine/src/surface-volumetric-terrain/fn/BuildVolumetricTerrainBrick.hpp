#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickMesh.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"

namespace derivean::engine::surfaceVolumetricTerrain {

// Builds one watertight 16x16x16 3D volumetric Dual Contouring brick mesh from a pre-hoisted horizontal column grid,
// with O(1) pure-air/pure-solid envelope culling, 12-ray baked 3D volumetric AO, and cross-LOD boundary sealing.
// Set geometryOnlyForCollision=true for Jolt collision shapes to skip per-vertex shading and volumetric AO.
[[nodiscard]] VolumetricTerrainBrickMesh buildVolumetricTerrainBrickMesh(const VolumetricTerrainColumnGrid& columnGrid,
                                                                         const VolumetricTerrainBrickKey& key,
                                                                         bool geometryOnlyForCollision = false);

// Convenience overload hoisting the horizontal column grid for the brick footprint before extracting the brick mesh.
[[nodiscard]] VolumetricTerrainBrickMesh buildVolumetricTerrainBrickMesh(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, const VolumetricTerrainBrickKey& key,
    const surfaceExplorer::SurfaceRelief* liveRelief = nullptr);

} // namespace derivean::engine::surfaceVolumetricTerrain
