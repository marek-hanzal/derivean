#pragma once

#include "gpu/type/CompactPlanetCellSnapshot.hpp"
#include "gpu/type/GpuMaterialParameters.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetCellTopology.hpp"
#include "gpu/type/GpuPlanetEdgeGeometry.hpp"
#include "gpu/type/GpuPlanetGlobeVertex.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "voxel/type/SurfaceAnchor.hpp"

#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::engine::gpu {

// Builds the 128-entry GPU material parameters table ([0..63] native phase, [64..127] molten phase)
// projected directly from @simulation MaterialCatalog using the authoritative PlanetConfiguration
// temperature bounds (zero hardcoded materials or temperature caps in GPU shaders, #78).
std::vector<GpuMaterialParameters> buildGpuMaterialParametersTable(
    const simulation::planet::PlanetConfiguration& planetConfiguration
);

std::vector<GpuPlanetEdgeGeometry> buildGpuPlanetEdgeGeometry(
    const simulation::sphere::VoronoiSphereGrid& planetGrid
);

std::vector<GpuPlanetCellTopology> buildGpuPlanetCellTopology(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& initialPlanetState
);

std::vector<GpuPlanetCellState> buildGpuPlanetInitialCellStates(
    const simulation::planet::PlanetState& planetState
);

std::vector<GpuPlanetMantleLayerState> buildGpuPlanetInitialMantleLayerStates(
    const simulation::planet::PlanetState& planetState
);

// The first three vertices per grid triangle are shared by both projections.
// The trailing triangles close the two flat map edges at the poles.
std::vector<GpuPlanetGlobeVertex> buildGpuPlanetGlobeVertices(
    const simulation::sphere::VoronoiSphereGrid& planetGrid
);

// Collects an exact local spherical Delaunay triangulation patch covering Domain 3's +-16.384 km footprint
// around `surfaceAnchor` for spatially resolved surface initialization, GPU travel shifts, and replay (#107).
SurfacePlanetSpatialPatch sampleSurfacePlanetSpatialPatch(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& livePlanetState,
    const voxel::SurfaceAnchor& surfaceAnchor
) noexcept;

// Collects the local Delaunay patch while deduplicating its ~35 unique planetary vertex values into
// `outVertexSnapshots` keyed by `(planetSnapshotEpoch, cellIndex)` so shift histories stay compact (#107).
SurfacePlanetSpatialPatch sampleSurfacePlanetSpatialPatchAndCaptureVertices(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& livePlanetState,
    const voxel::SurfaceAnchor& surfaceAnchor,
    std::uint64_t planetSnapshotEpoch,
    std::unordered_map<std::uint64_t, CompactPlanetCellSnapshot>& outVertexSnapshots
);

// Reconstructs a bit-identical SurfacePlanetSpatialPatch from immutable `planetGrid` geometry and
// previously captured epoch-keyed planetary vertex snapshots during evicted-region replay (#107).
SurfacePlanetSpatialPatch reconstructSurfacePlanetSpatialPatchFromSnapshots(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    simulation::material::MaterialIdentifier primaryFluidMaterial,
    const voxel::SurfaceAnchor& surfaceAnchor,
    std::uint64_t planetSnapshotEpoch,
    const std::unordered_map<std::uint64_t, CompactPlanetCellSnapshot>& vertexSnapshots
) noexcept;

} // namespace derivean::engine::gpu
