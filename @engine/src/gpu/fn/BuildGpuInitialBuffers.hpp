#pragma once

#include "gpu/type/CompactPlanetCellSnapshot.hpp"
#include "gpu/type/GpuMaterialParameters.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetCellTopology.hpp"
#include "gpu/type/GpuPlanetEdgeGeometry.hpp"
#include "gpu/type/GpuPlanetGlobeVertex.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "gpu/type/SurfacePlanetSpatialPatch.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "threading/service/NativeThreadPool.hpp"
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

// Builds immutable static orbital SCVT Voronoi triangle-fan vertices uploaded once to GPU VRAM.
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

// Initializes all 4 two-way coupled 512 x 512 GPU surface domains (1,048,576 cells from 0.125 m to 32.8 km)
// in parallel on CPU P-cores from the live planetary state at elapsedSimulationSeconds with exact discrete
// zero-mean sub-grid anomalies so opening or closing a local region preserves global mass and enthalpy budgets.
std::vector<GpuSurfaceCellState> buildGpuInitialSurfaceDomains(
    const simulation::sphere::VoronoiSphereGrid& planetGrid,
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    const simulation::planet::PlanetState& livePlanetState,
    const voxel::SurfaceAnchor& surfaceAnchor,
    double elapsedSimulationSeconds,
    threading::NativeThreadPool& performanceThreadPool
);

// Deterministic reconstruction overload from an exact recorded creation anchor specific enthalpy and material,
// enabling bit-identical recovery of LRU-evicted regions and conserving latent heat across phase boundaries (#78).
void buildGpuInitialSurfaceDomainsFromAnchorConditionsInto(
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    double anchorSpecificEnthalpyEquivalentKelvin,
    simulation::material::MaterialIdentifier primaryFluidMaterial,
    const voxel::SurfaceAnchor& surfaceAnchor,
    double elapsedSimulationSeconds,
    threading::NativeThreadPool& performanceThreadPool,
    std::vector<GpuSurfaceCellState>& outDomainStates,
    double anchorThermalColumnDepthMeters = 0.0,
    const SurfacePlanetSpatialPatch* spatialPatch = nullptr
);

std::vector<GpuSurfaceCellState> buildGpuInitialSurfaceDomainsFromAnchorConditions(
    const simulation::planet::PlanetConfiguration& planetConfiguration,
    double anchorSpecificEnthalpyEquivalentKelvin,
    simulation::material::MaterialIdentifier primaryFluidMaterial,
    const voxel::SurfaceAnchor& surfaceAnchor,
    double elapsedSimulationSeconds,
    threading::NativeThreadPool& performanceThreadPool,
    double anchorThermalColumnDepthMeters = 0.0,
    const SurfacePlanetSpatialPatch* spatialPatch = nullptr
);

} // namespace derivean::engine::gpu
