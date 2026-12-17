#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"
#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer {

// Unified authoritative surface fields extracted once from Snapshot's CrustalSurfaceState (L_surface) when present,
// or from coarse mantle columns for minimal synthetic fixtures lacking CrustalSurfaceState.
// Shared directly between PlanetarySurfaceRelief (3D surface, explorer, Jolt, fluid bed) and PlanetSurfaceMap (orbital
// globe and 2:1 flat map) so every view and physical query observes identical matter, elevation, and skin temperature.
struct AuthoritativeCrustalReliefData {
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> surfaceGrid;
    std::shared_ptr<const simulation::sphericalMultigrid::MantleToSurfaceGridMapping> mantleMapping;
    double meanSurfaceRadiusMeters = 0.0;
    double characteristicCellSpacingMeters = 0.0;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceCrustalSurfaceRevision = 0U;
    bool usesCrustalSurfaceGrid = false;
    bool hasAuthoritativeMoltenSurface = false;

    std::vector<double> cellElevationsMeters;
    std::vector<double> cellHorizonElevationsMeters;
    std::vector<double> cellSurfaceTemperaturesKelvin;
    std::vector<float> cellMobileFluidDepthMeters;
    std::vector<float> cellLiquidMassFractions;
    std::vector<float> cellSolidusTemperaturesKelvin;
    std::vector<float> cellLiquidusTemperaturesKelvin;
    std::vector<float> cellMeltPercolationThresholds;
    std::vector<std::uint8_t> cellHasNearbyMoltenFluid;
    std::vector<float> cellPlasticDamages;
    std::vector<float> cellSlopeMagnitudes;
    std::vector<glm::vec3> cellTopMatteAlbedosRgb;
    std::vector<CellStratigraphySummary> cellStratigraphy;
    std::shared_ptr<const simulation::crustalSurface::CrustalSurfaceState> crustalSurface;
    std::shared_ptr<const simulation::crustalImpacts::ImpactCraterCatalog> impactCatalog;
    std::shared_ptr<const simulation::crustalImpacts::ImpactCraterSpatialIndex> impactSpatialIndex;
};

[[nodiscard]] bool hasUsableCrustalSurfaceState(const planetRun::Snapshot& snapshot) noexcept;

[[nodiscard]] const simulation::crustalSurface::CrustalSurfaceState* findAuthoritativeCrustalSurfaceState(
    const planetRun::Snapshot& snapshot) noexcept;

[[nodiscard]] AuthoritativeCrustalReliefData buildAuthoritativeCrustalReliefData(const planetRun::Snapshot& snapshot,
                                                                                 core::WorkQueue* workQueue = nullptr);

// Acquires (building in parallel once and caching by immutable Snapshot owners & revisions) the unified
// AuthoritativeCrustalReliefData shared across PlanetSurfaceMap, PlanetarySurfaceRelief, POIs, and local flow.
[[nodiscard]] std::shared_ptr<const AuthoritativeCrustalReliefData> acquireAuthoritativeCrustalReliefData(
    const planetRun::Snapshot& snapshot, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::surfaceExplorer
