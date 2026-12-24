#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-relief/schema/SurfaceHydrosphereReliefFields.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "surface-relief/schema/SurfaceProcessReliefFields.hpp"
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

// Unified authoritative surface fields extracted directly from committed 2D PlanetColumns.
struct AuthoritativeCrustalReliefData {
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> surfaceGrid;
    double meanSurfaceRadiusMeters = 0.0;
    double characteristicCellSpacingMeters = 0.0;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceCrustalSurfaceRevision = 0U;
    bool usesCrustalSurfaceGrid = false;
    bool hasAuthoritativeMoltenSurface = false;
    bool hasAnyPartialMelt = false;
    bool hasSolidifiedBasaltCrust = false;
    bool hasAuthoritativeSurfaceWater = false;
    bool hasAuthoritativeSeaIce = false;

    std::vector<double> cellElevationsMeters;
    std::vector<double> cellHorizonElevationsMeters;
    std::vector<double> cellSurfaceTemperaturesKelvin;
    std::vector<float> cellMobileFluidDepthMeters;
    std::vector<float> cellLiquidMassFractions;
    std::vector<float> cellSolidusTemperaturesKelvin;
    std::vector<float> cellLiquidusTemperaturesKelvin;
    std::vector<float> cellMeltPercolationThresholds;
    std::vector<std::uint8_t> cellHasNearbyMoltenFluid;
    std::vector<float> cellSolidifiedBasaltCrustWeight;
    std::vector<float> cellPlasticDamages;
    std::vector<float> cellSlopeMagnitudes;
    std::vector<glm::vec3> cellTopMatteAlbedosRgb;
    std::vector<SurfaceOpticalProperties> cellOpticalProperties;
    std::vector<CellStratigraphySummary> cellStratigraphy;
    std::shared_ptr<const simulation::crustalImpacts::ImpactCraterCatalog> impactCatalog;
    std::shared_ptr<const simulation::crustalImpacts::ImpactCraterSpatialIndex> impactSpatialIndex;
    SurfaceHydrosphereReliefFields hydrosphere;
    SurfaceProcessReliefFields processFields{};
};

[[nodiscard]] AuthoritativeCrustalReliefData buildAuthoritativeCrustalReliefData(const planetRun::Snapshot& snapshot,
                                                                                 core::WorkQueue* workQueue = nullptr,
                                                                                 bool buildImpactSpatialIndex = true);

[[nodiscard]] std::shared_ptr<const AuthoritativeCrustalReliefData> acquireAuthoritativeCrustalReliefData(
    const planetRun::Snapshot& snapshot, core::WorkQueue* workQueue = nullptr, bool requireImpactSpatialIndex = true);

} // namespace derivean::engine::surfaceExplorer
