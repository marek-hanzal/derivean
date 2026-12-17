#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
class RegionalCrustCascadeCache;
}

namespace derivean::engine::surfaceExplorer {

// Authoritative Voronoi-sphere surface relief, radiating skin temperature, continuous plastic damage,
// 4-layer 6-rock optical matte diffuse stratigraphy, physical impact crater catalog, and on-demand two-stage
// regional continuum cascade cache (zero FaultRegime branching).
struct PlanetarySurfaceRelief {
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> grid;
    double referenceRadiusMeters = 0.0;
    double characteristicCellSpacingMeters = 0.0;
    std::uint64_t planetSeed = 0U;
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t sourceCrustalSurfaceRevision = 0U;
    std::vector<double> cellElevationsMeters;
    std::vector<double> cellHorizonElevationsMeters;
    std::vector<SurfaceVoxelColumn> cellColumns;
    std::vector<float> cellSurfaceTemperaturesKelvin;
    std::vector<float> cellMobileFluidDepthMeters;
    std::vector<float> cellLiquidMassFractions;
    std::vector<float> cellSolidusTemperaturesKelvin;
    std::vector<float> cellLiquidusTemperaturesKelvin;
    std::vector<float> cellMeltPercolationThresholds;
    std::vector<std::uint8_t> cellHasNearbyMoltenFluid;
    std::vector<float> cellPlasticDamages;
    std::vector<float> cellSlopeMagnitudes;
    std::vector<glm::vec3> cellMatteAlbedoRgb;
    std::vector<CellStratigraphySummary> cellStratigraphy;
    std::shared_ptr<const simulation::crustalSurface::CrustalSurfaceState> crustalSurface;
    std::shared_ptr<const simulation::crustalImpacts::ImpactCraterCatalog> impactCatalog;
    std::shared_ptr<const simulation::crustalImpacts::ImpactCraterSpatialIndex> impactSpatialIndex;
    mutable std::shared_ptr<regionalCrustCascade::RegionalCrustCascadeCache> regionalCascadeCache;
    std::int32_t minimumTopLayer = 0;
    std::int32_t maximumTopLayer = 0;
    bool isUniformElevation = true;
    bool isUniformTemperature = true;
    bool isUniformAlbedo = true;
    bool hasSurfaceGaps = false;
    bool hasPlasticDamage = false;
    bool hasStratigraphy = false;
    bool hasImpactCraters = false;
    bool hasAuthoritativeMoltenSurface = false;
    bool usesCrustalSurfaceGrid = false;
    bool interpolateDelaunay = true;
};

} // namespace derivean::engine::surfaceExplorer
