#pragma once

#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/ImpactCraterSpatialIndex.hpp"
#include "surface-relief/schema/SurfaceHydrosphereReliefFields.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "surface-relief/schema/SurfaceProcessReliefFields.hpp"
#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>
#include <vector>

namespace derivean::engine::surfaceExplorer {

// Authoritative Voronoi-sphere surface relief derived directly from 2D specialized PlanetColumns.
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
    SurfaceHydrosphereReliefFields hydrosphere;
    SurfaceProcessReliefFields processFields{};
    std::vector<float> cellMobileFluidDepthMeters;
    std::vector<float> cellLiquidMassFractions;
    std::vector<float> cellSolidusTemperaturesKelvin;
    std::vector<float> cellLiquidusTemperaturesKelvin;
    std::vector<float> cellMeltPercolationThresholds;
    std::vector<std::uint8_t> cellHasNearbyMoltenFluid;
    std::vector<float> cellSolidifiedBasaltCrustWeight;
    std::vector<float> cellPlasticDamages;
    std::vector<float> cellSlopeMagnitudes;
    std::vector<glm::vec3> cellMatteAlbedoRgb;
    std::vector<SurfaceOpticalProperties> cellOpticalProperties;
    std::vector<CellStratigraphySummary> cellStratigraphy;
    std::shared_ptr<const simulation::crustalImpacts::ImpactCraterCatalog> impactCatalog;
    std::shared_ptr<const simulation::crustalImpacts::ImpactCraterSpatialIndex> impactSpatialIndex;
    std::int32_t minimumTopLayer = 0;
    std::int32_t maximumTopLayer = 0;
    bool isUniformElevation = true;
    bool isUniformTemperature = true;
    bool isUniformAlbedo = true;
    bool isUniformOpticalProperties = true;
    bool hasSurfaceGaps = false;
    bool hasPlasticDamage = false;
    bool hasStratigraphy = false;
    bool hasImpactCraters = false;
    bool hasAuthoritativeMoltenSurface = false;
    bool hasSolidifiedBasaltCrust = false;
    bool hasAuthoritativeSurfaceWater = false;
    bool hasAuthoritativeSeaIce = false;
    bool usesCrustalSurfaceGrid = false;
    bool interpolateDelaunay = true;
};

} // namespace derivean::engine::surfaceExplorer
