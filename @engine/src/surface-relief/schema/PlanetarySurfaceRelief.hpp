#pragma once

#include "surface-relief/schema/SurfaceStratigraphyColumn.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>
#include <vector>

namespace derivean::engine::surfaceExplorer {

// Authoritative Voronoi-sphere surface relief, radiating skin temperature, continuous plastic damage,
// and 4-layer 6-rock optical matte diffuse stratigraphy (strictly zero FaultRegime branching).
struct PlanetarySurfaceRelief {
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> grid;
    double referenceRadiusMeters = 0.0;
    double characteristicCellSpacingMeters = 0.0;
    std::uint64_t sourceCrustalSurfaceRevision = 0U;
    std::vector<double> cellElevationsMeters;
    std::vector<double> cellHorizonElevationsMeters;
    std::vector<SurfaceVoxelColumn> cellColumns;
    std::vector<float> cellSurfaceTemperaturesKelvin;
    std::vector<float> cellPlasticDamages;
    std::vector<glm::vec3> cellMatteAlbedoRgb;
    std::vector<CellStratigraphySummary> cellStratigraphy;
    std::int32_t minimumTopLayer = 0;
    std::int32_t maximumTopLayer = 0;
    bool isUniformElevation = true;
    bool isUniformTemperature = true;
    bool isUniformAlbedo = true;
    bool hasSurfaceGaps = false;
    bool hasPlasticDamage = false;
    bool hasStratigraphy = false;
    bool usesCrustalSurfaceGrid = false;
    bool interpolateDelaunay = true;
};

} // namespace derivean::engine::surfaceExplorer
