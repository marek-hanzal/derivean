#pragma once

#include "surface-relief/schema/SurfaceVoxelColumn.hpp"
#include "tectonic-relief/schema/PlanetaryTectonicRelief.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <memory>
#include <vector>

namespace derivean::engine::surfaceExplorer {

// Authoritative Voronoi-sphere surface relief, temperature, and strictly matte diffuse albedo.
struct PlanetarySurfaceRelief {
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> grid;
    std::shared_ptr<const tectonicRelief::PlanetaryTectonicRelief> tectonicDetail;
    double referenceRadiusMeters = 0.0;
    std::vector<double> cellElevationsMeters;
    std::vector<SurfaceVoxelColumn> cellColumns;
    std::vector<float> cellSurfaceTemperaturesKelvin;
    std::vector<glm::vec3> cellMatteAlbedoRgb;
    std::int32_t minimumTopLayer = 0;
    std::int32_t maximumTopLayer = 0;
    bool isUniformElevation = true;
    bool isUniformTemperature = true;
    bool isUniformAlbedo = true;
    bool hasSurfaceGaps = false;
    bool interpolateDelaunay = true;
};

} // namespace derivean::engine::surfaceExplorer
