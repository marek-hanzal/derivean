#pragma once

#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::engine::surfaceExplorer {

// Planetary surface elevation columns quantized per authoritative SCVT Voronoi cell.
struct PlanetarySurfaceRelief {
    std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> grid;
    std::vector<SurfaceVoxelColumn> cellColumns;
    std::int32_t minimumTopLayer = 0;
    std::int32_t maximumTopLayer = 0;
    bool isUniformElevation = true;
};

} // namespace derivean::engine::surfaceExplorer
