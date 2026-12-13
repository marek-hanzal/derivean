#pragma once

#include "surface-relief/schema/SurfaceVoxelColumn.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::world {
struct Terrain;
}

namespace derivean::engine::surfaceExplorer {

// Planetary surface elevation and thermal emission columns quantized per surface cell.
struct PlanetarySurfaceRelief {
    std::shared_ptr<const ::derivean::world::WorldGrid> grid;
    std::vector<SurfaceVoxelColumn> cellColumns;
    std::vector<float> cellSurfaceTemperaturesKelvin;
    std::int32_t minimumTopLayer = 0;
    std::int32_t maximumTopLayer = 0;
    bool isUniformElevation = true;
    bool isUniformTemperature = true;
    std::shared_ptr<const ::derivean::world::Terrain> terrain{};
};

} // namespace derivean::engine::surfaceExplorer
