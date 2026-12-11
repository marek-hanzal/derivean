#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"

#include <utility>

namespace derivean::render::world {

PlanetSurfaceMap buildPlanetSurfaceMap(std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> grid,
                                       std::uint64_t visualRevision, std::uint64_t worldRunIdentifier,
                                       std::uint64_t snapshotRevision) {
    PlanetSurfaceMap surfaceMap{
        .grid = std::move(grid),
        .worldRunIdentifier = worldRunIdentifier,
        .snapshotRevision = snapshotRevision,
        .visualRevision = visualRevision,
        .cellArea = {},
    };
    if (surfaceMap.grid) {
        constexpr double squareMetersPerSquareKilometer = 1'000'000.0;
        auto& layer = surfaceMap.cellArea;
        layer.values.reserve(surfaceMap.grid->totalCellCount);
        for (const double areaSquareMeters : surfaceMap.grid->cellAreasSquareMeters) {
            layer.values.push_back(areaSquareMeters / squareMetersPerSquareKilometer);
        }
        colorSequentialPlanetSurfaceMapLayer(layer);
    }
    return surfaceMap;
}

} // namespace derivean::render::world
