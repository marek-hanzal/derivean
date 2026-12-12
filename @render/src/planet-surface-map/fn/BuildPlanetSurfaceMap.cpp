#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"

#include <utility>

namespace derivean::render::world {

PlanetSurfaceMapLayer buildSolarIrradianceLayer(std::span<const double> wattsPerSquareMeter) {
    PlanetSurfaceMapLayer layer;
    layer.values.assign(wattsPerSquareMeter.begin(), wattsPerSquareMeter.end());
    colorSequentialPlanetSurfaceMapLayer(layer, engine::camera::OrbitalDiagnosticOverlayMode::SolarIrradiance);
    return layer;
}

PlanetSurfaceMapLayer buildSolarEnergyLayer(std::span<const double> joulesPerSquareMeter, double durationSeconds) {
    PlanetSurfaceMapLayer layer;
    layer.durationSeconds = durationSeconds;
    layer.values.assign(joulesPerSquareMeter.begin(), joulesPerSquareMeter.end());
    colorSequentialPlanetSurfaceMapLayer(layer, engine::camera::OrbitalDiagnosticOverlayMode::SolarEnergy);
    return layer;
}

PlanetSurfaceMap buildPlanetSurfaceMap(std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> grid,
                                       std::uint64_t visualRevision, std::uint64_t worldRunIdentifier,
                                       std::uint64_t snapshotRevision, std::span<const double> wattsPerSquareMeter) {
    PlanetSurfaceMap surfaceMap{
        .grid = std::move(grid),
        .worldRunIdentifier = worldRunIdentifier,
        .snapshotRevision = snapshotRevision,
        .visualRevision = visualRevision,
        .cellArea = {},
        .solarIrradiance = buildSolarIrradianceLayer(wattsPerSquareMeter),
        .solarEnergy = {},
    };
    if (surfaceMap.grid) {
        constexpr double squareMetersPerSquareKilometer = 1'000'000.0;
        auto& layer = surfaceMap.cellArea;
        layer.values.reserve(surfaceMap.grid->totalCellCount);
        for (const double areaSquareMeters : surfaceMap.grid->cellAreasSquareMeters) {
            layer.values.push_back(areaSquareMeters / squareMetersPerSquareKilometer);
        }
        colorSequentialPlanetSurfaceMapLayer(layer, engine::camera::OrbitalDiagnosticOverlayMode::CellArea);
    }
    return surfaceMap;
}

} // namespace derivean::render::world
