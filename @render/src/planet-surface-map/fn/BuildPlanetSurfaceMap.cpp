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
                                       std::uint64_t snapshotRevision, std::span<const double> wattsPerSquareMeter,
                                       const simulation::magma::MagmaOcean* magmaOcean) {
    PlanetSurfaceMap surfaceMap{
        .grid = std::move(grid),
        .worldRunIdentifier = worldRunIdentifier,
        .snapshotRevision = snapshotRevision,
        .visualRevision = visualRevision,
        .cellArea = {},
        .solarIrradiance = buildSolarIrradianceLayer(wattsPerSquareMeter),
        .solarEnergy = {},
        .magmaTemperature = {},
        .meltFraction = {},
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
    if (surfaceMap.grid && magmaOcean && magmaOcean->cells.size() == surfaceMap.grid->totalCellCount) {
        surfaceMap.magmaTemperature.values.reserve(magmaOcean->cells.size());
        surfaceMap.meltFraction.values.reserve(magmaOcean->cells.size());
        for (const auto& cell : magmaOcean->cells) {
            surfaceMap.magmaTemperature.values.push_back(cell.potentialTemperatureKelvin);
            surfaceMap.meltFraction.values.push_back(cell.meltFraction);
        }
        using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
        colorSequentialPlanetSurfaceMapLayer(surfaceMap.magmaTemperature, Mode::MagmaTemperature);
        colorSequentialPlanetSurfaceMapLayer(surfaceMap.meltFraction, Mode::MeltFraction);
    }
    return surfaceMap;
}

} // namespace derivean::render::world
