#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"

#include <utility>

namespace derivean::render::world {

PlanetSurfaceMapLayer buildSolarIrradianceLayer(std::span<const double> wattsPerSquareMeter) {
    PlanetSurfaceMapLayer layer;
    layer.values.assign(wattsPerSquareMeter.begin(), wattsPerSquareMeter.end());
    colorPlanetSurfaceMapLayer(layer, engine::camera::OrbitalDiagnosticOverlayMode::SolarIrradiance);
    return layer;
}

PlanetSurfaceMapLayer buildSolarEnergyLayer(std::span<const double> joulesPerSquareMeter, double durationSeconds) {
    PlanetSurfaceMapLayer layer;
    layer.durationSeconds = durationSeconds;
    layer.values.assign(joulesPerSquareMeter.begin(), joulesPerSquareMeter.end());
    colorPlanetSurfaceMapLayer(layer, engine::camera::OrbitalDiagnosticOverlayMode::SolarEnergy);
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
        .magmaBuoyancy = {},
        .convectiveFlux = {},
        .mantleSpeed = {},
        .meltFraction = {},
    };
    if (surfaceMap.grid) {
        constexpr double squareMetersPerSquareKilometer = 1'000'000.0;
        auto& layer = surfaceMap.cellArea;
        layer.values.reserve(surfaceMap.grid->totalCellCount);
        for (const double areaSquareMeters : surfaceMap.grid->cellAreasSquareMeters) {
            layer.values.push_back(areaSquareMeters / squareMetersPerSquareKilometer);
        }
        colorPlanetSurfaceMapLayer(layer, engine::camera::OrbitalDiagnosticOverlayMode::CellArea);
    }
    if (surfaceMap.grid && magmaOcean && magmaOcean->cells.size() == surfaceMap.grid->totalCellCount) {
        surfaceMap.upperLayerDepthMeters = magmaOcean->upperLayerDepthMeters;
        surfaceMap.magmaTemperature.values.reserve(magmaOcean->cells.size());
        surfaceMap.magmaBuoyancy.values.reserve(magmaOcean->cells.size());
        surfaceMap.convectiveFlux.values.reserve(magmaOcean->cells.size());
        surfaceMap.mantleSpeed.values.reserve(magmaOcean->cells.size());
        surfaceMap.meltFraction.values.reserve(magmaOcean->cells.size());
        for (const auto& cell : magmaOcean->cells) {
            surfaceMap.magmaTemperature.values.push_back(cell.potentialTemperatureKelvin);
            surfaceMap.magmaBuoyancy.values.push_back(cell.upperLayerBuoyancyMetersPerSecondSquared);
            surfaceMap.convectiveFlux.values.push_back(cell.peakConvectiveFluxWattsPerSquareMeter);
            surfaceMap.mantleSpeed.values.push_back(cell.peakSpeedMetersPerSecond);
            surfaceMap.meltFraction.values.push_back(cell.meltFraction);
        }
        using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
        colorPlanetSurfaceMapLayer(surfaceMap.magmaTemperature, Mode::MagmaTemperature);
        colorPlanetSurfaceMapLayer(surfaceMap.magmaBuoyancy, Mode::MagmaBuoyancy);
        colorPlanetSurfaceMapLayer(surfaceMap.convectiveFlux, Mode::ConvectiveFlux);
        colorPlanetSurfaceMapLayer(surfaceMap.mantleSpeed, Mode::MantleSpeed);
        colorPlanetSurfaceMapLayer(surfaceMap.meltFraction, Mode::MeltFraction);
    }
    return surfaceMap;
}

} // namespace derivean::render::world
