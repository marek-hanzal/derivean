#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"
#include "world-volume/fn/Volume.hpp"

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

namespace {

[[nodiscard]] PlanetSurfaceMapLayer buildCellVolumeLayer(const PlanetSurfaceMap& map, double depthMeters) {
    PlanetSurfaceMapLayer layer;
    layer.values = map.inventory
                       ? ::derivean::world::sampleVolumeSlice(*map.grid, depthMeters, map.inventory->partition)
                       : ::derivean::world::sampleVolumeSlice(*map.grid, depthMeters);
    colorPlanetSurfaceMapLayer(layer, engine::camera::OrbitalDiagnosticOverlayMode::CellVolume);
    return layer;
}

} // namespace

bool setVolumeDepth(PlanetSurfaceMap& map, double depthMeters) {
    if (!map.grid || map.grid->totalCellCount == 0U) {
        return false;
    }
    if (depthMeters == map.volumeDepthMeters && map.cellVolume.values.size() == map.grid->totalCellCount) {
        return true;
    }
    auto layer = buildCellVolumeLayer(map, depthMeters);
    if (layer.values.size() != map.grid->totalCellCount) {
        return false;
    }
    map.cellVolume = std::move(layer);
    map.volumeDepthMeters = depthMeters;
    if (map.visualRevision != 0U) {
        ++map.visualRevision;
    }
    return true;
}

PlanetSurfaceMap buildPlanetSurfaceMap(std::shared_ptr<const ::derivean::world::WorldGrid> grid,
                                       std::uint64_t visualRevision, std::uint64_t worldRunIdentifier,
                                       std::uint64_t snapshotRevision, std::span<const double> wattsPerSquareMeter,
                                       std::shared_ptr<const ::derivean::world::MaterialInventory> inventory) {
    PlanetSurfaceMap surfaceMap{
        .grid = std::move(grid),
        .worldRunIdentifier = worldRunIdentifier,
        .snapshotRevision = snapshotRevision,
        .visualRevision = visualRevision,
        .cellArea = {},
        .cellVolume = {},
        .inventory = std::move(inventory),
        .solarIrradiance = buildSolarIrradianceLayer(wattsPerSquareMeter),
        .solarEnergy = {},
    };
    if (surfaceMap.grid) {
        surfaceMap.cellVolume = buildCellVolumeLayer(surfaceMap, surfaceMap.volumeDepthMeters);
        constexpr double squareMetersPerSquareKilometer = 1'000'000.0;
        auto& layer = surfaceMap.cellArea;
        layer.values.reserve(surfaceMap.grid->totalCellCount);
        for (const double areaSquareMeters : surfaceMap.grid->cellAreasSquareMeters) {
            layer.values.push_back(areaSquareMeters / squareMetersPerSquareKilometer);
        }
        colorPlanetSurfaceMapLayer(layer, engine::camera::OrbitalDiagnosticOverlayMode::CellArea);
    }
    return surfaceMap;
}

} // namespace derivean::render::world
