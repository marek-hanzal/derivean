#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "material-slice/fn/ReadMaterialSlice.hpp"
#include "planet-surface-map/fn/BuildMaterialLayers.hpp"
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

bool setVolumeDepth(PlanetSurfaceMap& map, double depthMeters) {
    if (!map.grid || map.grid->totalCellCount == 0U || (map.inventory && map.inventory->grid != map.grid)) {
        return false;
    }
    if (depthMeters == map.volumeDepthMeters && map.cellVolume.values.size() == map.grid->totalCellCount) {
        return true;
    }
    // Complete the entire slice before changing any displayed value, including on a failed disk read.
    PlanetSurfaceMap slice;
    if (map.inventory) {
        const auto readings = engine::readMaterialSlice(*map.inventory, depthMeters);
        if (readings.size() != map.grid->totalCellCount) {
            return false;
        }
        slice.cellVolume.values.reserve(readings.size());
        for (const auto& point : readings) {
            slice.cellVolume.values.push_back(point.volumeCubicMeters);
        }
        buildMaterialLayers(slice, readings);
    } else {
        slice.cellVolume.values = ::derivean::world::sampleVolumeSlice(*map.grid, depthMeters);
    }
    colorPlanetSurfaceMapLayer(slice.cellVolume, engine::camera::OrbitalDiagnosticOverlayMode::CellVolume);
    if (slice.cellVolume.values.size() != map.grid->totalCellCount) {
        return false;
    }
    map.cellVolume = std::move(slice.cellVolume);
    map.material = std::move(slice.material);
    map.materialLegend = std::move(slice.materialLegend);
    map.density = std::move(slice.density);
    map.specificInternalEnergy = std::move(slice.specificInternalEnergy);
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
        .visualRevision = 0,
        .cellArea = {},
        .cellVolume = {},
        .inventory = std::move(inventory),
        .solarIrradiance = buildSolarIrradianceLayer(wattsPerSquareMeter),
        .solarEnergy = {},
    };
    if (surfaceMap.grid) {
        if (!setVolumeDepth(surfaceMap, 0.)) {
            return {};
        }
        surfaceMap.visualRevision = visualRevision;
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
