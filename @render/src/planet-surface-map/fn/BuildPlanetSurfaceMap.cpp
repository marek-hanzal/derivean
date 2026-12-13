#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "planet-probe/fn/VaporColumn.hpp"
#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-volume/fn/Volume.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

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

PlanetSurfaceMapLayer buildEnthalpyLayer(const PlanetSurfaceMap& map, double depthMeters) {
    PlanetSurfaceMapLayer layer;
    if (!map.inventory || map.inventory->grid != map.grid) {
        return layer;
    }
    const auto& grid = *map.grid;
    layer.values.reserve(grid.totalCellCount);
    for (const auto& direction : grid.cellDirections) {
        const auto sample = ::derivean::world::sampleVolume(grid, {}, direction, depthMeters);
        if (!sample) {
            return {};
        }
        const bool local =
            map.inventory->layouts.contains(sample->address) || map.inventory->partIndex.contains(sample->address);
        const auto reading =
            local ? ::derivean::world::specificEnthalpyAtPoint(
                        *map.inventory, ::derivean::world::probeCube(grid, direction, depthMeters).centerMeters)
                  : ::derivean::world::specificEnthalpyJoulesPerKilogram(
                        ::derivean::world::materialAt(*map.inventory, sample->address));
        if (!reading) {
            // Assembly supplies complete spherical slices only. No zero-filled missing profiles.
            return {};
        }
        layer.values.push_back(*reading);
    }
    colorPlanetSurfaceMapLayer(layer, engine::camera::OrbitalDiagnosticOverlayMode::SpecificEnthalpy);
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
    map.specificEnthalpy = buildEnthalpyLayer(map, depthMeters);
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
                                       const simulation::planet::PlanetMaterials* materials) {
    PlanetSurfaceMap surfaceMap{
        .grid = std::move(grid),
        .worldRunIdentifier = worldRunIdentifier,
        .snapshotRevision = snapshotRevision,
        .visualRevision = visualRevision,
        .cellArea = {},
        .cellVolume = {},
        .inventory = materials ? materials->inventory : nullptr,
        .specificEnthalpy = {},
        .solarIrradiance = buildSolarIrradianceLayer(wattsPerSquareMeter),
        .solarEnergy = {},
        .surfaceContactTemperature = {},
        .silicateVapor = {},
        .magmaTemperature = {},
        .magmaBuoyancy = {},
        .meltFraction = {},
    };
    if (surfaceMap.grid) {
        surfaceMap.cellVolume = buildCellVolumeLayer(surfaceMap, surfaceMap.volumeDepthMeters);
        surfaceMap.specificEnthalpy = buildEnthalpyLayer(surfaceMap, surfaceMap.volumeDepthMeters);
        constexpr double squareMetersPerSquareKilometer = 1'000'000.0;
        auto& layer = surfaceMap.cellArea;
        layer.values.reserve(surfaceMap.grid->totalCellCount);
        for (const double areaSquareMeters : surfaceMap.grid->cellAreasSquareMeters) {
            layer.values.push_back(areaSquareMeters / squareMetersPerSquareKilometer);
        }
        colorPlanetSurfaceMapLayer(layer, engine::camera::OrbitalDiagnosticOverlayMode::CellArea);
    }
    if (surfaceMap.grid && materials && materials->atmosphere.columns.size() == surfaceMap.grid->totalCellCount) {
        const auto& columns = materials->atmosphere.columns;
        surfaceMap.surfaceContactTemperature.values.reserve(columns.size());
        surfaceMap.silicateVapor.values.reserve(columns.size());
        for (std::size_t index = 0; index < columns.size(); ++index) {
            surfaceMap.surfaceContactTemperature.values.push_back(columns[index].contactTemperatureKelvin);
            surfaceMap.silicateVapor.values.push_back(simulation::planet::silicateVaporKilogramsPerSquareMeter(
                columns[index], surfaceMap.grid->cellAreasSquareMeters[index]));
        }
        using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
        colorPlanetSurfaceMapLayer(surfaceMap.surfaceContactTemperature, Mode::SurfaceContactTemperature);
        colorPlanetSurfaceMapLayer(surfaceMap.silicateVapor, Mode::SilicateVapor);
    }
    const auto* magmaOcean = materials ? &materials->magmaOcean : nullptr;
    if (surfaceMap.grid && magmaOcean && magmaOcean->cells.size() == surfaceMap.grid->totalCellCount) {
        surfaceMap.referencePotentialTemperatureKelvin = magmaOcean->referencePotentialTemperatureKelvin;
        for (const auto& layer : magmaOcean->layers) {
            surfaceMap.silicateShells.emplace(layer.radialIndex, layer.shell);
        }
        surfaceMap.upperLayerDepthMeters = magmaOcean->upperLayerDepthMeters;
        surfaceMap.magmaTemperature.values.reserve(magmaOcean->cells.size());
        surfaceMap.magmaBuoyancy.values.reserve(magmaOcean->cells.size());
        surfaceMap.meltFraction.values.reserve(magmaOcean->cells.size());
        for (const auto& cell : magmaOcean->cells) {
            surfaceMap.magmaTemperature.values.push_back(cell.potentialTemperatureKelvin);
            surfaceMap.magmaBuoyancy.values.push_back(cell.upperLayerBuoyancyMetersPerSecondSquared);
            surfaceMap.meltFraction.values.push_back(cell.meltFraction);
        }
        using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
        colorPlanetSurfaceMapLayer(surfaceMap.magmaTemperature, Mode::MagmaTemperature);
        colorPlanetSurfaceMapLayer(surfaceMap.magmaBuoyancy, Mode::MagmaBuoyancy);
        colorPlanetSurfaceMapLayer(surfaceMap.meltFraction, Mode::MeltFraction);
    }
    return surfaceMap;
}

} // namespace derivean::render::world
