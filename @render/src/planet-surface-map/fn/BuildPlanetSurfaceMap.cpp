#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "hydrostatic-section/fn/ReadHydrostaticSection.hpp"
#include "material-slice/fn/ReadMaterialSlice.hpp"
#include "planet-surface-map/constant/MaterialQuantities.hpp"
#include "planet-surface-map/fn/BuildMantleLayers.hpp"
#include "planet-surface-map/fn/BuildMaterialLayers.hpp"
#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"
#include "world-body/fn/Surface.hpp"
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
    std::optional<double> pressurePascals;
    if (map.hydrostaticProfile) {
        slice.hydrostatics = engine::readHydrostaticSection(*map.grid, *map.hydrostaticProfile, depthMeters);
        if (!slice.hydrostatics || !map.inventory) {
            return false;
        }
        const auto& selected = slice.hydrostatics->selected;
        pressurePascals = selected.pressurePascals;
        slice.gravity.values.push_back(selected.gravityMetersPerSecondSquared);
        slice.pressure.values.push_back(selected.pressurePascals);
        colorPlanetSurfaceMapLayer(slice.gravity, engine::camera::OrbitalDiagnosticOverlayMode::Gravity);
        colorPlanetSurfaceMapLayer(slice.pressure, engine::camera::OrbitalDiagnosticOverlayMode::Pressure);
        if (slice.gravity.values.empty() || slice.pressure.values.empty()) {
            return false;
        }
    }
    if (map.inventory) {
        const auto readings = engine::readMaterialSlice(*map.inventory, depthMeters, pressurePascals);
        if (readings.size() != map.grid->totalCellCount) {
            return false;
        }
        slice.cellVolume.values.reserve(readings.size());
        for (const auto& point : readings) {
            slice.cellVolume.values.push_back(point.volumeCubicMeters);
        }
        buildMaterialLayers(slice, readings);
        if (map.mantleFlow && !buildMantleLayers(slice, *map.grid, *map.mantleFlow, readings)) {
            return false;
        }
    } else if (map.mantleFlow) {
        return false;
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
    for (const auto& quantity : materialQuantities) {
        map.*quantity.layer = std::move(slice.*quantity.layer);
    }
    map.mantleLayerIndices = std::move(slice.mantleLayerIndices);
    map.radialVelocity = std::move(slice.radialVelocity);
    map.mixingHeat = std::move(slice.mixingHeat);
    map.shearStrength = {};
    map.meltingInterval = slice.meltingInterval;
    map.hydrostatics = slice.hydrostatics;
    map.gravity = std::move(slice.gravity);
    map.pressure = std::move(slice.pressure);
    map.volumeDepthMeters = depthMeters;
    if (map.visualRevision != 0U) {
        ++map.visualRevision;
    }
    return true;
}

PlanetSurfaceMap buildPlanetSurfaceMap(std::shared_ptr<const ::derivean::world::WorldGrid> grid,
                                       std::uint64_t visualRevision, std::uint64_t worldRunIdentifier,
                                       std::uint64_t snapshotRevision, std::span<const double> wattsPerSquareMeter,
                                       std::shared_ptr<const ::derivean::world::MaterialInventory> inventory,
                                       std::shared_ptr<const simulation::planet::HydrostaticProfile> hydrostaticProfile,
                                       double depthMeters,
                                       std::shared_ptr<const simulation::planet::MantleFlow> mantleFlow) {
    PlanetSurfaceMap surfaceMap{
        .grid = std::move(grid),
        .worldRunIdentifier = worldRunIdentifier,
        .snapshotRevision = snapshotRevision,
        .visualRevision = 0,
        .cellArea = {},
        .cellVolume = {},
        .mantleFlow = std::move(mantleFlow),
        .inventory = std::move(inventory),
        .hydrostaticProfile = std::move(hydrostaticProfile),
        .solarIrradiance = buildSolarIrradianceLayer(wattsPerSquareMeter),
        .solarEnergy = {},
    };
    if (surfaceMap.grid) {
        if (surfaceMap.inventory) {
            const auto& stock = *surfaceMap.inventory;
            if (stock.grid != surfaceMap.grid || !::derivean::world::validSurfaceDisplacements(stock)) {
                return {};
            }
            auto& height = surfaceMap.surfaceHeight;
            height.values = stock.surfaceDisplacementsMeters;
            if (height.values.empty()) {
                height.values.resize(surfaceMap.grid->totalCellCount);
            }
            colorPlanetSurfaceMapLayer(height, engine::camera::OrbitalDiagnosticOverlayMode::SurfaceHeight);
        }
        if (!setVolumeDepth(surfaceMap, depthMeters)) {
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
