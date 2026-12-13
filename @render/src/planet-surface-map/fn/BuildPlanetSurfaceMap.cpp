#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "planet-probe/fn/PointMotion.hpp"
#include "planet-probe/fn/VaporColumn.hpp"
#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"
#include "silicate-energy/fn/SilicateEnergy.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-volume/fn/Volume.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

#include <algorithm>
#include <optional>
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

MaterialSlice buildMaterialSlice(const PlanetSurfaceMap& map, double depthMeters) {
    if (!map.materials || !map.inventory || map.inventory->grid != map.grid || map.grid->cellDirections.empty()) {
        return {};
    }
    const auto& grid = *map.grid;
    const auto first = ::derivean::world::sampleVolume(grid, {}, grid.cellDirections.front(), depthMeters);
    if (!first) {
        return {};
    }
    const auto& layers = map.materials->magmaOcean.layers;
    const auto layer = std::ranges::find(layers, first->address.root[2], &simulation::magma::MantleLayer::radialIndex);
    MaterialSlice slice;
    for (auto* field :
         {&slice.specificInternalEnergy, &slice.pressure, &slice.pressureAnomaly, &slice.flowSpeed, &slice.density}) {
        field->values.reserve(grid.totalCellCount);
    }
    for (std::size_t index = 0; index < grid.cellDirections.size(); ++index) {
        const auto direction = grid.cellDirections[index];
        const auto sample = ::derivean::world::sampleVolume(grid, {}, direction, depthMeters);
        if (!sample) {
            return {};
        }
        const auto& address = sample->address;
        std::optional<double> energy;
        std::optional<simulation::planet::PointMotion> motion;
        if (map.inventory->layouts.contains(address) || map.inventory->partIndex.contains(address) ||
            ::derivean::world::displacedOwner(*map.inventory, address, grid.planetRadiusMeters - depthMeters) !=
                address) {
            const auto position = ::derivean::world::probeCube(grid, direction, depthMeters).centerMeters;
            energy = ::derivean::world::specificInternalEnergyAtPoint(*map.inventory, position);
            motion = simulation::planet::pointMotion(*map.materials, position);
        } else {
            energy = ::derivean::world::specificInternalEnergyJoulesPerKilogram(
                ::derivean::world::materialAt(*map.inventory, address));
            // The committed cell is the point reading only for an unpartitioned homogeneous owner.
            if (layer != layers.end() && layer->radialIndex == address.root[2] && index < layer->cells.size()) {
                const auto& cell = layer->cells[index];
                motion = simulation::planet::PointMotion{
                    cell.pressurePascals, cell.pressurePascals - layer->shell.samplePressurePascals,
                    cell.speedMetersPerSecond, cell.bulkDensityKilogramsPerCubicMeter};
            }
        }
        if (!energy) {
            return {};
        }
        slice.specificInternalEnergy.values.push_back(*energy);
        if (motion) {
            slice.pressure.values.push_back(motion->pressurePascals);
            slice.pressureAnomaly.values.push_back(motion->pressureAnomalyPascals);
            slice.flowSpeed.values.push_back(motion->speedMetersPerSecond);
            slice.density.values.push_back(motion->densityKilogramsPerCubicMeter);
        }
    }
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    colorPlanetSurfaceMapLayer(slice.specificInternalEnergy, Mode::SpecificInternalEnergy);
    // Never paint a missing point as zero or shift indices around a missing sample.
    if (slice.pressure.values.size() != grid.totalCellCount) {
        return MaterialSlice{std::move(slice.specificInternalEnergy), {}, {}, {}, {}};
    }
    // A relative density residual changes pressure on the scale of the bulk modulus, not the
    // shell pressure. Avoid stretching inversion noise across the palette on an equilibrated slice.
    if (layer != layers.end()) {
        double largestModulusPascals = 0.;
        for (const auto& cell : layer->cells) {
            const double speed = cell.soundSpeedMetersPerSecond;
            largestModulusPascals =
                std::max(largestModulusPascals, cell.bulkDensityKilogramsPerCubicMeter * speed * speed);
        }
        slice.pressure.displayResolution = simulation::magma::silicateInversionTolerance * largestModulusPascals;
        slice.pressureAnomaly.displayResolution = slice.pressure.displayResolution;
    }
    colorPlanetSurfaceMapLayer(slice.pressure, Mode::Pressure);
    colorPlanetSurfaceMapLayer(slice.pressureAnomaly, Mode::PressureAnomaly);
    colorPlanetSurfaceMapLayer(slice.flowSpeed, Mode::FlowSpeed);
    colorPlanetSurfaceMapLayer(slice.density, Mode::Density);
    return slice;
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
    map.materialSlice = buildMaterialSlice(map, depthMeters);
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
                                       const std::shared_ptr<const simulation::planet::PlanetMaterials>& materials,
                                       double depthMeters) {
    PlanetSurfaceMap surfaceMap{
        .grid = std::move(grid),
        .worldRunIdentifier = worldRunIdentifier,
        .snapshotRevision = snapshotRevision,
        .visualRevision = visualRevision,
        .cellArea = {},
        .cellVolume = {},
        .inventory = materials ? materials->inventory : nullptr,
        .materials = materials,
        .volumeDepthMeters = depthMeters,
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
        surfaceMap.materialSlice = buildMaterialSlice(surfaceMap, surfaceMap.volumeDepthMeters);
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
