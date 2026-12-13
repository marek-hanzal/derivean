#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "planet-probe/fn/PointMotion.hpp"
#include "planet-probe/fn/VaporColumn.hpp"
#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"
#include "silicate-energy/fn/SilicateEnergy.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-material/fn/TransportedStock.hpp"
#include "world-volume/fn/Volume.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

#include <algorithm>
#include <limits>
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
    const auto& layers = map.materials->magmaOcean.layers;
    MaterialSlice slice;
    // Preserve cell indices when the selected sphere intersects the free surface.
    // Unresolved space contributes neither to color bounds nor to query statistics.
    for (auto* field : {&slice.specificInternalEnergy, &slice.pressure, &slice.pressureAnomaly, &slice.flowSpeed,
                        &slice.density, &slice.advectedMass}) {
        field->values.resize(grid.totalCellCount, std::numeric_limits<double>::quiet_NaN());
    }
    double largestModulusPascals = 0.;
    for (std::size_t index = 0; index < grid.cellDirections.size(); ++index) {
        const auto direction = grid.cellDirections[index];
        const auto sample = ::derivean::world::sampleVolume(grid, {}, direction, depthMeters);
        if (!sample) {
            return {};
        }
        const auto position = ::derivean::world::probeCube(grid, direction, depthMeters).centerMeters;
        const auto address = ::derivean::world::displacedOwner(*map.inventory, sample->address,
                                                               ::derivean::world::computeVectorLength(position));
        const auto layer = std::ranges::find(layers, address.root[2], &simulation::magma::MantleLayer::radialIndex);
        std::optional<double> energy;
        std::optional<simulation::planet::PointMotion> motion;
        const auto view = ::derivean::world::materialAt(*map.inventory, address);
        if (!view.portions.empty()) {
            slice.advectedMass.values[index] = ::derivean::world::advectedMassFraction(view);
        }
        if (view.portions.size() > 1 || map.inventory->layouts.contains(address) ||
            map.inventory->partIndex.contains(address)) {
            energy = ::derivean::world::specificInternalEnergyAtPoint(*map.inventory, position);
            motion = simulation::planet::pointMotion(*map.materials, position);
        } else {
            energy = ::derivean::world::specificInternalEnergyJoulesPerKilogram(view);
            // The committed cell is the point reading only for an unpartitioned homogeneous owner.
            if (energy && layer != layers.end() && index < layer->cells.size()) {
                const auto& cell = layer->cells[index];
                motion = simulation::planet::PointMotion{
                    cell.pressurePascals, cell.pressurePascals - layer->shell.samplePressurePascals,
                    cell.speedMetersPerSecond, cell.bulkDensityKilogramsPerCubicMeter};
            }
        }
        if (energy) {
            slice.specificInternalEnergy.values[index] = *energy;
        }
        if (motion && layer != layers.end() && index < layer->cells.size()) {
            slice.pressure.values[index] = motion->pressurePascals;
            slice.pressureAnomaly.values[index] = motion->pressureAnomalyPascals;
            slice.flowSpeed.values[index] = motion->speedMetersPerSecond;
            slice.density.values[index] = motion->densityKilogramsPerCubicMeter;
            const auto& cell = layer->cells[index];
            const double speed = cell.soundSpeedMetersPerSecond;
            largestModulusPascals =
                std::max(largestModulusPascals, cell.bulkDensityKilogramsPerCubicMeter * speed * speed);
        }
    }
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    colorPlanetSurfaceMapLayer(slice.specificInternalEnergy, Mode::SpecificInternalEnergy);
    // A relative density residual changes pressure on the scale of the bulk modulus, not the
    // shell pressure. Avoid stretching inversion noise across the palette on an equilibrated slice.
    slice.pressure.displayResolution = simulation::magma::silicateInversionTolerance * largestModulusPascals;
    slice.pressureAnomaly.displayResolution = slice.pressure.displayResolution;
    colorPlanetSurfaceMapLayer(slice.pressure, Mode::Pressure);
    colorPlanetSurfaceMapLayer(slice.pressureAnomaly, Mode::PressureAnomaly);
    colorPlanetSurfaceMapLayer(slice.flowSpeed, Mode::FlowSpeed);
    colorPlanetSurfaceMapLayer(slice.density, Mode::Density);
    colorPlanetSurfaceMapLayer(slice.advectedMass, Mode::AdvectedMass);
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
        .freeSurface = {},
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
        if (surfaceMap.inventory && surfaceMap.inventory->grid == surfaceMap.grid) {
            surfaceMap.freeSurface.values = surfaceMap.inventory->surfaceDisplacementsMeters;
            if (surfaceMap.freeSurface.values.empty()) {
                surfaceMap.freeSurface.values.resize(surfaceMap.grid->totalCellCount);
            }
            colorPlanetSurfaceMapLayer(surfaceMap.freeSurface,
                                       engine::camera::OrbitalDiagnosticOverlayMode::FreeSurface);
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
