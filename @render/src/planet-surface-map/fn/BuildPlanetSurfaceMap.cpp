#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "planet-surface-heating/fn/ComputeSurfaceEmissionRadiance.hpp"
#include "planet-surface-map/fn/PopulateThermalGradientOverlays.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <memory>

namespace derivean::render::world {

namespace {

void colorLayer(PlanetSurfaceMapLayer& layer) {
    layer.colors.resize(layer.values.size());
    if (layer.values.empty()) {
        layer.minimum = 0.0;
        layer.maximum = 0.0;
        return;
    }
    const auto [low, high] = std::ranges::minmax(layer.values);
    layer.minimum = low;
    layer.maximum = high;
    for (std::size_t region = 0; region < layer.values.size(); ++region) {
        const double fraction = high > low ? (layer.values[region] - low) / (high - low) : 0.5;
        layer.colors[region] = {surfaceMapColor(fraction), 1.0f};
    }
}

[[nodiscard]] std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> borrowPostImpactPlanetGrid() noexcept {
    static const std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> sharedGrid(
        &::derivean::simulation::postImpact::postImpactPlanetGrid(),
        [](const simulation::sphere::VoronoiSphereGrid*) noexcept {}
    );
    return sharedGrid;
}

} // namespace

PlanetSurfaceMap buildPlanetSurfaceMap(
    const ::derivean::simulation::postImpact::PostImpactPlanetCooling& cooling,
    const engine::surfaceExplorer::RegionalSurfaceRelief& relief,
    std::uint64_t visualRevision
) {
    const auto sharedGrid = borrowPostImpactPlanetGrid();
    const auto& grid = *sharedGrid;
    const std::size_t cellCount = grid.totalCellCount;

    PlanetSurfaceMap map{};
    map.grid = sharedGrid;
    map.visualRevision = visualRevision;
    map.emissionColors.resize(cellCount);
    map.temperature.values.assign(
        cooling.surfaceTemperaturesKelvin.begin(),
        cooling.surfaceTemperaturesKelvin.end()
    );
    map.elevation.values.resize(cellCount);
    map.lidLoad.values.assign(cellCount, 0.0);
    map.strongestLidLoads.resize(cellCount);

    for (std::size_t region = 0; region < cellCount; ++region) {
        const double kelvin = cooling.surfaceTemperaturesKelvin[region];
        map.emissionColors[region] = {computeSurfaceEmissionRadiance(kelvin), 1.0f};
        map.elevation.values[region] = engine::surfaceExplorer::surfaceVoxelColumnElevationMeters(relief.columns[region]);
    }
    for (std::size_t edgeIndex = 0; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& load = cooling.lidBoundaryLoads[edgeIndex];
        if (load.sharedSolidDepthMeters <= 0.0) continue;
        const auto& edge = grid.edges[edgeIndex];
        const double magnitude = std::abs(load.firstForcePerWidthNewtonsPerMeter);
        const auto recordLoad = [&](std::size_t region, std::size_t neighbor, double stressPascals) {
            if (map.strongestLidLoads[region] && map.lidLoad.values[region] >= magnitude) return;
            map.lidLoad.values[region] = magnitude;
            map.strongestLidLoads[region] = RegionalLidLoad{neighbor, load.sharedSolidDepthMeters,
                stressPascals, load.elasticEnergyJoulesPerSquareMeter};
        };
        recordLoad(edge.firstCellIndex, edge.secondCellIndex, load.firstStressPascals);
        recordLoad(edge.secondCellIndex, edge.firstCellIndex, -load.firstStressPascals);
    }
    colorLayer(map.temperature);
    colorLayer(map.elevation);
    colorLayer(map.lidLoad);
    populateThermalGradientOverlays(grid, map.temperature.values, map);
    return map;
}

} // namespace derivean::render::world
