#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"

#include "planet-surface-heating/fn/ComputeSurfaceEmissionRadiance.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "surface-relief/fn/ComputeRadialSurfaceElevation.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::render::world {

namespace {

void colorLayer(PlanetSurfaceMapLayer& layer) {
    const auto [low, high] = std::ranges::minmax(layer.values);
    layer.minimum = low;
    layer.maximum = high;
    for (std::size_t region = 0; region < layer.values.size(); ++region) {
        const double fraction = high > low ? (layer.values[region] - low) / (high - low) : 0.5;
        layer.colors[region] = {surfaceMapColor(fraction), 1.0f};
    }
}

} // namespace

PlanetSurfaceMap buildPlanetSurfaceMap(const ::derivean::simulation::postImpact::PostImpactPlanetCooling& cooling) {
    const auto& grid = ::derivean::simulation::postImpact::postImpactPlanetGrid();
    PlanetSurfaceMap map{};
    map.temperature.values = cooling.surfaceTemperaturesKelvin;
    for (std::size_t region = 0; region < map.directions.size(); ++region) {
        const auto& direction = grid.cellDirections[region];
        const double kelvin = cooling.surfaceTemperaturesKelvin[region];
        const auto neighborCount = grid.cellPolygonVertexCounts[region];
        map.directions[region] = {glm::vec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ},
            static_cast<float>(neighborCount)};
        for (std::size_t neighbor = 0; neighbor < neighborCount; ++neighbor) {
            auto& group = map.neighborGroups[region * regionNeighborGroupsPerCell + neighbor / 4U];
            group[static_cast<glm::length_t>(neighbor % 4U)] = grid.cellNeighborIndices[region][neighbor];
        }
        map.emissionColors[region] = {computeSurfaceEmissionRadiance(kelvin), 1.0f};
        const double volumeChange = cooling.surfaceContraction[region].volumeChangeCubicMetersPerSquareMeter;
        map.elevation.values[region] = engine::surfaceExplorer::computeRadialSurfaceElevationMeters(
            volumeChange, ::derivean::simulation::postImpact::surfaceRadiusMeters);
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
    return map;
}

} // namespace derivean::render::world
