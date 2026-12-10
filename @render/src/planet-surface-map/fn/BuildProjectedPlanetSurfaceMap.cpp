#include "planet-surface-map/fn/BuildProjectedPlanetSurfaceMap.hpp"

#include "planet-surface-heating/fn/ComputeSurfaceEmissionRadiance.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/PopulateThermalGradientOverlays.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::render::world {

namespace {

void colorProjectedLayer(PlanetSurfaceMapLayer& layer) {
    layer.colors.resize(layer.values.size());
    if (layer.values.empty()) {
        layer.minimum = 0.0;
        layer.maximum = 0.0;
        return;
    }
    const auto [low, high] = std::ranges::minmax(layer.values);
    layer.minimum = low;
    layer.maximum = high;
    for (std::size_t cellIndex = 0U; cellIndex < layer.values.size(); ++cellIndex) {
        const double fraction = high > low ? (layer.values[cellIndex] - low) / (high - low) : 0.5;
        layer.colors[cellIndex] = {surfaceMapColor(fraction), 1.0f};
    }
}

} // namespace

PlanetSurfaceMap buildProjectedPlanetSurfaceMap(
    std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> targetGrid,
    const simulation::postImpact::PostImpactPlanetCooling& cooling,
    const engine::surfaceExplorer::RegionalSurfaceRelief& relief,
    std::uint64_t visualRevision
) {
    const auto& sourceGrid = simulation::postImpact::postImpactPlanetGrid();
    if (targetGrid == nullptr || targetGrid.get() == &sourceGrid) {
        return buildPlanetSurfaceMap(cooling, relief, visualRevision);
    }

    const auto coarseMap = buildPlanetSurfaceMap(cooling, relief, 0U);
    const std::size_t cellCount = targetGrid->totalCellCount;

    PlanetSurfaceMap projectedMap{};
    projectedMap.grid = std::move(targetGrid);
    projectedMap.visualRevision = visualRevision;
    projectedMap.emissionColors.resize(cellCount);
    projectedMap.temperature.values.resize(cellCount);
    projectedMap.elevation.values.resize(cellCount);
    projectedMap.lidLoad.values.resize(cellCount);
    // Preserve authoritative 42-region lid boundary load details keyed by cooling region index.
    projectedMap.strongestLidLoads = coarseMap.strongestLidLoads;

    std::uint32_t hintTriangleIndex = 0U;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = projectedMap.grid->cellDirections[cellIndex];
        const auto location = simulation::sphere::locateDelaunayBarycentricWithHint(
            sourceGrid, direction, hintTriangleIndex);

        double interpolatedTemperatureKelvin = 0.0;
        double interpolatedElevationMeters = 0.0;
        double interpolatedLidLoad = 0.0;
        for (std::size_t cornerSlot = 0U; cornerSlot < 3U; ++cornerSlot) {
            const std::uint32_t sourceRegion = location.vertexCellIndices[cornerSlot];
            const double weight = location.barycentricWeights[cornerSlot];
            interpolatedTemperatureKelvin += weight * coarseMap.temperature.values[sourceRegion];
            interpolatedElevationMeters += weight * coarseMap.elevation.values[sourceRegion];
            interpolatedLidLoad += weight * coarseMap.lidLoad.values[sourceRegion];
        }

        projectedMap.temperature.values[cellIndex] = interpolatedTemperatureKelvin;
        projectedMap.elevation.values[cellIndex] = interpolatedElevationMeters;
        projectedMap.lidLoad.values[cellIndex] = interpolatedLidLoad;
        projectedMap.emissionColors[cellIndex] = {computeSurfaceEmissionRadiance(interpolatedTemperatureKelvin), 1.0f};
    }

    colorProjectedLayer(projectedMap.temperature);
    colorProjectedLayer(projectedMap.elevation);
    colorProjectedLayer(projectedMap.lidLoad);
    populateThermalGradientOverlays(*projectedMap.grid, projectedMap.temperature.values, projectedMap);
    return projectedMap;
}

} // namespace derivean::render::world
