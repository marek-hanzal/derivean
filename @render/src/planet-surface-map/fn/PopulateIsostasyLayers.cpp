#include "planet-surface-map/fn/PopulateIsostasyLayers.hpp"

#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

namespace {

void colorHypsometricElevationLayer(PlanetSurfaceMapLayer& layer) {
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
        const double fraction = normalizeHypsometricElevationFraction(layer.values[cellIndex], low, high);
        layer.colors[cellIndex] = {hypsometricElevationColor(fraction), 1.0f};
    }
}

} // namespace

void clearIsostasyLayers(PlanetSurfaceMap& surfaceMap) {
    surfaceMap.elevation = {};
    surfaceMap.mohoDepth = {};
}

void attachIsostasyLayers(const simulation::secularThermal::SecularThermalPlanetState& secularState,
                          PlanetSurfaceMap& surfaceMap) {
    const auto& isostasyState = secularState.isostasy;
    if (surfaceMap.grid == nullptr || surfaceMap.grid->totalCellCount == 0U || secularState.grid == nullptr ||
        isostasyState.cells.empty() || isostasyState.cells.size() != secularState.grid->totalCellCount) {
        clearIsostasyLayers(surfaceMap);
        return;
    }

    const auto& targetGrid = *surfaceMap.grid;
    const std::size_t targetCellCount = targetGrid.totalCellCount;
    surfaceMap.elevation.values.resize(targetCellCount, 0.0);
    surfaceMap.mohoDepth.values.resize(targetCellCount, 0.0);

    if (surfaceMap.grid.get() == secularState.grid.get()) {
        for (std::size_t cellIndex = 0U; cellIndex < targetCellCount; ++cellIndex) {
            const auto& cell = isostasyState.cells[cellIndex];
            surfaceMap.elevation.values[cellIndex] = cell.surfaceElevationMeters;
            surfaceMap.mohoDepth.values[cellIndex] = cell.mohoDepthMeters * 1.0e-3;
        }
    } else {
        std::uint32_t hintTriangleIndex = 0U;
        for (std::size_t cellIndex = 0U; cellIndex < targetCellCount; ++cellIndex) {
            const auto& direction = targetGrid.cellDirections[cellIndex];
            const auto location =
                simulation::sphere::locateDelaunayBarycentricWithHint(*secularState.grid, direction, hintTriangleIndex);
            double elevationMeters = 0.0;
            double mohoDepthKilometers = 0.0;
            for (std::size_t cornerSlot = 0U; cornerSlot < 3U; ++cornerSlot) {
                const auto& sourceCell = isostasyState.cells[location.vertexCellIndices[cornerSlot]];
                const double weight = location.barycentricWeights[cornerSlot];
                elevationMeters += weight * sourceCell.surfaceElevationMeters;
                mohoDepthKilometers += weight * (sourceCell.mohoDepthMeters * 1.0e-3);
            }
            surfaceMap.elevation.values[cellIndex] = elevationMeters;
            surfaceMap.mohoDepth.values[cellIndex] = mohoDepthKilometers;
        }
    }

    colorHypsometricElevationLayer(surfaceMap.elevation);
    colorSequentialPlanetSurfaceMapLayer(surfaceMap.mohoDepth);
}

} // namespace derivean::render::world
