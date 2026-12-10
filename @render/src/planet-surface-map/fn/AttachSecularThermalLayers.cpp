#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"

#include "planet-surface-map/fn/PopulateThermalGradientOverlays.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>

namespace derivean::render::world {

namespace {

void colorSecularLayer(PlanetSurfaceMapLayer& layer) {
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

void refreshPlanetSurfaceMapGradientOverlays(
    engine::camera::OrbitalDiagnosticOverlayMode activeOverlayMode,
    PlanetSurfaceMap& surfaceMap
) {
    if (surfaceMap.grid == nullptr) {
        return;
    }
    const auto& targetGrid = *surfaceMap.grid;
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    if (activeOverlayMode == GeothermalHeatFlux && !surfaceMap.geothermalHeatFlux.values.empty()) {
        populateThermalGradientOverlays(targetGrid, surfaceMap.geothermalHeatFlux.values, surfaceMap);
    } else if (activeOverlayMode == MantlePotentialTemperature && !surfaceMap.mantlePotentialTemperature.values.empty()) {
        populateThermalGradientOverlays(targetGrid, surfaceMap.mantlePotentialTemperature.values, surfaceMap);
    } else if (!surfaceMap.temperature.values.empty()) {
        populateThermalGradientOverlays(targetGrid, surfaceMap.temperature.values, surfaceMap);
    }
}

void attachSecularThermalLayers(
    const simulation::secularThermal::SecularThermalPlanetState& secularState,
    engine::camera::OrbitalDiagnosticOverlayMode activeOverlayMode,
    PlanetSurfaceMap& surfaceMap
) {
    if (surfaceMap.grid == nullptr || secularState.grid == nullptr ||
        secularState.cells.empty() || secularState.cells.size() != secularState.grid->totalCellCount) {
        return;
    }

    const auto& targetGrid = *surfaceMap.grid;
    const std::size_t targetCellCount = targetGrid.totalCellCount;
    surfaceMap.geothermalHeatFlux.values.resize(targetCellCount);
    surfaceMap.mantlePotentialTemperature.values.resize(targetCellCount);

    if (surfaceMap.grid.get() == secularState.grid.get() && secularState.cells.size() == targetCellCount) {
        for (std::size_t cellIndex = 0U; cellIndex < targetCellCount; ++cellIndex) {
            const auto& cell = secularState.cells[cellIndex];
            surfaceMap.geothermalHeatFlux.values[cellIndex] =
                cell.geothermalHeatFluxWattsPerSquareMeter * 1.0e3;
            surfaceMap.mantlePotentialTemperature.values[cellIndex] =
                cell.mantlePotentialTemperatureKelvin;
        }
    } else {
        std::uint32_t hintTriangleIndex = 0U;
        for (std::size_t cellIndex = 0U; cellIndex < targetCellCount; ++cellIndex) {
            const auto location = simulation::sphere::locateDelaunayBarycentricWithHint(
                *secularState.grid, targetGrid.cellDirections[cellIndex], hintTriangleIndex);
            double fluxMilliwatts = 0.0;
            double mantleKelvin = 0.0;
            for (std::size_t cornerSlot = 0U; cornerSlot < 3U; ++cornerSlot) {
                const auto& sourceCell = secularState.cells[location.vertexCellIndices[cornerSlot]];
                const double weight = location.barycentricWeights[cornerSlot];
                fluxMilliwatts += weight * (sourceCell.geothermalHeatFluxWattsPerSquareMeter * 1.0e3);
                mantleKelvin += weight * sourceCell.mantlePotentialTemperatureKelvin;
            }
            surfaceMap.geothermalHeatFlux.values[cellIndex] = fluxMilliwatts;
            surfaceMap.mantlePotentialTemperature.values[cellIndex] = mantleKelvin;
        }
    }

    colorSecularLayer(surfaceMap.geothermalHeatFlux);
    colorSecularLayer(surfaceMap.mantlePotentialTemperature);
    refreshPlanetSurfaceMapGradientOverlays(activeOverlayMode, surfaceMap);
}

} // namespace derivean::render::world
