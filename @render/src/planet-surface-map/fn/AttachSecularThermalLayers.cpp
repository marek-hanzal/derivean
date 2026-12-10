#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"

#include "planet-surface-map/fn/PopulateThermalGradientOverlays.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <vector>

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

void sampleCellBarycentric(
    const simulation::secularThermal::SecularThermalPlanetState& secularState,
    const simulation::math::Vector3Double& targetDirection,
    std::uint32_t& hintTriangleIndex,
    double& fluxMilliwattsOut,
    double& mantleKelvinOut
) noexcept {
    const auto location = simulation::sphere::locateDelaunayBarycentricWithHint(
        *secularState.grid, targetDirection, hintTriangleIndex);
    double fluxMilliwatts = 0.0;
    double mantleKelvin = 0.0;
    for (std::size_t cornerSlot = 0U; cornerSlot < 3U; ++cornerSlot) {
        const auto& sourceCell = secularState.cells[location.vertexCellIndices[cornerSlot]];
        const double weight = location.barycentricWeights[cornerSlot];
        fluxMilliwatts += weight * (sourceCell.geothermalHeatFluxWattsPerSquareMeter * 1.0e3);
        mantleKelvin += weight * sourceCell.mantlePotentialTemperatureKelvin;
    }
    fluxMilliwattsOut = fluxMilliwatts;
    mantleKelvinOut = mantleKelvin;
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
    const auto& sourceGrid = *secularState.grid;
    const std::size_t targetCellCount = targetGrid.totalCellCount;
    const std::size_t sourceCellCount = sourceGrid.totalCellCount;
    surfaceMap.geothermalHeatFlux.values.resize(targetCellCount);
    surfaceMap.mantlePotentialTemperature.values.resize(targetCellCount);

    if (surfaceMap.grid.get() == secularState.grid.get() && sourceCellCount == targetCellCount) {
        for (std::size_t cellIndex = 0U; cellIndex < targetCellCount; ++cellIndex) {
            const auto& cell = secularState.cells[cellIndex];
            surfaceMap.geothermalHeatFlux.values[cellIndex] =
                cell.geothermalHeatFluxWattsPerSquareMeter * 1.0e3;
            surfaceMap.mantlePotentialTemperature.values[cellIndex] =
                cell.mantlePotentialTemperatureKelvin;
        }
    } else if (targetCellCount < sourceCellCount) {
        // Conservative area-weighted coarsening: aggregate every fine cell into its owning coarse
        // Voronoi cell so localized geothermal anomalies and global flux * area power are preserved.
        std::vector<double> fluxAreaNumerator(targetCellCount, 0.0);
        std::vector<double> mantleAreaNumerator(targetCellCount, 0.0);
        std::vector<double> aggregatedAreaDenominator(targetCellCount, 0.0);
        for (std::size_t fineIndex = 0U; fineIndex < sourceCellCount; ++fineIndex) {
            const std::uint32_t coarseIndex = simulation::sphere::locateVoronoiCell(
                targetGrid, sourceGrid.cellDirections[fineIndex]);
            const double fineArea = sourceGrid.cellAreasSquareMeters[fineIndex];
            const auto& sourceCell = secularState.cells[fineIndex];
            fluxAreaNumerator[coarseIndex] += (sourceCell.geothermalHeatFluxWattsPerSquareMeter * 1.0e3) * fineArea;
            mantleAreaNumerator[coarseIndex] += sourceCell.mantlePotentialTemperatureKelvin * fineArea;
            aggregatedAreaDenominator[coarseIndex] += fineArea;
        }
        std::uint32_t hintTriangleIndex = 0U;
        for (std::size_t coarseIndex = 0U; coarseIndex < targetCellCount; ++coarseIndex) {
            if (aggregatedAreaDenominator[coarseIndex] > 0.0) {
                surfaceMap.geothermalHeatFlux.values[coarseIndex] =
                    fluxAreaNumerator[coarseIndex] / aggregatedAreaDenominator[coarseIndex];
                surfaceMap.mantlePotentialTemperature.values[coarseIndex] =
                    mantleAreaNumerator[coarseIndex] / aggregatedAreaDenominator[coarseIndex];
            } else {
                sampleCellBarycentric(secularState, targetGrid.cellDirections[coarseIndex], hintTriangleIndex,
                    surfaceMap.geothermalHeatFlux.values[coarseIndex],
                    surfaceMap.mantlePotentialTemperature.values[coarseIndex]);
            }
        }
    } else {
        std::uint32_t hintTriangleIndex = 0U;
        for (std::size_t cellIndex = 0U; cellIndex < targetCellCount; ++cellIndex) {
            sampleCellBarycentric(secularState, targetGrid.cellDirections[cellIndex], hintTriangleIndex,
                surfaceMap.geothermalHeatFlux.values[cellIndex],
                surfaceMap.mantlePotentialTemperature.values[cellIndex]);
        }
    }

    colorSecularLayer(surfaceMap.geothermalHeatFlux);
    colorSecularLayer(surfaceMap.mantlePotentialTemperature);
    refreshPlanetSurfaceMapGradientOverlays(activeOverlayMode, surfaceMap);
}

} // namespace derivean::render::world
