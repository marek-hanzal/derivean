#include "planet-surface-map/fn/AttachSecularThermalLayers.hpp"

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-surface-heating/fn/ComputeSurfaceEmissionRadiance.hpp"
#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/PopulateCrustOverlays.hpp"
#include "planet-surface-map/fn/PopulateIsostasyLayers.hpp"
#include "planet-surface-map/fn/PopulateMantleFlowOverlays.hpp"
#include "planet-surface-map/fn/PopulateTectonicPlateOverlays.hpp"
#include "planet-surface-map/fn/PopulateThermalGradientOverlays.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::render::world {

namespace {

// Symmetric zero-centered Crameri `vik` coloring so 0.0 cm/yr is always neutral,
// negative values are cold blue downwellings, and positive values are hot amber/crimson plumes.
void colorDivergingConvectionLayer(PlanetSurfaceMapLayer& layer) {
    layer.colors.resize(layer.values.size());
    if (layer.values.empty()) {
        layer.minimum = 0.0;
        layer.maximum = 0.0;
        return;
    }
    const auto [low, high] = std::ranges::minmax(layer.values);
    const double symmetricExtent = std::max(std::abs(low), std::abs(high));
    layer.minimum = -symmetricExtent;
    layer.maximum = symmetricExtent;
    for (std::size_t cellIndex = 0U; cellIndex < layer.values.size(); ++cellIndex) {
        const double fraction = symmetricExtent > 1.0e-12
                                    ? 0.5 + 0.5 * std::clamp(layer.values[cellIndex] / symmetricExtent, -1.0, 1.0)
                                    : 0.5;
        layer.colors[cellIndex] = {divergingConvectionColor(fraction), 1.0f};
    }
}

} // namespace

void refreshPlanetSurfaceMapGradientOverlays(engine::camera::OrbitalDiagnosticOverlayMode activeOverlayMode,
                                             PlanetSurfaceMap& surfaceMap) {
    if (surfaceMap.grid == nullptr) {
        return;
    }
    const auto& targetGrid = *surfaceMap.grid;
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    if ((activeOverlayMode == CrustType && !surfaceMap.crustType.values.empty()) ||
        (activeOverlayMode == CrustThickness && !surfaceMap.crustThickness.values.empty()) ||
        (activeOverlayMode == CrustAge && !surfaceMap.crustAge.values.empty()) ||
        (activeOverlayMode == CrustTemperature && !surfaceMap.crustTemperature.values.empty()) ||
        (activeOverlayMode == CrustRadiogenicHeat && !surfaceMap.crustRadiogenicHeat.values.empty()) ||
        (activeOverlayMode == Elevation && !surfaceMap.elevation.values.empty()) ||
        (activeOverlayMode == MohoDepth && !surfaceMap.mohoDepth.values.empty())) {
        populateCrustOverlays(targetGrid, surfaceMap);
    } else if (activeOverlayMode == TectonicPlates && !surfaceMap.tectonicPlates.values.empty()) {
        populateTectonicPlateOverlays(targetGrid, surfaceMap);
    } else if (activeOverlayMode == LithosphereStress && !surfaceMap.lithosphereStress.values.empty()) {
        populateLithosphereStressOverlays(targetGrid, surfaceMap);
    } else if ((activeOverlayMode == MantleConvection || activeOverlayMode == MantlePotentialTemperature) &&
               !surfaceMap.mantleHorizontalVelocitiesMetersPerSecond.empty() &&
               !surfaceMap.mantleConvection.values.empty()) {
        populateMantleFlowOverlays(targetGrid, surfaceMap.mantleHorizontalVelocitiesMetersPerSecond,
                                   surfaceMap.mantleConvection.values, surfaceMap);
    } else if (activeOverlayMode == GeothermalHeatFlux && !surfaceMap.geothermalHeatFlux.values.empty()) {
        populateThermalGradientOverlays(targetGrid, surfaceMap.geothermalHeatFlux.values, surfaceMap);
    } else if (activeOverlayMode == MantlePotentialTemperature &&
               !surfaceMap.mantlePotentialTemperature.values.empty()) {
        populateThermalGradientOverlays(targetGrid, surfaceMap.mantlePotentialTemperature.values, surfaceMap);
    } else if (!surfaceMap.temperature.values.empty()) {
        populateThermalGradientOverlays(targetGrid, surfaceMap.temperature.values, surfaceMap);
    } else {
        surfaceMap.tangentVectorsAndStrengths.clear();
        surfaceMap.edgeOverlayColorsAndWeights.clear();
    }
}

void attachSecularThermalLayers(const simulation::secularThermal::SecularThermalPlanetState& secularState,
                                engine::camera::OrbitalDiagnosticOverlayMode activeOverlayMode,
                                PlanetSurfaceMap& surfaceMap) {
    if (surfaceMap.grid == nullptr || surfaceMap.grid->totalCellCount == 0U || secularState.grid == nullptr ||
        secularState.cells.empty() || secularState.cells.size() != secularState.grid->totalCellCount) {
        surfaceMap.emissionColors.clear();
        surfaceMap.temperature = {};
        surfaceMap.geothermalHeatFlux = {};
        surfaceMap.mantlePotentialTemperature = {};
        surfaceMap.mantleConvection = {};
        surfaceMap.mantleHorizontalVelocitiesMetersPerSecond.clear();
        clearTectonicPlateLayers(surfaceMap);
        clearCrustLayers(surfaceMap);
        clearIsostasyLayers(surfaceMap);
        surfaceMap.secularLayersInterpolated = false;
        surfaceMap.tangentVectorsAndStrengths.clear();
        surfaceMap.edgeOverlayColorsAndWeights.clear();
        return;
    }

    const auto& targetGrid = *surfaceMap.grid;
    const std::size_t targetCellCount = targetGrid.totalCellCount;
    constexpr double metersPerSecondToCentimetersPerYear = 100.0 * simulation::chronology::secondsPerJulianYear;

    surfaceMap.emissionColors.resize(targetCellCount);
    surfaceMap.temperature.values.resize(targetCellCount);
    surfaceMap.geothermalHeatFlux.values.resize(targetCellCount);
    surfaceMap.mantlePotentialTemperature.values.resize(targetCellCount);
    surfaceMap.mantleConvection.values.resize(targetCellCount);
    surfaceMap.mantleHorizontalVelocitiesMetersPerSecond.resize(targetCellCount, glm::vec3{0.0f});

    if (surfaceMap.grid.get() == secularState.grid.get() && secularState.cells.size() == targetCellCount) {
        surfaceMap.secularLayersInterpolated = false;
        for (std::size_t cellIndex = 0U; cellIndex < targetCellCount; ++cellIndex) {
            const auto& cell = secularState.cells[cellIndex];
            surfaceMap.temperature.values[cellIndex] = cell.surfaceTemperatureKelvin;
            surfaceMap.emissionColors[cellIndex] = {computeSurfaceEmissionRadiance(cell.surfaceTemperatureKelvin),
                                                    1.0f};
            surfaceMap.geothermalHeatFlux.values[cellIndex] = cell.geothermalHeatFluxWattsPerSquareMeter * 1.0e3;
            surfaceMap.mantlePotentialTemperature.values[cellIndex] = cell.mantlePotentialTemperatureKelvin;
            surfaceMap.mantleConvection.values[cellIndex] =
                cell.mantleUpwellingVelocityMetersPerSecond * metersPerSecondToCentimetersPerYear;
            surfaceMap.mantleHorizontalVelocitiesMetersPerSecond[cellIndex] = glm::vec3{
                static_cast<float>(cell.mantleHorizontalVelocityMetersPerSecond.coordinateX),
                static_cast<float>(cell.mantleHorizontalVelocityMetersPerSecond.coordinateY),
                static_cast<float>(cell.mantleHorizontalVelocityMetersPerSecond.coordinateZ),
            };
        }
    } else {
        surfaceMap.secularLayersInterpolated = true;
        std::uint32_t hintTriangleIndex = 0U;
        for (std::size_t cellIndex = 0U; cellIndex < targetCellCount; ++cellIndex) {
            const auto& direction = targetGrid.cellDirections[cellIndex];
            const auto location =
                simulation::sphere::locateDelaunayBarycentricWithHint(*secularState.grid, direction, hintTriangleIndex);
            double surfaceTemperatureKelvin = 0.0;
            double fluxMilliwatts = 0.0;
            double mantleKelvin = 0.0;
            double upwellingCentimetersPerYear = 0.0;
            glm::dvec3 interpolatedVelocity{0.0, 0.0, 0.0};
            for (std::size_t cornerSlot = 0U; cornerSlot < 3U; ++cornerSlot) {
                const auto& sourceCell = secularState.cells[location.vertexCellIndices[cornerSlot]];
                const double weight = location.barycentricWeights[cornerSlot];
                surfaceTemperatureKelvin += weight * sourceCell.surfaceTemperatureKelvin;
                fluxMilliwatts += weight * (sourceCell.geothermalHeatFluxWattsPerSquareMeter * 1.0e3);
                mantleKelvin += weight * sourceCell.mantlePotentialTemperatureKelvin;
                upwellingCentimetersPerYear +=
                    weight * (sourceCell.mantleUpwellingVelocityMetersPerSecond * metersPerSecondToCentimetersPerYear);
                interpolatedVelocity += weight * glm::dvec3{
                                                     sourceCell.mantleHorizontalVelocityMetersPerSecond.coordinateX,
                                                     sourceCell.mantleHorizontalVelocityMetersPerSecond.coordinateY,
                                                     sourceCell.mantleHorizontalVelocityMetersPerSecond.coordinateZ,
                                                 };
            }
            const glm::dvec3 unitNormal{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
            const glm::dvec3 tangentVelocity =
                interpolatedVelocity - unitNormal * glm::dot(interpolatedVelocity, unitNormal);

            surfaceMap.temperature.values[cellIndex] = surfaceTemperatureKelvin;
            surfaceMap.emissionColors[cellIndex] = {computeSurfaceEmissionRadiance(surfaceTemperatureKelvin), 1.0f};
            surfaceMap.geothermalHeatFlux.values[cellIndex] = fluxMilliwatts;
            surfaceMap.mantlePotentialTemperature.values[cellIndex] = mantleKelvin;
            surfaceMap.mantleConvection.values[cellIndex] = upwellingCentimetersPerYear;
            surfaceMap.mantleHorizontalVelocitiesMetersPerSecond[cellIndex] = glm::vec3{
                static_cast<float>(tangentVelocity.x),
                static_cast<float>(tangentVelocity.y),
                static_cast<float>(tangentVelocity.z),
            };
        }
    }

    colorSequentialPlanetSurfaceMapLayer(surfaceMap.temperature);
    colorSequentialPlanetSurfaceMapLayer(surfaceMap.geothermalHeatFlux);
    colorSequentialPlanetSurfaceMapLayer(surfaceMap.mantlePotentialTemperature);
    colorDivergingConvectionLayer(surfaceMap.mantleConvection);
    attachTectonicPlateLayers(secularState, surfaceMap);
    attachCrustLayers(secularState, surfaceMap);
    attachIsostasyLayers(secularState, surfaceMap);
    refreshPlanetSurfaceMapGradientOverlays(activeOverlayMode, surfaceMap);
}

} // namespace derivean::render::world
