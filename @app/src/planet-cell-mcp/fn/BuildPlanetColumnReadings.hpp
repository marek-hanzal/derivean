#pragma once

#include "interior/fn/ShellGeometry.hpp"
#include "magma/fn/MaterialPortions.hpp"
#include "material-mcp/fn/BuildMaterialReadings.hpp"
#include "planet/schema/PlanetState.hpp"

#include <nlohmann/json.hpp>

#include <cstdint>
#include <numeric>
#include <utility>

namespace derivean::application {

[[nodiscard]] inline nlohmann::json buildMomentumReadings(const simulation::math::Vector3Double& momentum) {
    return nlohmann::json::array({momentum.coordinateX, momentum.coordinateY, momentum.coordinateZ});
}

// Only the requested column includes the full profile. Neighbors and rankings
// share the compact column summary, and the core is reported once per planet.
[[nodiscard]] inline const char* appendPlanetColumnReadings(nlohmann::json& payload,
                                                            const simulation::planet::PlanetState& state,
                                                            std::uint32_t cellIndex) {
    const auto& grid = *state.grid;
    const auto& materials = *state.materials;
    if (materials.atmosphere.columns.size() != grid.totalCellCount || materials.magmaOcean.layers.empty()) {
        return "Planet columns unavailable for the active grid.";
    }
    auto layers = nlohmann::json::array();
    for (const auto& layer : materials.magmaOcean.layers) {
        if (layer.cells.size() != grid.totalCellCount) {
            return "Mantle layer unavailable for the active grid.";
        }
        const auto& shell = layer.shell;
        const auto& cell = layer.cells[cellIndex];
        auto portions = nlohmann::json::array();
        for (const auto& portion : simulation::magma::materialPortions(layer, cellIndex)) {
            const double mass = std::accumulate(portion.elements.begin(), portion.elements.end(), 0.0);
            portions.push_back({
                {"elementMassesKilograms", buildElementMassReadings(portion.elements)},
                {"massKilograms", mass},
                {"impactHeatingJoules", cell.impactHeatingJoules},
                {"enthalpyJoules", portion.enthalpyJoules},
                {"potentialTemperatureKelvin", portion.potentialTemperatureKelvin},
                {"meltFraction", portion.meltFraction},
                {"momentumKilogramMetersPerSecond", buildMomentumReadings(portion.momentumKilogramMetersPerSecond)},
            });
        }
        layers.push_back({
            {"outerRadiusMeters", shell.outerRadiusMeters},
            {"innerRadiusMeters", shell.innerRadiusMeters},
            {"sampleRadiusMeters", shell.sampleRadiusMeters},
            {"volumeCubicMeters", simulation::interior::cellVolumeCubicMeters(shell, grid, cellIndex)},
            {"outerPressurePascals", shell.outerPressurePascals},
            {"innerPressurePascals", shell.innerPressurePascals},
            {"samplePressurePascals", shell.samplePressurePascals},
            {"gravityMetersPerSecondSquared", shell.gravityMetersPerSecondSquared},
            {"referenceDensityKilogramsPerCubicMeter", shell.referenceDensityKilogramsPerCubicMeter},
            {"temperatureKelvin", cell.temperatureKelvin},
            {"densityAnomalyKilogramsPerCubicMeter", cell.densityAnomalyKilogramsPerCubicMeter},
            {"buoyancyMetersPerSecondSquared", cell.buoyancyMetersPerSecondSquared},
            {"innerFaceExchangeKilogramsPerSecond", cell.innerFaceExchangeKilogramsPerSecond},
            {"innerFaceConvectiveFluxWattsPerSquareMeter", cell.innerFaceConvectiveFluxWattsPerSquareMeter},
            {"portions", std::move(portions)},
        });
    }
    const auto& gas = materials.atmosphere.columns[cellIndex];
    payload["atmosphereColumn"] = {
        {"gasMoles", buildNamedMaterialReadings(simulation::atmosphere::gasNames, gas.gasMoles)},
        {"momentumKilogramMetersPerSecond", buildMomentumReadings(gas.momentumKilogramMetersPerSecond)},
    };
    payload["interiorLayers"] = std::move(layers);
    return nullptr;
}

} // namespace derivean::application
