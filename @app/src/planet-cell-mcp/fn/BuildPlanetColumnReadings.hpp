#pragma once

#include "interior/fn/ShellGeometry.hpp"
#include "magma/fn/MaterialPortions.hpp"
#include "material-mcp/fn/BuildMaterialReadings.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/schema/PlanetState.hpp"

#include <nlohmann/json.hpp>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <utility>

namespace derivean::application {

[[nodiscard]] inline nlohmann::json buildCartesianReadings(const simulation::math::Vector3Double& vector) {
    return nlohmann::json::array({vector.coordinateX, vector.coordinateY, vector.coordinateZ});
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
        if (layer.cells.size() != grid.totalCellCount || layer.lateralKilogramsPerSecond.size() != grid.edges.size()) {
            return "Mantle layer unavailable for the active grid.";
        }
        const auto& shell = layer.shell;
        const auto& cell = layer.cells[cellIndex];
        const double volume = simulation::interior::cellVolumeCubicMeters(shell, grid, cellIndex);
        // The flow solver stores momentum using the sector's fixed reference mass.
        const double referenceMass = volume * shell.referenceDensityKilogramsPerCubicMeter;
        if (!(referenceMass > 0.0 && std::isfinite(referenceMass))) {
            return "Invalid mantle reference mass.";
        }
        simulation::math::Vector3Double momentum{};
        auto portions = nlohmann::json::array();
        for (const auto& portion : simulation::magma::materialPortions(layer, cellIndex)) {
            const double mass = std::accumulate(portion.elements.begin(), portion.elements.end(), 0.0);
            momentum = simulation::math::addVectors(momentum, portion.momentumKilogramMetersPerSecond);
            portions.push_back({
                {"elementMassesKilograms", buildElementMassReadings(portion.elements)},
                {"massKilograms", mass},
                {"impactHeatingJoules", cell.impactHeatingJoules},
                {"enthalpyJoules", portion.enthalpyJoules},
                {"potentialTemperatureKelvin", portion.potentialTemperatureKelvin},
                {"meltFraction", portion.meltFraction},
                {"momentumKilogramMetersPerSecond", buildCartesianReadings(portion.momentumKilogramMetersPerSecond)},
            });
        }
        const auto velocity = simulation::math::scaleVector(momentum, 1.0 / referenceMass);
        const double radialVelocity = simulation::math::computeDotProduct(velocity, grid.cellDirections[cellIndex]);
        // Same incident-edge order as neighbors. Positive leaves this volume toward that neighbor.
        auto lateralTransfers = nlohmann::json::array();
        for (std::size_t side = 0; side < grid.cellPolygonVertexCounts[cellIndex]; ++side) {
            const auto edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][side];
            const auto sign = grid.cellIncidentEdgeSigns[cellIndex][side];
            lateralTransfers.push_back(sign * layer.lateralKilogramsPerSecond[edgeIndex]);
        }
        layers.push_back({
            {"outerRadiusMeters", shell.outerRadiusMeters},
            {"innerRadiusMeters", shell.innerRadiusMeters},
            {"sampleRadiusMeters", shell.sampleRadiusMeters},
            {"volumeCubicMeters", volume},
            {"outerPressurePascals", shell.outerPressurePascals},
            {"innerPressurePascals", shell.innerPressurePascals},
            {"samplePressurePascals", shell.samplePressurePascals},
            {"dynamicPressurePascals", cell.dynamicPressurePascals},
            {"velocityMetersPerSecond", buildCartesianReadings(velocity)},
            {"radialVelocityMetersPerSecond", radialVelocity},
            {"innerFaceOutwardKilogramsPerSecond", cell.innerFaceOutwardKilogramsPerSecond},
            {"lateralToNeighborKilogramsPerSecond", std::move(lateralTransfers)},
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
        {"momentumKilogramMetersPerSecond", buildCartesianReadings(gas.momentumKilogramMetersPerSecond)},
    };
    payload["interiorLayers"] = std::move(layers);
    return nullptr;
}

} // namespace derivean::application
