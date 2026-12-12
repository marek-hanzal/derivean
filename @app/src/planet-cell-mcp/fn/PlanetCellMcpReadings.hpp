#pragma once

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-session/fn/ReadIncidentSolarEnergy.hpp"
#include "planet/schema/PlanetState.hpp"

#include <nlohmann/json.hpp>

#include <cstdint>

namespace derivean::application {

[[nodiscard]] inline const char* validatePlanetCellMcpReadings(const simulation::planet::PlanetState& state) noexcept {
    if (!state.grid || !state.grid->totalCellCount) {
        return "Planet grid unavailable.";
    }
    if (state.incidentSolarIrradianceWattsPerSquareMeter.size() != state.grid->totalCellCount) {
        return "Cell irradiance unavailable for the active grid.";
    }
    if (!state.magmaOcean || state.magmaOcean->cells.size() != state.grid->totalCellCount) {
        return "Magma ocean unavailable for the active grid.";
    }
    return nullptr;
}

[[nodiscard]] inline nlohmann::json buildPlanetCellMcpReadings(const simulation::planet::PlanetState& state,
                                                               std::uint32_t cellIndex) {
    const auto& grid = *state.grid;
    const auto coordinates = simulation::sphere::computeGeographicCoordinatesDegrees(grid.cellDirections[cellIndex]);
    const auto& magma = state.magmaOcean->cells[cellIndex];
    return {
        {"cellIndex", cellIndex},
        {"latitudeDegrees", coordinates.latitudeDegrees},
        {"longitudeDegrees", coordinates.longitudeDegrees},
        {"areaSquareMeters", grid.cellAreasSquareMeters[cellIndex]},
        {"incidentSolarIrradianceWattsPerSquareMeter", state.incidentSolarIrradianceWattsPerSquareMeter[cellIndex]},
        {"incidentSolarEnergyJoulesPerSquareMeter", readIncidentSolarEnergyJoulesPerSquareMeter(state, cellIndex)},
        {"silicateMassKilograms", magma.silicateMassKilograms},
        {"enthalpyJoules", magma.enthalpyJoules},
        {"potentialTemperatureKelvin", magma.potentialTemperatureKelvin},
        {"meltFraction", magma.meltFraction},
    };
}

} // namespace derivean::application
