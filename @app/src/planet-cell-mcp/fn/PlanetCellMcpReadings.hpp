#pragma once

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-session/fn/ReadIncidentSolarEnergy.hpp"
#include "planet/schema/PlanetState.hpp"
#include "world-body/fn/Surface.hpp"

#include <nlohmann/json.hpp>

#include <cstdint>

namespace derivean::application {

[[nodiscard]] inline const char* validatePlanetCellMcpReadings(const simulation::planet::PlanetState& state) noexcept {
    if (!state.grid || !state.grid->totalCellCount || state.grid->cellDirections.size() != state.grid->totalCellCount ||
        state.grid->cellAreasSquareMeters.size() != state.grid->totalCellCount) {
        return "Planet grid unavailable.";
    }
    if (state.incidentSolarIrradianceWattsPerSquareMeter.size() != state.grid->totalCellCount) {
        return "Cell irradiance unavailable for the active grid.";
    }
    if (!state.materials || !state.materials->inventory || state.materials->inventory->grid != state.grid) {
        return "Material inventory unavailable for the active grid.";
    }
    const auto& shifts = state.materials->inventory->surfaceDisplacementsMeters;
    if (!shifts.empty() && shifts.size() != state.grid->totalCellCount) {
        return "Surface height unavailable for the active grid.";
    }
    return nullptr;
}

[[nodiscard]] inline nlohmann::json buildPlanetCellMcpReadings(const simulation::planet::PlanetState& state,
                                                               std::uint32_t cellIndex) {
    const auto& grid = *state.grid;
    const auto coordinates = simulation::sphere::computeGeographicCoordinatesDegrees(grid.cellDirections[cellIndex]);
    return {
        {"cellIndex", cellIndex},
        {"latitudeDegrees", coordinates.latitudeDegrees},
        {"longitudeDegrees", coordinates.longitudeDegrees},
        {"areaSquareMeters", grid.cellAreasSquareMeters[cellIndex]},
        {"surfaceHeightMeters", world::surfaceDisplacementMeters(*state.materials->inventory, cellIndex)},
        {"incidentSolarIrradianceWattsPerSquareMeter", state.incidentSolarIrradianceWattsPerSquareMeter[cellIndex]},
        {"incidentSolarEnergyJoulesPerSquareMeter", readIncidentSolarEnergyJoulesPerSquareMeter(state, cellIndex)},
    };
}

} // namespace derivean::application
