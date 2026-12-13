#pragma once

#include "geography/fn/GeographicCoordinates.hpp"
#include "material-mcp/fn/BuildMaterialReadings.hpp"
#include "planet-probe/fn/VaporColumn.hpp"
#include "planet-session/fn/ReadIncidentSolarEnergy.hpp"
#include "planet/schema/PlanetState.hpp"
#include "world-body/fn/Surface.hpp"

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
    if (!state.materials || state.materials->magmaOcean.cells.size() != state.grid->totalCellCount) {
        return "Magma ocean unavailable for the active grid.";
    }
    const auto& inventory = state.materials->inventory;
    if (!inventory || inventory->grid != state.grid ||
        (!inventory->surfaceDisplacementsMeters.empty() &&
         inventory->surfaceDisplacementsMeters.size() != state.grid->totalCellCount)) {
        return "Free surface unavailable for the active grid.";
    }
    if (state.materials->atmosphere.columns.size() != state.grid->totalCellCount) {
        return "Gas columns unavailable for the active grid.";
    }
    return nullptr;
}

[[nodiscard]] inline nlohmann::json buildPlanetCellMcpReadings(const simulation::planet::PlanetState& state,
                                                               std::uint32_t cellIndex) {
    const auto& grid = *state.grid;
    const auto coordinates = simulation::sphere::computeGeographicCoordinatesDegrees(grid.cellDirections[cellIndex]);
    const auto& magma = state.materials->magmaOcean.cells[cellIndex];
    const auto& column = state.materials->atmosphere.columns[cellIndex];
    return {
        {"cellIndex", cellIndex},
        {"latitudeDegrees", coordinates.latitudeDegrees},
        {"longitudeDegrees", coordinates.longitudeDegrees},
        {"areaSquareMeters", grid.cellAreasSquareMeters[cellIndex]},
        {"surfaceDisplacementMeters", world::surfaceDisplacementMeters(*state.materials->inventory, cellIndex)},
        {"incidentSolarIrradianceWattsPerSquareMeter", state.incidentSolarIrradianceWattsPerSquareMeter[cellIndex]},
        {"incidentSolarEnergyJoulesPerSquareMeter", readIncidentSolarEnergyJoulesPerSquareMeter(state, cellIndex)},
        {"contactTemperatureKelvin", column.contactTemperatureKelvin},
        {"silicateVaporKilogramsPerSquareMeter",
         simulation::planet::silicateVaporKilogramsPerSquareMeter(column, grid.cellAreasSquareMeters[cellIndex])},
        {"silicateMassKilograms", magma.silicateMassKilograms},
        {"elementMassesKilograms", buildElementMassReadings(magma.elements)},
        {"internalEnergyJoules", magma.internalEnergyJoules},
        {"potentialEnthalpyJoules", magma.potentialEnthalpyJoules},
        {"potentialTemperatureKelvin", magma.potentialTemperatureKelvin},
        {"meltFraction", magma.meltFraction},
        {"upperLayerBuoyancyMetersPerSecondSquared", magma.upperLayerBuoyancyMetersPerSecondSquared},
    };
}

} // namespace derivean::application
