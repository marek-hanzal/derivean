#pragma once

#include "planet/schema/PlanetState.hpp"

#include <cmath>
#include <cstddef>
#include <optional>

namespace derivean::application {

[[nodiscard]] inline std::optional<double> readSolarEnergyIntervalSeconds(
    const simulation::planet::PlanetState& planet) noexcept {
    const auto& energy = planet.incidentSolarEnergy;
    if (!energy || !planet.grid || energy->joulesPerSquareMeter.size() != planet.grid->totalCellCount ||
        !std::isfinite(energy->durationSeconds) || energy->durationSeconds <= 0.0) {
        return std::nullopt;
    }
    return energy->durationSeconds;
}

[[nodiscard]] inline std::optional<double> readIncidentSolarEnergyJoulesPerSquareMeter(
    const simulation::planet::PlanetState& planet, std::size_t cellIndex) noexcept {
    if (!readSolarEnergyIntervalSeconds(planet) || cellIndex >= planet.grid->totalCellCount) {
        return std::nullopt;
    }
    return planet.incidentSolarEnergy->joulesPerSquareMeter[cellIndex];
}

} // namespace derivean::application
