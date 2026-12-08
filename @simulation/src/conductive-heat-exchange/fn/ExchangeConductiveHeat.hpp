#pragma once

#include "conductive-heat-exchange/schema/ConductiveHeatExchange.hpp"
#include "thermal-sphere/schema/ThermalSphereProperties.hpp"

#include <optional>

namespace derivean::simulation::conductiveHeatExchange {

// Implicit conductive exchange between equal thermal stores. Both capacities and the conductance
// are normalized by the same reference area. Positive transferred energy leaves the first cell.
[[nodiscard]] std::optional<ConductiveHeatExchange> exchangeConductiveHeat(
    const thermalSphere::ThermalSphereProperties& reference, double firstTemperatureDropKelvin,
    double secondTemperatureDropKelvin, double capacityJoulesPerSquareMeterKelvin,
    double conductanceWattsPerSquareMeterKelvin, double stepSeconds) noexcept;

} // namespace derivean::simulation::conductiveHeatExchange
