#pragma once

#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "time/schema/SimulationClock.hpp"

#include <cstdint>
#include <optional>

namespace derivean::application {

struct SurfaceCoolingSession {
    std::optional<simulation::secularThermal::SecularThermalPlanetState> canonicalState;
    std::optional<simulation::secularThermal::SecularThermalPlanetState> sampledState;
    std::optional<simulation::time::SimulationClock> latestRequestedClock;
    std::optional<std::uint64_t> worldRunIdentifier;
    double latestSampledGeologicalAgeSeconds = 0.0;
};

} // namespace derivean::application
