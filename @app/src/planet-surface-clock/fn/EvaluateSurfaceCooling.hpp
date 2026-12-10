#pragma once

#include "planet-surface-clock/schema/SurfaceCoolingRequest.hpp"
#include "planet-surface-clock/schema/SurfaceCoolingSession.hpp"

#include <optional>
#include <stop_token>

namespace derivean::application {

[[nodiscard]] std::optional<simulation::secularThermal::SecularThermalPlanetState> evaluateSurfaceCooling(
    SurfaceCoolingRequest request);

[[nodiscard]] std::optional<simulation::secularThermal::SecularThermalPlanetState> sampleSurfaceCooling(
    SurfaceCoolingSession& session, SurfaceCoolingRequest request, std::stop_token stop = {});

} // namespace derivean::application
