#pragma once

#include "planet-surface-clock/schema/SurfaceCoolingRequest.hpp"
#include "planet-surface-clock/schema/SurfaceCoolingSession.hpp"

#include <optional>
#include <stop_token>

namespace derivean::application {

// Source and destination may alias. Failed requests never update the destination.
[[nodiscard]] std::optional<simulation::secularThermal::SecularThermalPlanetState> prepareSurfaceCooling(
    const SurfaceCoolingSession& source, SurfaceCoolingSession& destination, SurfaceCoolingRequest request,
    std::stop_token stop);

[[nodiscard]] inline std::optional<simulation::secularThermal::SecularThermalPlanetState> sampleSurfaceCooling(
    SurfaceCoolingSession& session, SurfaceCoolingRequest request, std::stop_token stop = {}) {
    return prepareSurfaceCooling(session, session, request, stop);
}

} // namespace derivean::application
