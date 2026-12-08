#pragma once

#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

namespace derivean::simulation::planet {

// Populates global 2-layer conservative atmospheric tracer mass, enthalpy, source, drift, and optical depth telemetry.
void populatePlanetAtmosphereTracerDiagnostics(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    PlanetDiagnostics& diagnostics
) noexcept;

} // namespace derivean::simulation::planet
