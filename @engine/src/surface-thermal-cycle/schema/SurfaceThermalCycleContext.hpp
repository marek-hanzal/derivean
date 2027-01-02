#pragma once

#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "surface-thermal-cycle/constant/SurfaceThermalCycleConstants.hpp"

#include <optional>

namespace derivean::engine::surfaceThermalCycle {

// Read-only astronomical and optional atmospheric optical boundary context supplied by the active surface session
// or inspection query to evaluate live Day-Time seasonal and diurnal temperatures on a committed SurfaceRelief.
struct SurfaceThermalCycleContext {
    simulation::astronomy::PlanetaryAstronomyState astronomy{};
    double orbitalPeriodSeconds = earthTropicalYearSeconds;
    double solarEclipseVisibleFraction = 1.0;
    std::optional<double> cloudCoverFractionOverride{};
    std::optional<double> surfaceSolarTransmittanceOverride{};
};

} // namespace derivean::engine::surfaceThermalCycle
