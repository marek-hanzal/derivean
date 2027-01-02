#pragma once

#include "surface-thermal-cycle/fn/EvaluateAtmosphericRadiativeForcing.hpp"
#include "surface-thermal-cycle/schema/SurfaceThermalCycleInputs.hpp"
#include "surface-thermal-cycle/schema/SurfaceThermalCycleState.hpp"

namespace derivean::engine::surfaceThermalCycle {

// Evaluates the deterministic Day-Time seasonal and diurnal surface temperature cycle from annual-mean temperature,
// PlanetaryAstronomyState (solarDeclinationRadians, wrappedOrbitalLongitudeRadians, sunDirectionUnit, solarDaySeconds),
// and continuous local thermal inertia, fluid buffering, and atmospheric cloud/greenhouse properties.
[[nodiscard]] SurfaceThermalCycleState evaluateSurfaceThermalCycle(const SurfaceThermalCycleInputs& inputs) noexcept;

} // namespace derivean::engine::surfaceThermalCycle
