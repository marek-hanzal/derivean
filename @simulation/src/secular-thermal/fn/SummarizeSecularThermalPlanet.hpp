#pragma once

#include "secular-thermal/schema/SecularThermalPlanetState.hpp"

namespace derivean::simulation::secularThermal {

// Computes area-weighted global means, total geothermal/radiogenic/CMB powers, phase milestones,
// and exact global energy conservation residual across mantle, surface skin, and iron core.
void summarizeSecularThermalPlanet(SecularThermalPlanetState& state, bool captureInitialEnergy) noexcept;

} // namespace derivean::simulation::secularThermal
