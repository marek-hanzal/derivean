#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "interior/schema/PlanetInteriorConfiguration.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "secular-thermal/schema/SecularThermalSubstepWorkspace.hpp"

namespace derivean::simulation::secularThermal {

// Executes one atomic conservative secular substep coupling radiogenic decay, solar evolution,
// implicit surface skin radiation, bidirectional core-mantle transfer, and two-layer mantle transport.
[[nodiscard]] bool executeSecularThermalSubstep(SecularThermalPlanetState& state, double stepDeltaSeconds,
                                                double exactEndElapsedSeconds,
                                                const astronomy::PlanetaryOrbitConfiguration& orbitConfiguration,
                                                const interior::PlanetInteriorConfiguration& interiorConfiguration,
                                                SecularThermalSubstepWorkspace& scratch);

} // namespace derivean::simulation::secularThermal
