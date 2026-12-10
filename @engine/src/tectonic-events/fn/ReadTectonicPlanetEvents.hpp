#pragma once

#include "planet-event/schema/PlanetEvent.hpp"
#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <vector>

namespace derivean::engine::planetEvent {

[[nodiscard]] std::vector<PlanetEvent> readTectonicPlanetEvents(
    const simulation::secularThermal::SecularThermalPlanetState& secularState,
    const surfaceExplorer::PlanetarySurfaceRelief* relief = nullptr);

} // namespace derivean::engine::planetEvent
