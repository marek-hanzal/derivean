#pragma once

#include "secular-thermal/schema/SecularThermalPlanetState.hpp"
#include "time/schema/SimulationClock.hpp"

#include <cstdint>

namespace derivean::application {

struct PlanetCellMcpContext {
    const simulation::secularThermal::SecularThermalPlanetState& secularThermalState;
    std::uint64_t impactSeed = 0U;
    std::uint64_t worldRunIdentifier = 1U;
    std::uint64_t snapshotRevision = 1U;
    simulation::time::SimulationClock observedClock{};
};

} // namespace derivean::application
