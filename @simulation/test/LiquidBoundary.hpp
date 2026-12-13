#pragma once

#include "fault-history/schema/FaultState.hpp"
#include "planet/schema/PlanetState.hpp"

namespace derivean::simulation::test {

// Manufactured late-time hot starts have no surviving solid contact.
// Supply their closed endpoint explicitly, as a preceding interval would.
inline void setLiquidBoundary(planet::PlanetState& state) {
    auto faults = std::make_shared<planet::FaultState>();
    faults->markers.resize(state.grid->totalCellCount);
    auto previous = std::make_shared<planet::MantleFlow>();
    previous->faults = std::move(faults);
    auto materials = std::make_shared<planet::PlanetMaterials>(*state.materials);
    materials->mantleFlow = std::move(previous);
    state.materials = std::move(materials);
}

} // namespace derivean::simulation::test
