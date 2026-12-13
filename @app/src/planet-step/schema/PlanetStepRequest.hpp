#pragma once

#include "planet/schema/PlanetState.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::application {

struct PlanetStepRequest {
    simulation::planet::PlanetState confirmed;
    simulation::time::SimulationClock target;
    std::uint64_t worldRunIdentifier;
    std::uint64_t snapshotRevision;
    double volumeDepthMeters;
    // Only the first target is reserved. The worker may also prepare subsequent
    // live pulses already due, in order, until the generation boundary.
    double intervalSeconds = 0.0;
    std::size_t tickCount = 1;
};

} // namespace derivean::application
