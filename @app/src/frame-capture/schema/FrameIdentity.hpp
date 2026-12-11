#pragma once

#include "planet-view/schema/PlanetView.hpp"
#include "time/schema/SimulationClock.hpp"
#include <cstdint>

namespace derivean::application {

struct FrameIdentity {
    std::uint64_t worldRunIdentifier;
    std::uint64_t snapshotRevision;
    simulation::time::SimulationClock elapsedClock;
    PlanetView view;
};

} // namespace derivean::application
