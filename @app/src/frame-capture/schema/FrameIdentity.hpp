#pragma once

#include "time/schema/SimulationClock.hpp"
#include <cstdint>

namespace derivean::application {

struct FrameIdentity {
    std::uint64_t worldRunIdentifier;
    std::uint64_t snapshotRevision;
    simulation::time::SimulationClock elapsedClock;
    bool hudVisible;
};

} // namespace derivean::application
