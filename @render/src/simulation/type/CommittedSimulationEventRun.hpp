#pragma once

#include "time/type/SimulationClock.hpp"

#include <cstdint>

namespace derivean::render::simulation {

// Run-length encoded span of consecutive committed GPU simulation events sharing identical event kind
// and step duration. Preserves exact split-clock reconstruction across arbitrary prefix trimming via
// clockAnchorOffsetEvents and clockAnchorElapsedClock (#132, #137).
struct CommittedSimulationEventRun {
    std::uint64_t firstEventIndex = 0ULL;
    std::uint64_t repetitionCount = 0ULL;
    std::uint64_t clockAnchorOffsetEvents = 0ULL;
    derivean::simulation::time::SimulationClock clockAnchorElapsedClock{};
    double clockAnchorElapsedSeconds = 0.0;
    derivean::simulation::time::SimulationClock latestRecordedStartClock{};
    double deltaSeconds = 0.0;
    bool isRadiativeCoolingEvent = false;
};

} // namespace derivean::render::simulation
