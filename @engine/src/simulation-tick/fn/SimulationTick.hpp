#pragma once

#include "simulation-tick/schema/SimulationTimeline.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <limits>

namespace derivean::engine {

[[nodiscard]] inline bool hasUnfinishedTick(const SimulationTimeline& timeline) noexcept {
    return timeline.completedTicks != timeline.acceptedTicks;
}

// Admission is serialized by the world owner. This overload preserves a
// split endpoint exactly, including the final truncated generation interval.
[[nodiscard]] inline bool acceptSimulationTick(SimulationTimeline& timeline,
                                               simulation::time::SimulationClock target) noexcept {
    using namespace simulation::time;
    if (hasUnfinishedTick(timeline) || timeline.acceptedTicks == std::numeric_limits<std::uint64_t>::max() ||
        !isFiniteSimulationClock(timeline.confirmedClock) || !isFiniteSimulationClock(target) ||
        compareSimulationClocks(target, timeline.confirmedClock) <= 0) {
        return false;
    }
    timeline.targetClock = target;
    ++timeline.acceptedTicks;
    return true;
}

[[nodiscard]] inline bool acceptSimulationTick(SimulationTimeline& timeline, double stepSeconds) noexcept {
    return std::isfinite(stepSeconds) && stepSeconds > 0.0 &&
           acceptSimulationTick(timeline,
                                simulation::time::advanceSimulationClock(timeline.confirmedClock, stepSeconds));
}

inline void rejectSimulationTick(SimulationTimeline& timeline) noexcept {
    timeline.targetClock = timeline.confirmedClock;
    timeline.acceptedTicks = timeline.completedTicks;
}

// Only the complete endpoint may become visible. A throwing or fallible
// callback cannot be used as the commit operation.
template <typename Publish>
[[nodiscard]] bool commitSimulationTick(SimulationTimeline& timeline, simulation::time::SimulationClock clock,
                                        Publish&& publish) noexcept {
    static_assert(noexcept(publish()));
    if (!hasUnfinishedTick(timeline) || !simulation::time::areSimulationClocksEqual(clock, timeline.targetClock)) {
        return false;
    }
    publish();
    timeline.confirmedClock = timeline.targetClock;
    ++timeline.completedTicks;
    return true;
}

} // namespace derivean::engine
