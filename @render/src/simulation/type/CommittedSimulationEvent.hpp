#pragma once

#include "time/type/SimulationClock.hpp"

namespace derivean::render::simulation {

// Authoritative committed GPU simulation timeline entry used to replay cached distant surface regions
// with bit-identical order across both normal real-time frames and deep-time radiative jumps.
// Keeps startElapsedSeconds mirrored for aggregate compatibility while startElapsedClock preserves
// full split-clock precision across 1 My, 9 My, and 4.5 Gyr+ geological epochs (#132).
struct CommittedSimulationEvent {
    double startElapsedSeconds = 0.0;
    double deltaSeconds = 0.0;
    bool isRadiativeCoolingEvent = false;
    derivean::simulation::time::SimulationClock startElapsedClock{};
};

} // namespace derivean::render::simulation
