#pragma once

namespace derivean::render::simulation {

// Authoritative committed GPU simulation timeline entry used to replay cached distant surface regions
// with bit-identical order across both normal real-time frames and deep-time radiative jumps.
struct CommittedSimulationEvent {
    double startElapsedSeconds = 0.0;
    double deltaSeconds = 0.0;
    bool isRadiativeCoolingEvent = false;
};

} // namespace derivean::render::simulation
