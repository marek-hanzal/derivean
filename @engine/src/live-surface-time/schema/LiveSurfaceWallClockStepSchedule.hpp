#pragma once

#include <cstdint>

namespace derivean::engine::liveSurfaceTime {

// Decoupled per-frame time increments computed from one wall-clock frame duration and active Day-Night speed preset.
// Player movement, flight, and Jolt collision always consume playerPhysicsDeltaSeconds (1:1 real-time), while
// astronomical lighting, calendar, tides, and hazards advance by astronomicalDeltaSeconds, and CFL-bounded local
// hydrodynamic waves advance by localSurfacePhysicsDeltaSeconds when unpaused.
struct LiveSurfaceWallClockStepSchedule {
    double astronomicalDeltaSeconds = 0.0;
    double localSurfacePhysicsDeltaSeconds = 0.0;
    double playerPhysicsDeltaSeconds = 0.0;
    std::uint32_t activeMultiplier = 0U;
    bool advancesWorldTime = false;
};

} // namespace derivean::engine::liveSurfaceTime
