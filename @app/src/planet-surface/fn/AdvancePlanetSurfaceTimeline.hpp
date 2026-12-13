#pragma once

#include "orbit/time/schema/DesktopTimeControl.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"

namespace derivean::application {

// Between automatic ticks the worker is idle, but the clock is still advancing.
[[nodiscard]] inline bool isPlanetTimelineIdle(const PlanetSurfaceSessionState& session) noexcept {
    return !session.computing && !session.runningClock && !session.advancing;
}

[[nodiscard]] const char* requestPlanetAdvance(PlanetSurfaceSessionState& session, double durationSeconds);
void startPlayerGenerationSession(PlanetSurfaceSessionState& session, bool advance = true);
[[nodiscard]] bool resetPlanetToOrigin(PlanetSurfaceSessionState& session,
                                       simulation::planet::PlanetConfiguration configuration, bool resumeGeneration);
void applyPlanetTimeControl(PlanetSurfaceSessionState& session, const orbit::DesktopTimeControl& timeControl);
void pollPlanetStep(PlanetSurfaceSessionState& session);
void advanceLivePlanetClock(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds);

} // namespace derivean::application
