#pragma once

#include "orbit/time/schema/DesktopTimeControl.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"

namespace derivean::application {

[[nodiscard]] const char* requestPlanetAdvance(PlanetSurfaceSessionState& session, double durationSeconds,
                                               std::optional<simulation::planet::MaterialTransfer> transfer = {});
void startPlayerGenerationSession(PlanetSurfaceSessionState& session, bool advance = true);
[[nodiscard]] bool resetPlanetToOrigin(PlanetSurfaceSessionState& session,
                                       simulation::planet::PlanetConfiguration configuration, bool resumeGeneration);
void applyPlanetTimeControl(PlanetSurfaceSessionState& session, const orbit::DesktopTimeControl& timeControl);
void pollPlanetStep(PlanetSurfaceSessionState& session);
void advanceLivePlanetClock(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds);

} // namespace derivean::application
