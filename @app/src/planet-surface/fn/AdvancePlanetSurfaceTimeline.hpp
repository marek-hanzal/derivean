#pragma once

#include "orbit/time/schema/DesktopTimeControl.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "post-impact-origin-inspector/schema/ImpactSeedStep.hpp"

namespace derivean::application {

[[nodiscard]] const char* requestPlanetAdvance(PlanetSurfaceSessionState& session, double durationSeconds);
void startPlayerGenerationSession(PlanetSurfaceSessionState& session, bool advance = true);
void resetPlanetToOrigin(PlanetSurfaceSessionState& session, bool refreshPlanet, bool resumeGeneration = true);
void applyPlanetTimeControl(PlanetSurfaceSessionState& session, const orbit::DesktopTimeControl& timeControl);
void switchPlanetImpactSeed(PlanetSurfaceSessionState& session, ImpactSeedStep step);
void pollPlanetCoolingWorker(PlanetSurfaceSessionState& session);
void advanceLivePlanetClock(PlanetSurfaceSessionState& session, std::uint64_t nowNanoseconds);

} // namespace derivean::application
