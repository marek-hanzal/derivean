#pragma once

#include "orbit/time/type/DesktopTimeControl.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "post-impact-origin-inspector/schema/ImpactSeedStep.hpp"

namespace derivean::application {

void requestPlanetCooling(PlanetSurfaceSessionState& session, const simulation::time::SimulationClock& clock);
[[nodiscard]] const char* requestPlanetAdvance(PlanetSurfaceSessionState& session, double durationSeconds);
void startPlayerGenerationSession(PlanetSurfaceSessionState& session);
void resetPlanetToOrigin(PlanetSurfaceSessionState& session, bool refreshPlanet);
void applyPlanetTimeControl(PlanetSurfaceSessionState& session, const orbit::DesktopTimeControl& timeControl);

[[nodiscard]] const char* applyPlanetCoveredMelt(PlanetSurfaceSessionState& session, double massFraction,
                                                 double releaseFraction);

void switchPlanetImpactSeed(PlanetSurfaceSessionState& session, ImpactSeedStep step);
void pollPlanetCoolingWorker(PlanetSurfaceSessionState& session);
void advanceLivePlanetClock(PlanetSurfaceSessionState& session, double realSeconds);

} // namespace derivean::application
