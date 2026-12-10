#pragma once

#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"

#include <cstdint>

namespace derivean::application {

[[nodiscard]] simulation::secularThermal::SecularThermalPlanetState makeInitialPlanetSecularThermalState(
    std::uint64_t impactSeed);

[[nodiscard]] render::world::PlanetSurfaceMap buildActivePlanetSurfaceMap(
    PlanetSurfaceSessionState& session, const simulation::postImpact::PostImpactPlanetCooling& readings,
    const engine::surfaceExplorer::RegionalSurfaceRelief& regionalRelief);

void publishPlanetCoolingSnapshot(PlanetSurfaceSessionState& session,
                                  const simulation::postImpact::PostImpactPlanetCooling& readings, bool refreshPlanet);

void synchronizePlanetAstronomy(PlanetSurfaceSessionState& session);

} // namespace derivean::application
