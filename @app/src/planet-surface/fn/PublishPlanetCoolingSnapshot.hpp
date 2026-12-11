#pragma once

#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"

#include <cstdint>

namespace derivean::application {

[[nodiscard]] simulation::secularThermal::SecularThermalPlanetState makeInitialPlanetSecularThermalState(
    std::uint64_t impactSeed);

[[nodiscard]] engine::surfaceExplorer::PlanetarySurfaceRelief buildSecularPlanetarySurfaceRelief(
    const simulation::secularThermal::SecularThermalPlanetState& secularState);

[[nodiscard]] render::world::PlanetSurfaceMap buildActivePlanetSurfaceMap(PlanetSurfaceSessionState& session);

void publishPlanetOriginSummary(ui::DiagnosticHud& inspector,
                                const simulation::secularThermal::SecularThermalPlanetState& initialState);

void preparePlanetCoolingSnapshot(PlanetSurfaceSessionState& session,
                                  simulation::secularThermal::SecularThermalPlanetState secularState,
                                  bool refreshPlanet);

void publishPlanetCoolingSnapshot(PlanetSurfaceSessionState& session,
                                  simulation::secularThermal::SecularThermalPlanetState secularState,
                                  bool refreshPlanet);

void synchronizePlanetAstronomy(PlanetSurfaceSessionState& session);

} // namespace derivean::application
