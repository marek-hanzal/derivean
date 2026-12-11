#pragma once

#include "planet-session/schema/PlanetSessionStage.hpp"
#include "planet-session/schema/ProbedPlanetCell.hpp"
#include "planet-surface-astronomy/schema/SurfaceSkyObservation.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"

#include <cstddef>

namespace derivean::application {

[[nodiscard]] std::size_t resolveExplorerCellIndex(const PlanetSurfaceSessionState& session);
[[nodiscard]] SurfaceSkyObservation readPlanetSurfaceSky(const PlanetSurfaceSessionState& session);
[[nodiscard]] PlanetSessionStage resolveCurrentPlanetSessionStage(const PlanetSurfaceSessionState& session);
[[nodiscard]] ProbedPlanetCell resolveCurrentProbedPlanetCell(const PlanetSurfaceSessionState& session,
                                                              PlanetSessionStage sessionStage);

[[nodiscard]] render::world::SpaceSkyLayout preparePlanetSurfaceFrame(PlanetSurfaceSessionState& session,
                                                                      double realSeconds,
                                                                      float& localSurfaceTemperatureKelvinOut);

} // namespace derivean::application
