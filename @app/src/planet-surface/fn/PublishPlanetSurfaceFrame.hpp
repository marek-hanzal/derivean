#pragma once

#include "planet-session/schema/PlanetSessionStage.hpp"
#include "planet-session/schema/ProbedPlanetCell.hpp"
#include "planet-surface-astronomy/schema/SurfaceSkyObservation.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"

#include <cstddef>
#include <optional>

namespace derivean::application {

[[nodiscard]] std::optional<std::size_t> resolveExplorerCellIndex(const PlanetSurfaceSessionState& session);
[[nodiscard]] SurfaceSkyObservation readPlanetSurfaceSky(const PlanetSurfaceSessionState& session);
[[nodiscard]] PlanetSessionStage resolveCurrentPlanetSessionStage(const PlanetSurfaceSessionState& session);
[[nodiscard]] std::optional<ProbedPlanetCell> resolveCurrentProbedPlanetCell(const PlanetSurfaceSessionState& session,
                                                                             PlanetSessionStage sessionStage);

[[nodiscard]] render::world::SpaceSkyLayout preparePlanetSurfaceFrame(PlanetSurfaceSessionState& session,
                                                                      double realSeconds);

} // namespace derivean::application
