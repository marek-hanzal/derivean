#pragma once

#include "mcp/type/McpTools.hpp"
#include "planet-session/schema/PlanetSessionStage.hpp"
#include "planet-session/schema/ProbedPlanetCell.hpp"
#include "planet-surface-astronomy/schema/SurfaceSkyObservation.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "space-sky/fn/BuildPlanetSpaceSkyLayout.hpp"

namespace derivean::application {

[[nodiscard]] SurfaceSkyObservation readPlanetSurfaceSky(const PlanetSurfaceSessionState& session);
[[nodiscard]] PlanetSessionStage resolveCurrentPlanetSessionStage(const PlanetSurfaceSessionState& session);
[[nodiscard]] ProbedPlanetCell resolveCurrentProbedPlanetCell(const PlanetSurfaceSessionState& session,
                                                              PlanetSessionStage sessionStage);

[[nodiscard]] McpTools buildPlanetSurfaceMcpTools(PlanetSurfaceSessionState& session);

[[nodiscard]] render::world::SpaceSkyLayout publishPlanetSurfaceHud(PlanetSurfaceSessionState& session,
                                                                    double realSeconds,
                                                                    float& localSurfaceTemperatureKelvinOut);

} // namespace derivean::application
