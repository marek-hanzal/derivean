#pragma once

#include "mcp/type/McpTools.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"

namespace derivean::application {

[[nodiscard]] McpTools buildPlanetSurfaceMcpTools(PlanetSurfaceSessionState& session);

} // namespace derivean::application
