#pragma once

#include "mcp/schema/McpToolCallOutcome.hpp"
#include "planet-cell-mcp/schema/PlanetCellLookupRequest.hpp"
#include "planet-cell-mcp/schema/PlanetCellMcpContext.hpp"

namespace derivean::application {

[[nodiscard]] McpToolCallOutcome readPlanetCellMcp(const PlanetCellMcpContext& context,
                                                   const PlanetCellLookupRequest& lookup);

} // namespace derivean::application
