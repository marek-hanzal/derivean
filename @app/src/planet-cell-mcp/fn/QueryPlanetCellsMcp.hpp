#pragma once

#include "mcp/schema/McpToolCallOutcome.hpp"
#include "planet-cell-mcp/schema/PlanetCellMcpContext.hpp"
#include "planet-cell-mcp/schema/PlanetCellQueryRequest.hpp"

namespace derivean::application {

[[nodiscard]] McpToolCallOutcome queryPlanetCellsMcp(const PlanetCellMcpContext& context,
                                                     const PlanetCellQueryRequest& request);

} // namespace derivean::application
