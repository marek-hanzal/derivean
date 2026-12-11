#pragma once
#include "mcp/schema/McpToolCallOutcome.hpp"
#include "planet-view/schema/PlanetView.hpp"

namespace derivean::application {
struct PlanetSurfaceSessionState;

[[nodiscard]] nlohmann::json planetViewProperties();
[[nodiscard]] nlohmann::json describePlanetView(const PlanetView& view);
[[nodiscard]] McpToolCallOutcome setPlanetViewMcp(PlanetSurfaceSessionState& session, const nlohmann::json& arguments);

} // namespace derivean::application
