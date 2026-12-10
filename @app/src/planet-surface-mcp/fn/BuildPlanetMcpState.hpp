#pragma once

#include "planet-surface-mcp/schema/PlanetMcpStateInput.hpp"

#include <nlohmann/json_fwd.hpp>

namespace derivean::application {

[[nodiscard]] nlohmann::json buildPlanetMcpState(const PlanetMcpStateInput& input);

} // namespace derivean::application
