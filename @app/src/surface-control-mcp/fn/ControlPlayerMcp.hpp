#pragma once

#include <nlohmann/json_fwd.hpp>

namespace derivean::application {
struct PlanetSurfaceSessionState;

[[nodiscard]] nlohmann::json playerControlProperties();
[[nodiscard]] const char* controlPlayerMcp(PlanetSurfaceSessionState& session, const nlohmann::json& arguments);

} // namespace derivean::application
