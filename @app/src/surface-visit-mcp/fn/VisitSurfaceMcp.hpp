#pragma once

#include <nlohmann/json_fwd.hpp>

namespace derivean::application {
struct PlanetSurfaceSessionState;

[[nodiscard]] nlohmann::json surfaceVisitProperties();
[[nodiscard]] const char* visitSurfaceMcp(PlanetSurfaceSessionState& session, const nlohmann::json& arguments);

} // namespace derivean::application
