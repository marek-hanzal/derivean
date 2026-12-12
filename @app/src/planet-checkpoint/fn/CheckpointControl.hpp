#pragma once
#include <nlohmann/json.hpp>

namespace derivean::application {
struct PlanetSurfaceSessionState;
[[nodiscard]] const char* requestCheckpoint(PlanetSurfaceSessionState& session, const nlohmann::json& arguments);
void pollCheckpoint(PlanetSurfaceSessionState& session, bool wait = false);
[[nodiscard]] nlohmann::json checkpointStatus(const PlanetSurfaceSessionState& session);
} // namespace derivean::application
