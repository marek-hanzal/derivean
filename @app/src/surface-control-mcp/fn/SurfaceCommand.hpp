#pragma once

#include "world-vector/schema/Vector3Double.hpp"

#include <nlohmann/json_fwd.hpp>

namespace derivean::engine::surfaceExplorer {
struct SurfaceExplorer;
}

namespace derivean::application {
struct PlanetSurfaceSessionState;

[[nodiscard]] nlohmann::json surfaceCommandProperties();
[[nodiscard]] const char* checkSurfaceCommand(const PlanetSurfaceSessionState& session,
                                              const nlohmann::json& arguments);
void aimSurfaceCamera(engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                      const world::Vector3Double& direction, const nlohmann::json& arguments);

} // namespace derivean::application
