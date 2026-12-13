#pragma once

#include "surface-motion/schema/TimedSurfaceMotion.hpp"

namespace derivean::application {
struct PlanetSurfaceSessionState;

// One stopped player owns the entire interval, including the release at the committed endpoint.
[[nodiscard]] const char* stepPlayer(PlanetSurfaceSessionState& session,
                                     const engine::surfaceExplorer::TimedSurfaceMotion& command, double seconds);

} // namespace derivean::application
