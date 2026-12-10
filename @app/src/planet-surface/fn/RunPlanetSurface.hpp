#pragma once

#include "planet-session/schema/PlanetLaunchMode.hpp"

#include <SDL3/SDL_video.h>

namespace derivean::application {

class McpSession;

int runPlanetSurface(SDL_Window* window, PlanetLaunchMode launchMode = PlanetLaunchMode::Player,
                     McpSession* mcp = nullptr);

} // namespace derivean::application
