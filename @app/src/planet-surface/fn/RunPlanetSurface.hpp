#pragma once
#include "planet-checkpoint/schema/CheckpointOptions.hpp"
#include "planet/schema/PlanetConfiguration.hpp"

#include "planet-session/schema/PlanetLaunchMode.hpp"

#include <SDL3/SDL_video.h>

namespace derivean::application {

class McpSession;

int runPlanetSurface(SDL_Window* window, PlanetLaunchMode launchMode = PlanetLaunchMode::Player,
                     McpSession* mcp = nullptr, simulation::planet::PlanetConfiguration configuration = {},
                     const simulation::planet::CheckpointOptions& checkpoint = {});

} // namespace derivean::application
