#pragma once

#include <SDL3/SDL_video.h>

namespace derivean::application {

class McpSession;

int runFreeSurfaceLab(SDL_Window* window, McpSession* mcp = nullptr);

} // namespace derivean::application
