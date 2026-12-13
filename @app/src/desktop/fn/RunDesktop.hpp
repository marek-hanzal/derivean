#pragma once

struct SDL_Window;

namespace derivean::application {
class McpSession;

[[nodiscard]] int runDesktop(SDL_Window* window, bool inspect, McpSession* connection);
} // namespace derivean::application
