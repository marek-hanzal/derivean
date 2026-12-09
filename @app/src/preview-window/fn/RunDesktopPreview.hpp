#pragma once

#include "preview-window/schema/PreviewWindow.hpp"

struct SDL_Window;

namespace derivean::application {

[[nodiscard]] int runDesktopPreview(SDL_Window* mainWindow, const PreviewWindow& previewWindow);

} // namespace derivean::application
