#pragma once

struct SDL_Window;

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test {

bool runGpuSmokeBenchmark(render::device::GraphicsDevice& graphicsDevice, SDL_Window* window);

} // namespace derivean::application::test
