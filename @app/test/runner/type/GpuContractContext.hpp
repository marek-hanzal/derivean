#pragma once

struct SDL_Window;

namespace derivean::render::device { class GraphicsDevice; }
namespace derivean::render::simulation { class GpuSimulationEngine; }

namespace derivean::application::test {

struct GpuContractContext {
    render::device::GraphicsDevice& graphicsDevice;
    SDL_Window* window;
    render::simulation::GpuSimulationEngine* benchmarkSimulation = nullptr;
};

} // namespace derivean::application::test
