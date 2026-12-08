#pragma once

#include <SDL3/SDL_gpu.h>

namespace derivean::engine::world { struct SimulationWorldState; }
namespace derivean::render::simulation { class GpuSimulationEngine; }

namespace derivean::application::test {

bool coolSurfaceForLightingFixture(
    SDL_GPUDevice* gpuDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState
);

} // namespace derivean::application::test
