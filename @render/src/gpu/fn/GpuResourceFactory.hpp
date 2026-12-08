#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::render::simulation {

// Compiles/loads all simulation compute pipelines, allocates ping-pong VRAM storage buffers and
// upload/download transfer buffers, and uploads initial material table and planet state.
bool initializeGpuSimulationResources(
    const device::GraphicsDevice& graphicsDevice,
    const engine::world::SimulationWorldState& worldState,
    GpuSimulationResources& resources
);

} // namespace derivean::render::simulation
