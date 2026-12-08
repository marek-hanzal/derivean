#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSimulationResources.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::render::simulation {

// Creates the 3 SCVT atmospheric tracer compute pipelines, triple-buffered state storage,
// transient edge-flux/limiter work buffers, and upload/download transfer buffers (#385).
bool createPlanetAtmosphereTracerResources(
    const device::GraphicsDevice& graphicsDevice,
    const engine::world::SimulationWorldState& worldState,
    GpuSimulationResources& resources
);

} // namespace derivean::render::simulation
