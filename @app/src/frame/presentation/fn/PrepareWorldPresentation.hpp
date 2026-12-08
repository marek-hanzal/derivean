#pragma once


#include "frame/presentation/type/WorldPresentation.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::application::frame {

WorldPresentation prepareWorldPresentation(
    const engine::world::SimulationWorldState& worldState,
    const engine::gpu::GpuSurfaceProbeResult& activeProbe,
    float swapchainAspect
);

} // namespace derivean::application::frame
