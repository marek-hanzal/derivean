#pragma once

#include "simulation/type/GpuSimulationResources.hpp"

namespace derivean::render::simulation {

// Releases all GPU pipelines, buffers, transfer buffers, and pending fences cleanly.
void releaseGpuSimulationResources(GpuSimulationResources& resources) noexcept;

} // namespace derivean::render::simulation
