#pragma once

#include "planet/type/PlanetConfiguration.hpp"
#include "simulation/type/GpuSimulationResources.hpp"

namespace derivean::render::simulation {

// Prepares the cached coefficients and returns the exact number of GPU diffusion passes for this step.
std::uint32_t preparePlanetMantleDiffusionStages(
    GpuSimulationResources& resources,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    double stepDeltaSeconds
) noexcept;

bool dispatchPlanetMantleDiffusionChebyshevIfNeeded(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    double stepDeltaSeconds
) noexcept;

} // namespace derivean::render::simulation
