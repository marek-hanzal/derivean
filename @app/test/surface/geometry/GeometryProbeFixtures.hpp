#pragma once

#include "DispatchGeometryProbes.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::application::test {

bool verifySphereSurfaceMetric(
    const render::device::GraphicsDevice& graphicsDevice, SDL_GPUBuffer* topology, const char* shaderPath
);
bool verifySphereSurfaceSeamProjection(
    const render::device::GraphicsDevice& graphicsDevice, SDL_GPUBuffer* topology, const char* shaderPath
);
bool verifyPlanetDelaunayWeights(
    const engine::world::SimulationWorldState& world, const render::device::GraphicsDevice& graphicsDevice,
    SDL_GPUBuffer* topology, const char* shaderPath
);

} // namespace derivean::application::test
