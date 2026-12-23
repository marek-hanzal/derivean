#pragma once

#include "device/service/GraphicsDevice.hpp"

#include <cstdint>

namespace derivean::render::world {

enum class PlanetSurfacePipelineKind : std::uint8_t {
    Surface,
    AtmosphericSky,
    VacuumSky,
};

[[nodiscard]] SDL_GPUGraphicsPipeline* acquirePlanetSurfacePipeline(
    const device::GraphicsDevice& graphicsDevice, PlanetSurfacePipelineKind pipelineKind,
    SDL_GPUTextureFormat requestedColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID);

} // namespace derivean::render::world
