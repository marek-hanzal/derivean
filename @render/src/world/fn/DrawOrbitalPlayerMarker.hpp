#pragma once

#include "player/type/PlayerMapPose.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::engine::world {
struct SimulationWorldState;
}
namespace derivean::render::device {
class GraphicsDevice;
}
namespace derivean::render::simulation {
class GpuSimulationEngine;
}

namespace derivean::render::world {

SDL_GPUGraphicsPipeline* acquireOrbitalPlayerMarkerPipeline(const device::GraphicsDevice& graphicsDevice);

void drawOrbitalPlayerMarker(
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUGraphicsPipeline* pipeline,
    SDL_GPUTexture* colorTexture,
    const glm::uvec2& viewportSizePixels,
    const engine::world::SimulationWorldState& worldState,
    const simulation::GpuSimulationEngine& simulation,
    const engine::player::PlayerMapPose& playerPose,
    const glm::mat4& viewProjectionMatrix,
    const glm::vec3& cameraPosition,
    const glm::vec4& globeParameters,
    std::uint32_t subdivision,
    float displayPixelScale
);

} // namespace derivean::render::world
