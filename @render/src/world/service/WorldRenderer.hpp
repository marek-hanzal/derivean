#pragma once

#include "camera/type/ViewMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// RAII GPU-driven hardware renderer pulling SCVT globe geometry and frustum-culled indirect surface quads
// straight from GPU Compute storage buffers with zero CPU meshing.
class WorldRenderer {
public:
    WorldRenderer() = default;
    ~WorldRenderer();

    WorldRenderer(const WorldRenderer&) = delete;
    WorldRenderer& operator=(const WorldRenderer&) = delete;

    bool initialize(const device::GraphicsDevice& graphicsDevice);
    void shutdown() noexcept;

    void drawWorld(
        SDL_GPUCommandBuffer* commandBuffer,
        SDL_GPUTexture* colorTargetTexture,
        SDL_GPUTexture* depthTargetTexture,
        const simulation::GpuSimulationEngine& gpuSimulationEngine,
        const engine::world::SimulationWorldState& worldState,
        const glm::mat4& viewProjectionMatrix,
        const glm::vec3& cameraPositionMeters,
        const glm::vec3& shadingDirectionUnit
    ) const;

private:
    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUGraphicsPipeline* orbitalGlobePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* surfaceColumnsPipeline_ = nullptr;
    SDL_GPUComputePipeline* surfaceEmitQuadsPipeline_ = nullptr;

    SDL_GPUBuffer* visibleQuadsBuffer_ = nullptr;
    SDL_GPUBuffer* indirectDrawCommandBuffer_ = nullptr;
    SDL_GPUTransferBuffer* indirectResetTransferBuffer_ = nullptr;
};

} // namespace derivean::render::world
