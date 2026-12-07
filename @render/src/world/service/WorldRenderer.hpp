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

    // Cached 25-degree SCVT spherical cap around the active surface anchor so the 1:1 surface horizon
    // pass draws ~140k subdivided vertices (<0.3 ms) instead of the entire 40,962-cell sphere (#107).
    mutable SDL_GPUBuffer* horizonGlobeVertexBuffer_ = nullptr;
    mutable SDL_GPUTransferBuffer* horizonGlobeUploadBuffer_ = nullptr;
    mutable std::uint32_t horizonGlobeVertexCapacity_ = 0U;
    mutable std::uint32_t horizonGlobeVertexCount_ = 0U;
    mutable glm::vec3 cachedHorizonCapAnchor_{0.0f, 0.0f, 0.0f};
    mutable std::uint32_t cachedHorizonPlanetCellCount_ = 0U;
    mutable std::uint32_t cachedHorizonCapTier_ = UINT32_MAX;
    mutable glm::vec3 cachedHorizonFirstCellDirection_{0.0f, 0.0f, 0.0f};
};

} // namespace derivean::render::world
