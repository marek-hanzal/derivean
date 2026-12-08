#pragma once

#include "camera/type/ViewMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "horizon/type/HorizonSeamPatchCache.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "shadow/type/ShadowFragmentUniforms.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// RAII GPU-driven hardware renderer pulling SCVT globe geometry, 4-cascade curved-horizon CSM
// terrain shadow maps, and frustum-culled indirect surface quads straight from GPU storage buffers.
struct ShadowCascadeDrawPlan;
struct WorldFrameLighting;
struct WorldRenderView;
struct WorldFragmentUniforms;

class WorldRenderer {
public:
    WorldRenderer() = default;
    ~WorldRenderer();

    WorldRenderer(const WorldRenderer&) = delete;
    WorldRenderer& operator=(const WorldRenderer&) = delete;

    bool initialize(const device::GraphicsDevice& graphicsDevice);
    void shutdown() noexcept;

    // The last draw recorded a 3D orbital globe in the supplied depth target.
    bool orbitalGlobeDepthRecorded() const noexcept { return orbitalGlobeDepthRecorded_; }

    // True when the color target is ready to load, including the clear-only frame without a depth attachment.
    bool drawWorld(
        SDL_GPUCommandBuffer* commandBuffer,
        SDL_GPUTexture* colorTargetTexture,
        SDL_GPUTexture* depthTargetTexture,
        const glm::uvec2& viewportSizePixels,
        const simulation::GpuSimulationEngine& gpuSimulationEngine,
        const engine::world::SimulationWorldState& worldState,
        const glm::mat4& viewProjectionMatrix,
        const glm::vec3& cameraPositionMeters,
        const glm::vec3& shadingDirectionUnit,
        float displayPixelScale = 1.0f
    ) const;

    // Resolve recorded horizon uploads when the caller submits or cancels the draw's command buffer.
    void resolveHorizonSubmission(SDL_GPUCommandBuffer* commandBuffer, bool submitted) const noexcept;

private:
    void acquireWorldGraphicsPipelines(
        const device::GraphicsDevice& graphicsDevice
    );

    void resetIndirectQuadDraw(
        SDL_GPUCopyPass* copyPass
    ) const;

    void recordHorizonGeometry(
        SDL_GPUCommandBuffer* commandBuffer,
        const simulation::GpuSimulationEngine& gpuSimulationEngine,
        const engine::world::SimulationWorldState& worldState,
        SDL_GPUCopyPass* resetPass,
        std::uint32_t targetHorizonTier,
        bool drawLocalSurfaceDomains,
        bool hasPendingSurfaceShift
    ) const;

    bool emitSurfaceQuads(
        SDL_GPUCommandBuffer* commandBuffer,
        const simulation::GpuSimulationEngine& gpuSimulationEngine,
        const engine::world::SimulationWorldState& worldState,
        SDL_GPUBuffer* materialTableBuffer,
        const glm::uvec4& rigidSurfaceMaterialSlots,
        const glm::vec3& residentSurfaceCameraPositionMeters,
        const glm::mat4& drawViewProjectionMatrix,
        const glm::vec4& shadowLightDirectionAndMode,
        std::uint32_t domainCount
    ) const;

    bool recordWorldShadows(
        SDL_GPUCommandBuffer* commandBuffer,
        const simulation::GpuSimulationEngine& gpuSimulationEngine,
        const ShadowCascadeDrawPlan& shadowPlan
    ) const;

    bool recordOrbitalGlobe(
        SDL_GPUCommandBuffer* commandBuffer,
        const simulation::GpuSimulationEngine& gpuSimulationEngine,
        const engine::world::SimulationWorldState& worldState,
        SDL_GPURenderPass* renderPass,
        SDL_GPUBuffer* materialTableBuffer,
        const glm::mat4& viewProjectionMatrix,
        const glm::vec4& orbitalGlobeParameters
    ) const;

    void recordHorizonColor(
        SDL_GPUCommandBuffer* commandBuffer,
        const simulation::GpuSimulationEngine& gpuSimulationEngine,
        const engine::world::SimulationWorldState& worldState,
        SDL_GPURenderPass* renderPass,
        SDL_GPUBuffer* materialTableBuffer,
        const WorldRenderView& view,
        const WorldFragmentUniforms& fragmentUniforms
    ) const;

    bool recordWorldColor(
        SDL_GPUCommandBuffer* commandBuffer,
        const simulation::GpuSimulationEngine& gpuSimulationEngine,
        const engine::world::SimulationWorldState& worldState,
        const SDL_GPUColorTargetInfo& colorTarget,
        SDL_GPUTexture* depthTargetTexture,
        SDL_GPUBuffer* materialTableBuffer,
        const WorldRenderView& view,
        const ShadowCascadeDrawPlan& shadowPlan,
        const WorldFrameLighting& lighting
    ) const;

    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUGraphicsPipeline* orbitalGlobePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* orbitalPlayerMarkerPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* surfaceColumnsPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* surfaceShadowPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* surfaceQuadShadowPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* skyDomePipeline_ = nullptr;
    SDL_GPUComputePipeline* surfaceEmitQuadsPipeline_ = nullptr;
    SDL_GPUComputePipeline* surfaceFinalizeQuadDrawPipeline_ = nullptr;

    std::array<SDL_GPUTexture*, kShadowCascadeCount> shadowMapTextures_{};
    SDL_GPUSampler* shadowNearestClampSampler_ = nullptr;

    SDL_GPUBuffer* visibleQuadsBuffer_ = nullptr;
    SDL_GPUBuffer* indirectDrawCommandBuffer_ = nullptr;
    SDL_GPUTransferBuffer* indirectResetTransferBuffer_ = nullptr;
    SDL_GPUBuffer* cameraSubmergenceBuffer_ = nullptr;
    SDL_GPUTransferBuffer* cameraSubmergenceResetTransferBuffer_ = nullptr;

    // Cached adaptive SCVT spherical caps around the active surface anchor (#107, #108):
    // - nearHorizonGlobeVertexBuffer_: <=3.1 deg collar subdivided N=48 (<=0.13 m chord sagitta) around D3.
    // - horizonGlobeVertexBuffer_: outer 25/55/360 deg sphere cap (N=4 / N=2 / N=1).
    // - horizonSeamPatchBuffer_: 48 closest live Delaunay triangles for exact D3 outer-ring morphing.
    mutable bool orbitalGlobeDepthRecorded_ = false;
    mutable SDL_GPUCommandBuffer* horizonUploadCommandBuffer_ = nullptr;
    mutable SDL_GPUBuffer* horizonGlobeVertexBuffer_ = nullptr;
    mutable SDL_GPUTransferBuffer* horizonGlobeUploadBuffer_ = nullptr;
    mutable std::uint32_t horizonGlobeVertexCapacity_ = 0U;
    mutable std::uint32_t horizonGlobeVertexCount_ = 0U;
    mutable SDL_GPUBuffer* nearHorizonGlobeVertexBuffer_ = nullptr;
    mutable SDL_GPUTransferBuffer* nearHorizonGlobeUploadBuffer_ = nullptr;
    mutable std::uint32_t nearHorizonGlobeVertexCapacity_ = 0U;
    mutable std::uint32_t nearHorizonGlobeVertexCount_ = 0U;
    SDL_GPUBuffer* horizonSeamPatchBuffer_ = nullptr;
    SDL_GPUTransferBuffer* horizonSeamPatchUploadBuffer_ = nullptr;
    mutable horizon::HorizonSeamPatchCache horizonSeamPatchCache_{};
    mutable glm::vec3 cachedHorizonCapAnchor_{0.0f, 0.0f, 0.0f};
    mutable glm::vec3 cachedNearHorizonCapAnchor_{0.0f, 0.0f, 0.0f};
    mutable std::uint32_t cachedHorizonPlanetCellCount_ = 0U;
    mutable std::uint32_t cachedHorizonCapTier_ = UINT32_MAX;
    mutable glm::vec3 cachedHorizonFirstCellDirection_{0.0f, 0.0f, 0.0f};
};

} // namespace derivean::render::world
