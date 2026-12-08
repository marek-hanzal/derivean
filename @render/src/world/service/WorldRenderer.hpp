#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <glm/mat4x4.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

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

private:
    void acquireWorldGraphicsPipelines(
        const device::GraphicsDevice& graphicsDevice
    );

    bool recordOrbitalGlobe(
        SDL_GPUCommandBuffer* commandBuffer,
        const simulation::GpuSimulationEngine& gpuSimulationEngine,
        const engine::world::SimulationWorldState& worldState,
        SDL_GPURenderPass* renderPass,
        const glm::mat4& viewProjectionMatrix,
        const glm::vec4& orbitalGlobeParameters
    ) const;

    bool recordWorldColor(
        SDL_GPUCommandBuffer* commandBuffer,
        const simulation::GpuSimulationEngine& gpuSimulationEngine,
        const engine::world::SimulationWorldState& worldState,
        const SDL_GPUColorTargetInfo& colorTarget,
        SDL_GPUTexture* depthTargetTexture,
        const WorldRenderView& view,
        const WorldFrameLighting& lighting
    ) const;

    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUGraphicsPipeline* orbitalGlobePipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* skyDomePipeline_ = nullptr;
    mutable bool orbitalGlobeDepthRecorded_ = false;
};

} // namespace derivean::render::world
