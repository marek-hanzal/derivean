#pragma once

#include "frame/presentation/fn/PrepareWorldPresentation.hpp"
#include "world/service/WorldRenderer.hpp"

#include <memory>

namespace derivean::application::test {

class OrbitalJumpPreview {
public:
    explicit OrbitalJumpPreview(const render::device::GraphicsDevice& graphicsDevice)
        : colorTarget_(nullptr, TextureRelease{graphicsDevice.deviceHandle()}),
          depthTarget_(nullptr, TextureRelease{graphicsDevice.deviceHandle()}) {
        if (!renderer_.initialize(graphicsDevice)) {
            return;
        }
        SDL_GPUTextureCreateInfo textureInfo{};
        textureInfo.type = SDL_GPU_TEXTURETYPE_2D;
        textureInfo.width = width;
        textureInfo.height = height;
        textureInfo.layer_count_or_depth = 1U;
        textureInfo.num_levels = 1U;
        textureInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;
        textureInfo.format = graphicsDevice.swapchainFormat();
        textureInfo.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
        colorTarget_.reset(SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &textureInfo));
        textureInfo.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
        textureInfo.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
        depthTarget_.reset(SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &textureInfo));
    }

    bool isReady() const noexcept {
        return colorTarget_ && depthTarget_;
    }

    bool record(
        SDL_GPUCommandBuffer* commandBuffer,
        const render::simulation::GpuSimulationEngine& simulationEngine,
        const engine::world::SimulationWorldState& worldState
    ) {
        const auto presentation = frame::prepareWorldPresentation(
            worldState, simulationEngine.latestProbeResult(), static_cast<float>(width) / height
        );
        return renderer_.drawWorld(
            commandBuffer, colorTarget_.get(), depthTarget_.get(), {width, height}, simulationEngine, worldState,
            presentation.viewProjection, presentation.cameraPosition, presentation.shadingDirection
        ) && renderer_.orbitalGlobeDepthRecorded();
    }

    void resolve(SDL_GPUCommandBuffer* commandBuffer, bool submitted) {
        renderer_.resolveHorizonSubmission(commandBuffer, submitted);
    }

private:
    struct TextureRelease {
        SDL_GPUDevice* device;
        void operator()(SDL_GPUTexture* texture) const noexcept {
            SDL_ReleaseGPUTexture(device, texture);
        }
    };

    static constexpr std::uint32_t width = 640U;
    static constexpr std::uint32_t height = 360U;
    std::unique_ptr<SDL_GPUTexture, TextureRelease> colorTarget_;
    std::unique_ptr<SDL_GPUTexture, TextureRelease> depthTarget_;
    render::world::WorldRenderer renderer_;
};

} // namespace derivean::application::test
