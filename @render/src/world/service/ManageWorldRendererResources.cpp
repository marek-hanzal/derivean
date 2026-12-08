#include "world/service/WorldRenderer.hpp"

#include <cstdio>

namespace derivean::render::world {

WorldRenderer::~WorldRenderer() {
    shutdown();
}

bool WorldRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    gpuDevice_ = graphicsDevice.deviceHandle();
    if (gpuDevice_ == nullptr) {
        return false;
    }
    acquireWorldGraphicsPipelines(graphicsDevice);
    if (orbitalGlobePipeline_ == nullptr || skyDomePipeline_ == nullptr) {
        std::fprintf(stderr, "[render] Could not initialize the globe and sky pipelines: %s\n", SDL_GetError());
        shutdown();
        return false;
    }
    return true;
}

void WorldRenderer::shutdown() noexcept {
    // GraphicsDevice owns the pipelines.
    gpuDevice_ = nullptr;
    orbitalGlobePipeline_ = nullptr;
    skyDomePipeline_ = nullptr;
    orbitalGlobeDepthRecorded_ = false;
}

} // namespace derivean::render::world
