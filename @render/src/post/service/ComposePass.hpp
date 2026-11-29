#pragma once

#include "gpu/type/GpuContext.hpp"
#include "sky/type/GpuUniforms.hpp"

namespace derivean::render {

// Fullscreen post-processing pass: HDR16F + Depth -> human-eye solar glare & squint & afterimages -> AgX -> sRGB swapchain.
class ComposePass {
public:
    bool init(GpuContext& gpu);
    void destroy(SDL_GPUDevice* device);

    void draw(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* swapchain, const GpuContext& gpu,
              SDL_GPUTexture* resolvedClouds, const ComposeUniforms& uniforms);

private:
    SDL_GPUGraphicsPipeline* pipeline_{};
};

} // namespace derivean::render
