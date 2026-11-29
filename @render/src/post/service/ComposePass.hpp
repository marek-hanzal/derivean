#pragma once

#include "gpu/type/GpuContext.hpp"
#include "sky/type/GpuUniforms.hpp"

namespace derivean::render {

// Fullscreen post-processing passes: underwater optics (`Underwater.frag`) + GTAO/clouds/fog/glare/AgX (`Compose.frag`).
class ComposePass {
public:
    bool init(GpuContext& gpu);
    void destroy(SDL_GPUDevice* device);

    // Renders physical underwater optics, 3D curved waterline, god-rays, caustics & dive/emerge blur from bedColor -> hdrColor.
    void drawUnderwater(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                        const UnderwaterUniforms& uw, const SkyUniforms& sky,
                        const WaveUniforms& wave, const ShadowFragUniforms& shadow);

    void draw(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* swapchain, const GpuContext& gpu,
              SDL_GPUTexture* resolvedClouds, const ComposeUniforms& uniforms);

private:
    SDL_GPUGraphicsPipeline* pipeline_{};
    SDL_GPUGraphicsPipeline* underwaterPipeline_{};
};

} // namespace derivean::render
