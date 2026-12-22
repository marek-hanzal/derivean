#include "planet-surface/fn/AcquirePlanetSurfacePipeline.hpp"

#include <memory>

namespace derivean::render::world {

SDL_GPUGraphicsPipeline* acquirePlanetSurfacePipeline(const device::GraphicsDevice& graphicsDevice, bool sky,
                                                      SDL_GPUTextureFormat requestedColorFormat) {
    const auto colorFormat =
        requestedColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID ? requestedColorFormat : graphicsDevice.swapchainFormat();
    return graphicsDevice.acquireCachedGraphicsPipeline(
        sky ? "planet-surface-sky" : "planet-surface", colorFormat, [&, colorFormat, sky](SDL_GPUDevice* gpuDevice) {
            const auto release = [gpuDevice](SDL_GPUShader* shader) {
                SDL_ReleaseGPUShader(gpuDevice, shader);
            };
            const std::unique_ptr<SDL_GPUShader, decltype(release)> vertex(
                graphicsDevice.createEmbeddedShader({
                    .resourcePath = sky ? "shader/planet-surface/PlanetSurfaceSky.vert"
                                        : "shader/planet-surface/PlanetSurface.vert",
                    .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                    .storageBufferCount = sky ? 0U : 1U,
                    .uniformBufferCount = 1U,
                }),
                release);
            const std::unique_ptr<SDL_GPUShader, decltype(release)> fragment(
                graphicsDevice.createEmbeddedShader({
                    .resourcePath = sky ? "shader/planet-surface/PlanetSurfaceSky.frag"
                                        : "shader/planet-surface/PlanetSurface.frag",
                    .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                    .samplerCount = sky ? 5U : 3U,
                    .uniformBufferCount = 1U,
                }),
                release);
            if (!vertex || !fragment) {
                return static_cast<SDL_GPUGraphicsPipeline*>(nullptr);
            }

            const SDL_GPUColorTargetDescription colorTarget{.format = colorFormat};
            SDL_GPUGraphicsPipelineCreateInfo pipeline{};
            pipeline.vertex_shader = vertex.get();
            pipeline.fragment_shader = fragment.get();
            pipeline.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipeline.target_info.color_target_descriptions = &colorTarget;
            pipeline.target_info.num_color_targets = 1U;
            pipeline.target_info.has_depth_stencil_target = true;
            pipeline.target_info.depth_stencil_format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
            pipeline.depth_stencil_state.enable_depth_test = true;
            pipeline.depth_stencil_state.enable_depth_write = !sky;
            pipeline.depth_stencil_state.compare_op =
                sky ? SDL_GPU_COMPAREOP_GREATER_OR_EQUAL : SDL_GPU_COMPAREOP_GREATER;
            return SDL_CreateGPUGraphicsPipeline(gpuDevice, &pipeline);
        });
}

} // namespace derivean::render::world
