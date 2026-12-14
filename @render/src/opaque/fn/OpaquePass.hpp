#pragma once
#include "device/schema/ShaderLoadSpecification.hpp"
#include <SDL3/SDL_gpu.h>

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render {
[[nodiscard]] SDL_GPUGraphicsPipeline* createOpaquePipeline(const device::GraphicsDevice& graphics,
                                                            const device::ShaderLoadSpecification& vertexShader,
                                                            const device::ShaderLoadSpecification& fragmentShader,
                                                            SDL_GPUVertexInputState vertexInput);

[[nodiscard]] SDL_GPURenderPass* beginOpaquePass(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                                                 SDL_GPUTexture* depthTarget);

void setOpaqueViewport(SDL_GPURenderPass* pass, SDL_Rect rectangle);
} // namespace derivean::render
