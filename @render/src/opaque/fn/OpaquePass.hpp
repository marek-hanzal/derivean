#pragma once
#include "device/schema/ShaderLoadSpecification.hpp"
#include <SDL3/SDL_gpu.h>

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render {
enum class DepthOrder { nearAtZero, nearAtOne, strictNearAtOne };
enum class OpaqueOutput { colorAndDepth, colorWithOwner, nativeColor, linearCoverage, colorOnly };

[[nodiscard]] SDL_GPUGraphicsPipeline* createOpaquePipeline(const device::GraphicsDevice& graphics,
                                                            const device::ShaderLoadSpecification& vertexShader,
                                                            const device::ShaderLoadSpecification& fragmentShader,
                                                            SDL_GPUVertexInputState vertexInput,
                                                            DepthOrder depthOrder = DepthOrder::nearAtZero,
                                                            OpaqueOutput output = OpaqueOutput::colorAndDepth);

[[nodiscard]] SDL_GPURenderPass* beginOpaquePass(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                                                 SDL_GPUTexture* depthTarget,
                                                 DepthOrder depthOrder = DepthOrder::nearAtZero,
                                                 SDL_GPUTexture* owner = nullptr,
                                                 SDL_GPULoadOp colorLoad = SDL_GPU_LOADOP_LOAD);

void setOpaqueViewport(SDL_GPURenderPass* pass, SDL_Rect rectangle);
} // namespace derivean::render
