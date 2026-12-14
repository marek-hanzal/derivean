#include "opaque/fn/OpaquePass.hpp"

#include "device/service/GraphicsDevice.hpp"
#include <memory>

namespace derivean::render {
SDL_GPUGraphicsPipeline* createOpaquePipeline(const device::GraphicsDevice& graphics,
                                              const device::ShaderLoadSpecification& vertexShader,
                                              const device::ShaderLoadSpecification& fragmentShader,
                                              SDL_GPUVertexInputState vertexInput, DepthOrder depthOrder,
                                              OpaqueOutput output) {
    auto* handle = graphics.deviceHandle();
    const auto release = [handle](SDL_GPUShader* shader) {
        SDL_ReleaseGPUShader(handle, shader);
    };
    using Shader = std::unique_ptr<SDL_GPUShader, decltype(release)>;
    const Shader vertex(graphics.createEmbeddedShader(vertexShader), release);
    const Shader fragment(graphics.createEmbeddedShader(fragmentShader), release);
    if (!vertex || !fragment) {
        return nullptr;
    }
    SDL_GPUColorTargetDescription color{};
    color.format = graphics.swapchainFormat();
    SDL_GPUGraphicsPipelineCreateInfo description{};
    description.vertex_shader = vertex.get();
    description.fragment_shader = fragment.get();
    description.vertex_input_state = vertexInput;
    description.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    description.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    description.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    description.rasterizer_state.enable_depth_clip = true;
    description.depth_stencil_state.enable_depth_test = true;
    description.depth_stencil_state.enable_depth_write = true;
    description.depth_stencil_state.compare_op =
        depthOrder == DepthOrder::nearAtOne ? SDL_GPU_COMPAREOP_GREATER_OR_EQUAL : SDL_GPU_COMPAREOP_LESS_OR_EQUAL;
    if (output == OpaqueOutput::colorAndDepth) {
        description.target_info.color_target_descriptions = &color;
        description.target_info.num_color_targets = 1;
    }
    description.target_info.has_depth_stencil_target = true;
    description.target_info.depth_stencil_format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    return SDL_CreateGPUGraphicsPipeline(handle, &description);
}

SDL_GPURenderPass* beginOpaquePass(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image, SDL_GPUTexture* depthTarget,
                                   DepthOrder depthOrder) {
    SDL_GPUColorTargetInfo color{};
    color.texture = image;
    color.load_op = SDL_GPU_LOADOP_LOAD;
    color.store_op = SDL_GPU_STOREOP_STORE;
    SDL_GPUDepthStencilTargetInfo depth{};
    depth.texture = depthTarget;
    depth.clear_depth = depthOrder == DepthOrder::nearAtOne ? 0 : 1;
    depth.load_op = SDL_GPU_LOADOP_CLEAR;
    depth.store_op = depthOrder == DepthOrder::nearAtOne ? SDL_GPU_STOREOP_STORE : SDL_GPU_STOREOP_DONT_CARE;
    return SDL_BeginGPURenderPass(commands, image ? &color : nullptr, image ? 1 : 0, &depth);
}

void setOpaqueViewport(SDL_GPURenderPass* pass, SDL_Rect rectangle) {
    const SDL_GPUViewport viewport{static_cast<float>(rectangle.x),
                                   static_cast<float>(rectangle.y),
                                   static_cast<float>(rectangle.w),
                                   static_cast<float>(rectangle.h),
                                   0,
                                   1};
    SDL_SetGPUViewport(pass, &viewport);
    SDL_SetGPUScissor(pass, &rectangle);
}
} // namespace derivean::render
