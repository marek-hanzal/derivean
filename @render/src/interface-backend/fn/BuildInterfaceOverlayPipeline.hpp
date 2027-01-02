#pragma once

#include "device/service/GraphicsDevice.hpp"

#include <RmlUi/Core/Vertex.h>
#include <SDL3/SDL_gpu.h>
#include <cstddef>

namespace derivean::render::interfaceBackend {

// Builds or retrieves the cached RmlUi premultiplied-alpha overlay pipeline for any supported swapchain format
// (SDR BGRA8/RGBA8, Apple EDR RGBA16F, or HDR10 R10G10B10A2_UNORM).
[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireInterfaceOverlayPipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat colorFormat) {
    return graphicsDevice.acquireCachedGraphicsPipeline(
        "ui/interfaceOverlay", colorFormat,
        [&graphicsDevice, colorFormat](SDL_GPUDevice* gpuDevice) -> SDL_GPUGraphicsPipeline* {
            SDL_GPUShader* vertexShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
                .resourcePath = "shader/ui/InterfaceOverlay.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                .samplerCount = 0U,
                .storageBufferCount = 0U,
                .uniformBufferCount = 1U,
            });
            SDL_GPUShader* fragmentShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
                .resourcePath = "shader/ui/InterfaceOverlay.frag",
                .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                .samplerCount = 1U,
                .storageBufferCount = 0U,
                .uniformBufferCount = 1U,
            });
            if (vertexShader == nullptr || fragmentShader == nullptr) {
                if (vertexShader != nullptr) {
                    SDL_ReleaseGPUShader(gpuDevice, vertexShader);
                }
                if (fragmentShader != nullptr) {
                    SDL_ReleaseGPUShader(gpuDevice, fragmentShader);
                }
                return nullptr;
            }

            SDL_GPUVertexBufferDescription vertexBufferDescription{};
            vertexBufferDescription.slot = 0;
            vertexBufferDescription.pitch = sizeof(Rml::Vertex);
            vertexBufferDescription.input_rate = SDL_GPU_VERTEXINPUTRATE_VERTEX;

            SDL_GPUVertexAttribute attributes[3]{};
            attributes[0] = {0, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT2,
                             static_cast<Uint32>(offsetof(Rml::Vertex, position))};
            attributes[1] = {1, 0, SDL_GPU_VERTEXELEMENTFORMAT_UBYTE4_NORM,
                             static_cast<Uint32>(offsetof(Rml::Vertex, colour))};
            attributes[2] = {2, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT2,
                             static_cast<Uint32>(offsetof(Rml::Vertex, tex_coord))};

            SDL_GPUColorTargetDescription colorTarget{};
            colorTarget.format = colorFormat;
            colorTarget.blend_state.enable_blend = true;
            colorTarget.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
            colorTarget.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
            colorTarget.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
            colorTarget.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
            colorTarget.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
            colorTarget.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

            SDL_GPUGraphicsPipelineCreateInfo pipelineCreateDescription{};
            pipelineCreateDescription.vertex_shader = vertexShader;
            pipelineCreateDescription.fragment_shader = fragmentShader;
            pipelineCreateDescription.vertex_input_state.vertex_buffer_descriptions = &vertexBufferDescription;
            pipelineCreateDescription.vertex_input_state.num_vertex_buffers = 1;
            pipelineCreateDescription.vertex_input_state.vertex_attributes = attributes;
            pipelineCreateDescription.vertex_input_state.num_vertex_attributes = 3;
            pipelineCreateDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipelineCreateDescription.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
            pipelineCreateDescription.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
            pipelineCreateDescription.target_info.color_target_descriptions = &colorTarget;
            pipelineCreateDescription.target_info.num_color_targets = 1;
            pipelineCreateDescription.target_info.has_depth_stencil_target = false;

            SDL_GPUGraphicsPipeline* pipeline = SDL_CreateGPUGraphicsPipeline(gpuDevice, &pipelineCreateDescription);
            SDL_ReleaseGPUShader(gpuDevice, vertexShader);
            SDL_ReleaseGPUShader(gpuDevice, fragmentShader);
            return pipeline;
        });
}

} // namespace derivean::render::interfaceBackend
