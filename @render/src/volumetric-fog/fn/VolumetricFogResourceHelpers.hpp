#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "unified-memory/service/UnifiedMemoryUploadRing.hpp"
#include "volumetric-fog/constant/VolumetricFogConstants.hpp"
#include "volumetric-fog/schema/VolumetricFogLocalLight.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <span>

namespace derivean::render::volumetricFog {

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireVolumetricFogApplyPipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat colorTargetFormat) {
    const SDL_GPUTextureFormat resolvedFormat =
        colorTargetFormat != SDL_GPU_TEXTUREFORMAT_INVALID ? colorTargetFormat : graphicsDevice.swapchainFormat();
    return graphicsDevice.acquireCachedGraphicsPipeline(
        volumetricFogApplyPipelineCacheIdentifier, resolvedFormat,
        [&graphicsDevice, resolvedFormat](SDL_GPUDevice* deviceHandle) -> SDL_GPUGraphicsPipeline* {
            const auto releaseShader = [deviceHandle](SDL_GPUShader* shaderHandle) {
                SDL_ReleaseGPUShader(deviceHandle, shaderHandle);
            };
            constexpr device::ShaderLoadSpecification vertexSpecification{
                .resourcePath = "shader/filmic-post-process/FullscreenTriangle.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
            };
            constexpr device::ShaderLoadSpecification fragmentSpecification{
                .resourcePath = "shader/volumetric-fog/ApplyVolumetricFog.frag",
                .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                .samplerCount = 2U,
                .uniformBufferCount = 1U,
            };
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
                graphicsDevice.createEmbeddedShader(vertexSpecification), releaseShader);
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
                graphicsDevice.createEmbeddedShader(fragmentSpecification), releaseShader);
            if (!vertexShader || !fragmentShader) {
                return nullptr;
            }
            // Exact linear radiative-transfer hardware blend:
            //   destinationColor = sourceColor (inScatter * exposure) + sourceAlpha (transmittance) * destinationColor.
            SDL_GPUColorTargetDescription colorTargetDescription{};
            colorTargetDescription.format = resolvedFormat;
            colorTargetDescription.blend_state.enable_blend = true;
            colorTargetDescription.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
            colorTargetDescription.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_SRC_ALPHA;
            colorTargetDescription.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
            colorTargetDescription.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ZERO;
            colorTargetDescription.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
            colorTargetDescription.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

            SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
            pipelineDescription.vertex_shader = vertexShader.get();
            pipelineDescription.fragment_shader = fragmentShader.get();
            pipelineDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipelineDescription.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
            pipelineDescription.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
            pipelineDescription.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
            pipelineDescription.target_info.num_color_targets = 1U;
            pipelineDescription.target_info.color_target_descriptions = &colorTargetDescription;
            pipelineDescription.target_info.has_depth_stencil_target = false;
            return SDL_CreateGPUGraphicsPipeline(deviceHandle, &pipelineDescription);
        });
}

namespace detail {

[[nodiscard]] inline SDL_GPUTexture* createVolumetricFogTexture3d(SDL_GPUDevice* device, SDL_GPUTextureFormat format,
                                                                  SDL_GPUTextureUsageFlags usageFlags,
                                                                  std::uint32_t widthTexels, std::uint32_t heightTexels,
                                                                  std::uint32_t depthSlices) noexcept {
    const SDL_GPUTextureCreateInfo textureDescription{
        .type = SDL_GPU_TEXTURETYPE_3D,
        .format = format,
        .usage = usageFlags,
        .width = widthTexels,
        .height = heightTexels,
        .layer_count_or_depth = depthSlices,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(device, &textureDescription);
}

[[nodiscard]] inline bool queueTexture3dUploadBytes(unifiedMemory::UnifiedMemoryUploadBatch& uploadBatch,
                                                    SDL_GPUTexture* targetTexture, std::uint32_t widthTexels,
                                                    std::uint32_t heightTexels, std::uint32_t depthSlices,
                                                    const void* sourceData, std::uint32_t byteCount) noexcept {
    if (!uploadBatch.isActive() || targetTexture == nullptr || sourceData == nullptr || byteCount == 0U) {
        return false;
    }
    void* destinationPointer = uploadBatch.reserveTextureUpload(targetTexture, widthTexels, heightTexels, depthSlices,
                                                                byteCount, 0U, 0U, widthTexels, heightTexels, false);
    if (destinationPointer == nullptr) {
        return false;
    }
    std::memcpy(destinationPointer, sourceData, byteCount);
    return true;
}

inline constexpr std::array<std::uint16_t, 4U> identityFroxelHalf4Texel{0U, 0U, 0U, 0x3C00U};
inline constexpr std::uint32_t fallbackZeroStorageBufferByteSize = 512U;

} // namespace detail

} // namespace derivean::render::volumetricFog
