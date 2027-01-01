#pragma once

#include "device/schema/ShaderLoadSpecification.hpp"
#include "resource/schema/EmbeddedComputePipelineSpecification.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::device {

#if defined(__APPLE__)
inline constexpr SDL_GPUShaderFormat embeddedGpuShaderFormat = SDL_GPU_SHADERFORMAT_METALLIB;
#else
inline constexpr SDL_GPUShaderFormat embeddedGpuShaderFormat = SDL_GPU_SHADERFORMAT_DXIL;
#endif

[[nodiscard]] SDL_GPUShader* createEmbeddedGraphicsShader(SDL_GPUDevice* gpuDevice,
                                                          const ShaderLoadSpecification& specification) noexcept;

[[nodiscard]] SDL_GPUComputePipeline* createEmbeddedGpuComputePipeline(
    SDL_GPUDevice* gpuDevice, const terrain::EmbeddedComputePipelineSpecification& specification) noexcept;

} // namespace derivean::render::device
