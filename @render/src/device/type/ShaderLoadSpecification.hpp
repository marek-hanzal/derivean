#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <string_view>

namespace derivean::render::device {

struct ShaderLoadSpecification {
    std::string_view resourcePath;
    SDL_GPUShaderStage shaderStage = SDL_GPU_SHADERSTAGE_VERTEX;
    std::uint32_t samplerCount = 0;
    std::uint32_t uniformBufferCount = 0;
};

} // namespace derivean::render::device
