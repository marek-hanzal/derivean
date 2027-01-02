#pragma once

#include "render-graph/constant/RenderGraphConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <string_view>

namespace derivean::render::renderGraph {

// Logical declaration of an intra-frame 2D GPU texture tracked by the Frostbite-style FrameGraph aliasing compiler.
struct TransientTextureDescriptor {
    std::uint32_t resourceIdentifier = invalidTransientResourceIdentifier;
    std::string_view debugName{};
    SDL_GPUTextureFormat format = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUTextureUsageFlags usageFlags = 0U;
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;
    std::uint32_t mipLevelCount = 1U;
    SDL_GPUSampleCount sampleCount = SDL_GPU_SAMPLECOUNT_1;
    // Imported external frame targets (for example GraphicsDevice depthTarget or FilmicPostProcess hdrSceneTexture)
    // supply their own backing SDL_GPUTexture with fixed usageFlags and are never double-allocated by the pool.
    bool importedExternal = false;
    // Allows a single-mip texture to alias onto mip 0 of a multi-mip physical slot with matching format and extent
    // whenever every reader samples mip 0 explicitly.
    bool allowMipSubsetAliasing = true;
};

} // namespace derivean::render::renderGraph
