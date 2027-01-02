#pragma once

#include "render-graph/constant/RenderGraphConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <vector>

namespace derivean::render::renderGraph {

// Imported external GPU handles bound to transient resource descriptors marked importedExternal = true.
struct ExternalTransientTextureBinding {
    std::uint32_t resourceIdentifier = invalidTransientResourceIdentifier;
    SDL_GPUTexture* textureHandle = nullptr;
};

struct ExternalTransientBufferBinding {
    std::uint32_t resourceIdentifier = invalidTransientResourceIdentifier;
    SDL_GPUBuffer* bufferHandle = nullptr;
};

struct ExternalTransientResourceBindings {
    std::vector<ExternalTransientTextureBinding> textures{};
    std::vector<ExternalTransientBufferBinding> buffers{};
};

} // namespace derivean::render::renderGraph
