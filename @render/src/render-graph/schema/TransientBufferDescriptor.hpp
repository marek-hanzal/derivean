#pragma once

#include "render-graph/constant/RenderGraphConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <string_view>

namespace derivean::render::renderGraph {

// Logical declaration of an intra-frame linear GPU buffer tracked by the FrameGraph lifetime aliasing compiler.
struct TransientBufferDescriptor {
    std::uint32_t resourceIdentifier = invalidTransientResourceIdentifier;
    std::string_view debugName{};
    SDL_GPUBufferUsageFlags usageFlags = 0U;
    std::uint32_t sizeBytes = 0U;
    bool importedExternal = false;
};

} // namespace derivean::render::renderGraph
