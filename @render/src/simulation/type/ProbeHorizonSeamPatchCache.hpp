#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::simulation {

// A recorded upload is usable by later passes in the same command buffer. Other command buffers
// can reuse it once submitted. Cancelling leaves the cycled backing without its recorded bytes.
struct ProbeHorizonSeamPatchCache {
    SDL_GPUCommandBuffer* recordingCommandBuffer = nullptr;
    std::uint32_t triangleCount = 0U;
    std::uint32_t planetCellCount = 0U;
    glm::vec3 anchorUp{0.0f};
    glm::vec3 anchorEast{0.0f};
};

} // namespace derivean::render::simulation
