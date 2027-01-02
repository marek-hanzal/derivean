#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::terrain::sparseSdf {

// Cold GPU resource handles and chart-frame capture metadata for CollisionBubbleReadbackController, touched strictly
// on async readback dispatch, completed harvest, and controller shutdown.
struct CollisionBubbleReadbackSlotCold {
    SDL_GPUBuffer* gpuStorageBuffer = nullptr;
    SDL_GPUTransferBuffer* downloadTransferBuffer = nullptr;
    glm::dvec3 chartUp{0.0, 1.0, 0.0};
    glm::dvec3 chartEast{1.0, 0.0, 0.0};
    double planetRadiusMeters = 0.0;
    std::uint64_t sourceMatterRevision = 0U;
    std::uint64_t liveOverlayRevision = 0U;
    glm::vec3 originChartMeters{0.0f, 0.0f, 0.0f};
};

} // namespace derivean::terrain::sparseSdf
