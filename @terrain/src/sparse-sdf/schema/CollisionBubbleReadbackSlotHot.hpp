#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <type_traits>

namespace derivean::terrain::sparseSdf {

// Compact 24-byte hot ring slot polled every frame by CollisionBubbleReadbackController (all 3 ring slots fit in 72 B
// = 1 single Apple Silicon 128 B cache line with zero cold buffer handles or chart-frame vectors).
struct CollisionBubbleReadbackSlotHot {
    SDL_GPUFence* pendingFence = nullptr;
    std::uint64_t revision = 0U;
    bool inFlight = false;
};

static_assert(sizeof(CollisionBubbleReadbackSlotHot) == 24U);
static_assert(std::is_trivially_copyable_v<CollisionBubbleReadbackSlotHot>);

} // namespace derivean::terrain::sparseSdf
