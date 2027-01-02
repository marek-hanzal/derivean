#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <vector>

namespace derivean::render::unifiedMemory {

// Queued GPU buffer upload referencing an already-populated byte slice inside a mapped upload transfer buffer.
struct QueuedUnifiedBufferUpload {
    SDL_GPUTransferBuffer* sourceTransferBuffer = nullptr;
    std::uint32_t sourceOffsetBytes = 0U;
    SDL_GPUBuffer* destinationBuffer = nullptr;
    std::uint32_t destinationOffsetBytes = 0U;
    std::uint32_t byteCount = 0U;
    bool cycleDestination = false;
    bool ownsSourceTransferBuffer = false;
};

// Queued GPU texture upload referencing an already-populated byte slice inside a mapped upload transfer buffer.
struct QueuedUnifiedTextureUpload {
    SDL_GPUTransferBuffer* sourceTransferBuffer = nullptr;
    std::uint32_t sourceOffsetBytes = 0U;
    std::uint32_t pixelsPerRow = 0U;
    std::uint32_t rowsPerLayer = 0U;
    SDL_GPUTexture* destinationTexture = nullptr;
    std::uint32_t mipLevel = 0U;
    std::uint32_t layer = 0U;
    std::uint32_t destinationX = 0U;
    std::uint32_t destinationY = 0U;
    std::uint32_t destinationZ = 0U;
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;
    std::uint32_t depthOrLayers = 1U;
    std::uint32_t byteCount = 0U;
    bool cycleDestination = false;
    bool ownsSourceTransferBuffer = false;
};

// One frame-in-flight slot inside the persistent triple-buffered upload ring.
struct UnifiedMemoryFrameRingSlot {
    SDL_GPUTransferBuffer* transferBuffer = nullptr;
    std::uint32_t capacityBytes = 0U;
    std::uint32_t cursorBytes = 0U;
    std::uint8_t* mappedBasePointer = nullptr;
    SDL_GPUFence* completionFence = nullptr;
    bool submittedWithoutFence = false;
    std::vector<SDL_GPUTransferBuffer*> retiredTransferBuffers{};
};

} // namespace derivean::render::unifiedMemory
