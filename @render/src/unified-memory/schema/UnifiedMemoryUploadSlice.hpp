#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::unifiedMemory {

// Describes a reserved writeable CPU-visible region inside either the active persistent unified-memory frame ring
// slot or a fallback staged transfer buffer.
struct UnifiedMemoryUploadSlice {
    void* mappedWritePointer = nullptr;
    SDL_GPUTransferBuffer* transferBuffer = nullptr;
    std::uint32_t offsetBytes = 0U;
    std::uint32_t byteCount = 0U;
    std::uint32_t slotIndex = 0U;
    bool fromUnifiedRing = false;
    bool ownsTemporaryTransferBuffer = false;

    [[nodiscard]] constexpr bool isValid() const noexcept {
        return mappedWritePointer != nullptr && transferBuffer != nullptr && byteCount > 0U;
    }
};

} // namespace derivean::render::unifiedMemory
