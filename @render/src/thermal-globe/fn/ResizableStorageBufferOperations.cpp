#include "thermal-globe/fn/ResizableStorageBufferOperations.hpp"

#include <algorithm>
#include <bit>
#include <cstring>
#include <glm/vec3.hpp>

namespace derivean::render::world {

namespace {

[[nodiscard]] bool ensureResizableStorageBufferCapacity(SDL_GPUDevice* graphicsDevice, ResizableStorageBuffer& slot,
                                                        std::uint32_t requiredBytes) noexcept {
    const std::uint32_t minimumBytes = std::max(requiredBytes, 16U);
    if (slot.buffer != nullptr && slot.transfer != nullptr && slot.capacityBytes >= minimumBytes) {
        return true;
    }
    const std::uint32_t allocatedBytes = std::bit_ceil(minimumBytes);
    const SDL_GPUBufferCreateInfo storageInformation{SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, allocatedBytes, 0U};
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, allocatedBytes, 0U};
    auto* newBuffer = SDL_CreateGPUBuffer(graphicsDevice, &storageInformation);
    if (newBuffer == nullptr) {
        return false;
    }
    auto* newTransfer = SDL_CreateGPUTransferBuffer(graphicsDevice, &transferInformation);
    if (newTransfer == nullptr) {
        SDL_ReleaseGPUBuffer(graphicsDevice, newBuffer);
        return false;
    }
    releaseResizableStorageBuffer(graphicsDevice, slot);
    slot.buffer = newBuffer;
    slot.transfer = newTransfer;
    slot.capacityBytes = allocatedBytes;
    return true;
}

} // namespace

void releaseResizableStorageBuffer(SDL_GPUDevice* graphicsDevice, ResizableStorageBuffer& slot) noexcept {
    if (slot.transfer != nullptr) {
        SDL_ReleaseGPUTransferBuffer(graphicsDevice, slot.transfer);
        slot.transfer = nullptr;
    }
    if (slot.buffer != nullptr) {
        SDL_ReleaseGPUBuffer(graphicsDevice, slot.buffer);
        slot.buffer = nullptr;
    }
    slot.capacityBytes = 0U;
}

bool stageResizableStorageBufferUpload(SDL_GPUDevice* graphicsDevice, ResizableStorageBuffer& slot,
                                       std::span<const glm::vec4> colors, std::span<const double> heightsMeters,
                                       bool cycleTransfer) noexcept {
    if (colors.empty() || (!heightsMeters.empty() && colors.size() != 1 && colors.size() != heightsMeters.size())) {
        return SDL_SetError("A globe upload requires a color for every visible column or one shared color");
    }
    const auto byteCount =
        static_cast<std::uint32_t>(std::max(colors.size(), heightsMeters.size()) * sizeof(glm::vec4));
    if (!ensureResizableStorageBufferCapacity(graphicsDevice, slot, byteCount)) {
        return false;
    }
    void* mappedMemory = SDL_MapGPUTransferBuffer(graphicsDevice, slot.transfer, cycleTransfer);
    if (mappedMemory == nullptr) {
        return false;
    }
    if (heightsMeters.empty()) {
        std::memcpy(mappedMemory, colors.data(), byteCount);
    } else {
        // The fragment record is RGB plus radial displacement in metres. Pack directly
        // into the upload, including a constant color for single-value hydrostatic layers.
        auto* records = static_cast<glm::vec4*>(mappedMemory);
        for (std::size_t cell = 0; cell < heightsMeters.size(); ++cell) {
            const auto color = colors[colors.size() == 1 ? 0 : cell];
            records[cell] = glm::vec4(glm::vec3(color), static_cast<float>(heightsMeters[cell]));
        }
    }
    SDL_UnmapGPUTransferBuffer(graphicsDevice, slot.transfer);
    return true;
}

void recordResizableStorageBufferCopy(SDL_GPUCopyPass* copyPass, const ResizableStorageBuffer& slot,
                                      std::uint32_t byteCount, bool cycleDestination) noexcept {
    const SDL_GPUTransferBufferLocation source{slot.transfer, 0U};
    const SDL_GPUBufferRegion destination{slot.buffer, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &source, &destination, cycleDestination);
}

} // namespace derivean::render::world
