#include "interface-backend/service/InterfaceRenderBackend.hpp"

#include <algorithm>
#include <bit>
#include <cstring>
#include <optional>

namespace derivean::render::interfaceBackend {
namespace {

constexpr std::uint32_t initialResidentVertexSlabBytes = 256U * 1024U;
constexpr std::uint32_t initialResidentIndexSlabBytes = 128U * 1024U;

template <typename RangeVector>
[[nodiscard]] std::optional<std::uint32_t> tryAllocateFreeByteRange(RangeVector& freeRanges,
                                                                    std::uint32_t requiredBytes) noexcept {
    for (auto iterator = freeRanges.begin(); iterator != freeRanges.end(); ++iterator) {
        if (iterator->size < requiredBytes) {
            continue;
        }
        const std::uint32_t allocatedOffset = iterator->offset;
        iterator->offset += requiredBytes;
        iterator->size -= requiredBytes;
        if (iterator->size == 0U) {
            freeRanges.erase(iterator);
        }
        return allocatedOffset;
    }
    return std::nullopt;
}

} // namespace

bool InterfaceRenderBackend::rebuildResidentSlabs(std::uint32_t minimumVertexCapacityBytes,
                                                  std::uint32_t minimumIndexCapacityBytes) {
    const std::uint32_t nextVertexCapacity = std::bit_ceil(std::max({
        minimumVertexCapacityBytes,
        residentVertexCapacityBytes_ * 2U,
        initialResidentVertexSlabBytes,
    }));
    const std::uint32_t nextIndexCapacity = std::bit_ceil(std::max({
        minimumIndexCapacityBytes,
        residentIndexCapacityBytes_ * 2U,
        initialResidentIndexSlabBytes,
    }));

    SDL_GPUBufferCreateInfo vertexBufferDescription{SDL_GPU_BUFFERUSAGE_VERTEX, nextVertexCapacity, 0U};
    SDL_GPUBufferCreateInfo indexBufferDescription{SDL_GPU_BUFFERUSAGE_INDEX, nextIndexCapacity, 0U};
    SDL_GPUBuffer* replacementVertexBuffer = resources_.createBuffer(gpuDevice_, &vertexBufferDescription);
    if (replacementVertexBuffer == nullptr) {
        return false;
    }
    SDL_GPUBuffer* replacementIndexBuffer = resources_.createBuffer(gpuDevice_, &indexBufferDescription);
    if (replacementIndexBuffer == nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, replacementVertexBuffer);
        return false;
    }

    if (residentVertexBuffer_ != nullptr) {
        deferredReleaseBuffers_.push_back(residentVertexBuffer_);
    }
    if (residentIndexBuffer_ != nullptr) {
        deferredReleaseBuffers_.push_back(residentIndexBuffer_);
    }
    residentVertexBuffer_ = replacementVertexBuffer;
    residentIndexBuffer_ = replacementIndexBuffer;
    residentVertexCapacityBytes_ = nextVertexCapacity;
    residentIndexCapacityBytes_ = nextIndexCapacity;
    ++residentSlabGeneration_;

    pendingBufferBytes_.clear();
    pendingBufferUploads_.clear();
    std::uint32_t vertexCursor = 0U;
    std::uint32_t indexCursor = 0U;
    for (std::size_t slotIndex = 0U; slotIndex < geometries_.values().size(); ++slotIndex) {
        CompiledGpuGeometry& geometry = geometries_.values()[slotIndex];
        const CompiledGpuGeometryHandle slotHandle = geometries_.handleAtDenseIndex(slotIndex);
        const auto vertexBytes = static_cast<std::uint32_t>(geometry.vertices.size() * sizeof(Rml::Vertex));
        const auto indexBytes = static_cast<std::uint32_t>(geometry.indices.size() * sizeof(std::uint32_t));
        geometry.slabGeneration = residentSlabGeneration_;
        geometry.residentVertexByteOffset = vertexCursor;
        geometry.residentVertexByteCount = vertexBytes;
        geometry.residentIndexByteOffset = indexCursor;
        geometry.residentIndexByteCount = indexBytes;
        geometry.isUploaded = false;

        const std::uint32_t sourceVertexOffset = static_cast<std::uint32_t>(pendingBufferBytes_.size());
        const std::uint32_t sourceIndexOffset = sourceVertexOffset + vertexBytes;
        pendingBufferBytes_.resize(static_cast<std::size_t>(sourceIndexOffset) + indexBytes);
        std::memcpy(pendingBufferBytes_.data() + sourceVertexOffset, geometry.vertices.data(), vertexBytes);
        std::memcpy(pendingBufferBytes_.data() + sourceIndexOffset, geometry.indices.data(), indexBytes);
        pendingBufferUploads_.push_back(
            PendingBufferUpload{residentVertexBuffer_, slotHandle, sourceVertexOffset, vertexCursor, vertexBytes});
        pendingBufferUploads_.push_back(
            PendingBufferUpload{residentIndexBuffer_, slotHandle, sourceIndexOffset, indexCursor, indexBytes});
        vertexCursor += vertexBytes;
        indexCursor += indexBytes;
    }

    freeResidentVertexRanges_.clear();
    if (vertexCursor < residentVertexCapacityBytes_) {
        freeResidentVertexRanges_.push_back(FreeByteRange{vertexCursor, residentVertexCapacityBytes_ - vertexCursor});
    }
    freeResidentIndexRanges_.clear();
    if (indexCursor < residentIndexCapacityBytes_) {
        freeResidentIndexRanges_.push_back(FreeByteRange{indexCursor, residentIndexCapacityBytes_ - indexCursor});
    }
    return true;
}

bool InterfaceRenderBackend::allocateResidentGeometrySlots(std::uint32_t vertexByteCount, std::uint32_t indexByteCount,
                                                           std::uint32_t& vertexOffsetOut,
                                                           std::uint32_t& indexOffsetOut) {
    if (residentVertexBuffer_ == nullptr || residentIndexBuffer_ == nullptr) {
        if (!rebuildResidentSlabs(vertexByteCount, indexByteCount)) {
            return false;
        }
    }
    auto vertexOffset = tryAllocateFreeByteRange(freeResidentVertexRanges_, vertexByteCount);
    auto indexOffset = tryAllocateFreeByteRange(freeResidentIndexRanges_, indexByteCount);
    if (vertexOffset && indexOffset) {
        vertexOffsetOut = *vertexOffset;
        indexOffsetOut = *indexOffset;
        return true;
    }
    if (vertexOffset) {
        freeResidentVertexRanges_.push_back(FreeByteRange{*vertexOffset, vertexByteCount});
    }
    if (indexOffset) {
        freeResidentIndexRanges_.push_back(FreeByteRange{*indexOffset, indexByteCount});
    }
    std::uint32_t liveVertexBytes = vertexByteCount;
    std::uint32_t liveIndexBytes = indexByteCount;
    for (const CompiledGpuGeometry& geometry : geometries_.values()) {
        liveVertexBytes += geometry.residentVertexByteCount;
        liveIndexBytes += geometry.residentIndexByteCount;
    }
    if (!rebuildResidentSlabs(liveVertexBytes, liveIndexBytes)) {
        return false;
    }
    vertexOffset = tryAllocateFreeByteRange(freeResidentVertexRanges_, vertexByteCount);
    indexOffset = tryAllocateFreeByteRange(freeResidentIndexRanges_, indexByteCount);
    if (!vertexOffset || !indexOffset) {
        return false;
    }
    vertexOffsetOut = *vertexOffset;
    indexOffsetOut = *indexOffset;
    return true;
}

} // namespace derivean::render::interfaceBackend
