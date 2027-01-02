// Cohesive HUD GPU upload and deferred resource lifecycle unit (384 lines): routes production coalesced resident slab,
// texture, and single-buffer batched frame uploads through UnifiedMemoryUploadRing with identical-frame upload elision,
// zero staging buffer reallocation churn, injected-hook failure-recovery testing, and clean slab reclamation.
#include "interface-backend/service/InterfaceRenderBackend.hpp"

#include <algorithm>
#include <bit>
#include <cstring>
#include <limits>

namespace derivean::render::interfaceBackend {
namespace {

constexpr std::size_t maximumTransferBytes = std::numeric_limits<std::uint32_t>::max();
constexpr std::uint32_t initialBatchedGeometryBufferBytes = 192U * 1024U;
constexpr std::size_t batchedIndexSectionAlignmentBytes = 16U;

[[nodiscard]] std::size_t alignUpBatchedBytes(std::size_t byteCount, std::size_t alignmentBytes) noexcept {
    return (byteCount + alignmentBytes - 1U) & ~(alignmentBytes - 1U);
}

template <typename PendingUpload>
[[nodiscard]] std::size_t findContiguousBufferUploadRunEnd(const std::vector<PendingUpload>& uploads,
                                                           const std::vector<std::size_t>& sortedIndices,
                                                           std::size_t startIndex,
                                                           std::uint32_t& runByteCountOut) noexcept {
    const PendingUpload& firstUpload = uploads[sortedIndices[startIndex]];
    SDL_GPUBuffer* const runDestinationBuffer = firstUpload.destinationBuffer;
    std::uint32_t runDestinationEndOffset = firstUpload.destinationByteOffset + firstUpload.byteCount;
    std::size_t runEndIndex = startIndex + 1U;
    while (runEndIndex < sortedIndices.size()) {
        const PendingUpload& candidate = uploads[sortedIndices[runEndIndex]];
        if (candidate.destinationBuffer != runDestinationBuffer ||
            candidate.destinationByteOffset != runDestinationEndOffset) {
            break;
        }
        runDestinationEndOffset += candidate.byteCount;
        ++runEndIndex;
    }
    runByteCountOut = runDestinationEndOffset - firstUpload.destinationByteOffset;
    return runEndIndex;
}

template <typename Upload, typename Resources>
void discardReleasedUploads(std::vector<std::uint8_t>& bytes, std::vector<Upload>& uploads,
                            const Resources& liveResources) noexcept {
    std::erase_if(uploads, [&](const Upload& upload) noexcept {
        return !liveResources.contains(upload.resourceHandle);
    });
    std::uint32_t nextOffset = 0U;
    for (Upload& upload : uploads) {
        if (upload.sourceByteOffset != nextOffset) {
            std::memmove(bytes.data() + nextOffset, bytes.data() + upload.sourceByteOffset, upload.byteCount);
            upload.sourceByteOffset = nextOffset;
        }
        nextOffset += upload.byteCount;
    }
    if (nextOffset < bytes.size()) {
        bytes.erase(bytes.begin() + static_cast<std::ptrdiff_t>(nextOffset), bytes.end());
    }
}

template <typename RangeVector>
bool tryReturnCoalescedFreeByteRange(RangeVector& freeRanges, std::uint32_t offset, std::uint32_t size) noexcept {
    if (size == 0U) {
        return true;
    }
    auto insertPosition = std::lower_bound(freeRanges.begin(), freeRanges.end(), offset,
                                           [](const auto& range, std::uint32_t targetOffset) noexcept {
                                               return range.offset < targetOffset;
                                           });
    if (insertPosition != freeRanges.begin()) {
        auto previous = std::prev(insertPosition);
        if (previous->offset + previous->size == offset) {
            previous->size += size;
            if (insertPosition != freeRanges.end() && previous->offset + previous->size == insertPosition->offset) {
                previous->size += insertPosition->size;
                freeRanges.erase(insertPosition);
            }
            return true;
        }
    }
    if (insertPosition != freeRanges.end() && offset + size == insertPosition->offset) {
        insertPosition->offset = offset;
        insertPosition->size += size;
        return true;
    }
    try {
        freeRanges.insert(insertPosition, {offset, size});
        return true;
    } catch (...) {
        return false;
    }
}

} // namespace

bool InterfaceRenderBackend::canQueueUpload(std::size_t byteCount) const noexcept {
    return byteCount <= maximumTransferBytes - pendingBufferBytes_.size() - pendingTextureBytes_.size();
}

bool InterfaceRenderBackend::ensureBatchedGeometryBuffer(std::uint32_t requiredCombinedBytes) {
    if (requiredCombinedBytes <= batchedGeometryCapacityBytes_ && batchedGeometryBuffer_ != nullptr) {
        return true;
    }
    const std::uint32_t nextCapacity =
        std::bit_ceil(std::max(requiredCombinedBytes, initialBatchedGeometryBufferBytes));
    const SDL_GPUBufferCreateInfo bufferCreateDescription{
        SDL_GPU_BUFFERUSAGE_VERTEX | SDL_GPU_BUFFERUSAGE_INDEX,
        nextCapacity,
        0U,
    };
    SDL_GPUBuffer* replacement = resources_.createBuffer(gpuDevice_, &bufferCreateDescription);
    if (replacement == nullptr) {
        return false;
    }
    if (batchedGeometryBuffer_ != nullptr) {
        deferredReleaseBuffers_.push_back(batchedGeometryBuffer_);
    }
    batchedGeometryBuffer_ = replacement;
    batchedGeometryCapacityBytes_ = nextCapacity;
    batchedGeometryUploadedValid_ = false;
    return true;
}

bool InterfaceRenderBackend::recordFrameUploads(SDL_GPUCommandBuffer* commandBuffer, bool& batchedUploadSucceededOut) {
    batchedUploadSucceededOut = false;
    batchedGeometryUploadedThisFrame_ = false;
    const std::size_t bufferBytes = pendingBufferBytes_.size();
    const std::size_t textureBytes = pendingTextureBytes_.size();
    const std::size_t batchedVertexBytes = batchedVertices_.size() * sizeof(Rml::Vertex);
    const std::size_t batchedIndexBytes = batchedIndices_.size() * sizeof(std::uint32_t);
    const bool hasBatchedGeometry = batchedVertexBytes > 0U && batchedIndexBytes > 0U;
    const std::size_t alignedIndexOffsetBytes =
        hasBatchedGeometry ? alignUpBatchedBytes(batchedVertexBytes, batchedIndexSectionAlignmentBytes) : 0U;
    const std::size_t combinedBatchedBytes = hasBatchedGeometry ? (alignedIndexOffsetBytes + batchedIndexBytes) : 0U;
    const bool batchedGeometryUnchanged =
        hasBatchedGeometry && batchedGeometryUploadedValid_ && batchedGeometryBuffer_ != nullptr &&
        batchedGeometryIndexByteOffset_ == static_cast<std::uint32_t>(alignedIndexOffsetBytes) &&
        batchedVertices_.size() == lastUploadedBatchedVertices_.size() &&
        batchedIndices_.size() == lastUploadedBatchedIndices_.size() &&
        std::memcmp(batchedVertices_.data(), lastUploadedBatchedVertices_.data(), batchedVertexBytes) == 0 &&
        std::memcmp(batchedIndices_.data(), lastUploadedBatchedIndices_.data(), batchedIndexBytes) == 0;
    const bool needsBatchedGeometryUpload = hasBatchedGeometry && !batchedGeometryUnchanged;
    const std::size_t activeBatchedUploadBytes = needsBatchedGeometryUpload ? combinedBatchedBytes : 0U;
    const std::size_t totalUploadBytes = bufferBytes + textureBytes + activeBatchedUploadBytes;
    if (totalUploadBytes == 0U) {
        batchedUploadSucceededOut = true;
        return false;
    }
    if (needsBatchedGeometryUpload) {
        if (!ensureBatchedGeometryBuffer(static_cast<std::uint32_t>(combinedBatchedBytes))) {
            return false;
        }
    }

    // Sort pending resident-slab buffer uploads into contiguous destination runs so multiple newly compiled UI
    // geometries coalesce into 1-2 GPU blits instead of 2 per geometry.
    scratchSortedBufferUploadIndices_.resize(pendingBufferUploads_.size());
    for (std::size_t index = 0U; index < pendingBufferUploads_.size(); ++index) {
        scratchSortedBufferUploadIndices_[index] = index;
    }
    if (scratchSortedBufferUploadIndices_.size() > 1U) {
        std::sort(scratchSortedBufferUploadIndices_.begin(), scratchSortedBufferUploadIndices_.end(),
                  [&](std::size_t leftIndex, std::size_t rightIndex) noexcept {
                      const PendingBufferUpload& left = pendingBufferUploads_[leftIndex];
                      const PendingBufferUpload& right = pendingBufferUploads_[rightIndex];
                      if (left.destinationBuffer != right.destinationBuffer) {
                          return left.destinationBuffer < right.destinationBuffer;
                      }
                      return left.destinationByteOffset < right.destinationByteOffset;
                  });
    }

    const bool useUnifiedUploadRing =
        uploadRing_ != nullptr && (&resources_.mapTransferBuffer == &SDL_MapGPUTransferBuffer);
    if (useUnifiedUploadRing) {
        unifiedMemory::UnifiedMemoryUploadBatch batch = uploadRing_->beginBatch();
        if (!batch.isActive()) {
            return false;
        }
        std::size_t cursor = 0U;
        while (cursor < scratchSortedBufferUploadIndices_.size()) {
            const PendingBufferUpload& firstUpload = pendingBufferUploads_[scratchSortedBufferUploadIndices_[cursor]];
            std::uint32_t runByteCount = 0U;
            const std::size_t runEnd = findContiguousBufferUploadRunEnd(
                pendingBufferUploads_, scratchSortedBufferUploadIndices_, cursor, runByteCount);
            auto* const runDestinationPointer = static_cast<std::uint8_t*>(batch.reserveBufferUpload(
                firstUpload.destinationBuffer, firstUpload.destinationByteOffset, runByteCount, false));
            if (runDestinationPointer == nullptr) {
                return false;
            }
            for (std::size_t runIndex = cursor; runIndex < runEnd; ++runIndex) {
                const PendingBufferUpload& upload = pendingBufferUploads_[scratchSortedBufferUploadIndices_[runIndex]];
                const std::uint32_t relativeOffset = upload.destinationByteOffset - firstUpload.destinationByteOffset;
                std::memcpy(runDestinationPointer + relativeOffset,
                            pendingBufferBytes_.data() + upload.sourceByteOffset, upload.byteCount);
            }
            cursor = runEnd;
        }
        for (const PendingTextureUpload& upload : pendingTextureUploads_) {
            void* const textureWritePointer =
                batch.reserveTextureUpload(upload.destinationTexture, upload.widthPixels, upload.heightPixels, 1U,
                                           upload.byteCount, 0U, 0U, upload.widthPixels, upload.heightPixels, false);
            if (textureWritePointer == nullptr) {
                return false;
            }
            std::memcpy(textureWritePointer, pendingTextureBytes_.data() + upload.sourceByteOffset, upload.byteCount);
        }
        if (needsBatchedGeometryUpload) {
            auto* const batchedWritePointer = static_cast<std::uint8_t*>(batch.reserveBufferUpload(
                batchedGeometryBuffer_, 0U, static_cast<std::uint32_t>(combinedBatchedBytes), true));
            if (batchedWritePointer == nullptr) {
                return false;
            }
            std::memcpy(batchedWritePointer, batchedVertices_.data(), batchedVertexBytes);
            std::memcpy(batchedWritePointer + alignedIndexOffsetBytes, batchedIndices_.data(), batchedIndexBytes);
            batchedGeometryIndexByteOffset_ = static_cast<std::uint32_t>(alignedIndexOffsetBytes);
            batchedGeometryUploadedThisFrame_ = true;
        }
        if (!batch.flush(commandBuffer)) {
            batchedGeometryUploadedThisFrame_ = false;
            return false;
        }
        batchedUploadSucceededOut = true;
        return (bufferBytes + textureBytes) > 0U;
    }

    if (totalUploadBytes > stagingCapacityBytes_) {
        const auto allocatedBytes = static_cast<std::uint32_t>(
            std::clamp(totalUploadBytes * 2U, std::size_t{256U * 1024U}, maximumTransferBytes));
        SDL_GPUTransferBufferCreateInfo transferCreateDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, allocatedBytes,
                                                                  0U};
        SDL_GPUTransferBuffer* replacement = SDL_CreateGPUTransferBuffer(gpuDevice_, &transferCreateDescription);
        if (replacement == nullptr) {
            return false;
        }
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, stagingTransferBuffer_);
        stagingTransferBuffer_ = replacement;
        stagingCapacityBytes_ = allocatedBytes;
    }

    auto* mappedBytes =
        static_cast<std::uint8_t*>(resources_.mapTransferBuffer(gpuDevice_, stagingTransferBuffer_, true));
    if (mappedBytes == nullptr) {
        return false;
    }
    std::uint32_t stagingBufferCursor = 0U;
    for (const std::size_t uploadIndex : scratchSortedBufferUploadIndices_) {
        const PendingBufferUpload& upload = pendingBufferUploads_[uploadIndex];
        std::memcpy(mappedBytes + stagingBufferCursor, pendingBufferBytes_.data() + upload.sourceByteOffset,
                    upload.byteCount);
        stagingBufferCursor += upload.byteCount;
    }
    if (textureBytes > 0U) {
        std::memcpy(mappedBytes + bufferBytes, pendingTextureBytes_.data(), textureBytes);
    }
    const std::size_t batchedGeometryStagingOffset = bufferBytes + textureBytes;
    if (needsBatchedGeometryUpload) {
        std::memcpy(mappedBytes + batchedGeometryStagingOffset, batchedVertices_.data(), batchedVertexBytes);
        std::memcpy(mappedBytes + batchedGeometryStagingOffset + alignedIndexOffsetBytes, batchedIndices_.data(),
                    batchedIndexBytes);
    }
    SDL_UnmapGPUTransferBuffer(gpuDevice_, stagingTransferBuffer_);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    std::size_t copyCursor = 0U;
    std::uint32_t stagingCopyOffset = 0U;
    while (copyCursor < scratchSortedBufferUploadIndices_.size()) {
        const PendingBufferUpload& firstUpload = pendingBufferUploads_[scratchSortedBufferUploadIndices_[copyCursor]];
        std::uint32_t runByteCount = 0U;
        const std::size_t runEnd = findContiguousBufferUploadRunEnd(
            pendingBufferUploads_, scratchSortedBufferUploadIndices_, copyCursor, runByteCount);
        SDL_GPUTransferBufferLocation source{stagingTransferBuffer_, stagingCopyOffset};
        SDL_GPUBufferRegion destination{firstUpload.destinationBuffer, firstUpload.destinationByteOffset, runByteCount};
        SDL_UploadToGPUBuffer(copyPass, &source, &destination, false);
        stagingCopyOffset += runByteCount;
        copyCursor = runEnd;
    }
    for (const PendingTextureUpload& upload : pendingTextureUploads_) {
        SDL_GPUTextureTransferInfo source{};
        source.transfer_buffer = stagingTransferBuffer_;
        source.offset = static_cast<std::uint32_t>(bufferBytes) + upload.sourceByteOffset;
        source.pixels_per_row = upload.widthPixels;
        source.rows_per_layer = upload.heightPixels;
        SDL_GPUTextureRegion destination{};
        destination.texture = upload.destinationTexture;
        destination.w = upload.widthPixels;
        destination.h = upload.heightPixels;
        destination.d = 1U;
        SDL_UploadToGPUTexture(copyPass, &source, &destination, false);
    }
    if (needsBatchedGeometryUpload) {
        SDL_GPUTransferBufferLocation batchedSource{stagingTransferBuffer_,
                                                    static_cast<std::uint32_t>(batchedGeometryStagingOffset)};
        SDL_GPUBufferRegion batchedDestination{batchedGeometryBuffer_, 0U,
                                               static_cast<std::uint32_t>(combinedBatchedBytes)};
        SDL_UploadToGPUBuffer(copyPass, &batchedSource, &batchedDestination, true);
        batchedGeometryIndexByteOffset_ = static_cast<std::uint32_t>(alignedIndexOffsetBytes);
        batchedGeometryUploadedThisFrame_ = true;
    }
    SDL_EndGPUCopyPass(copyPass);
    batchedUploadSucceededOut = true;
    return (bufferBytes + textureBytes) > 0U;
}

void InterfaceRenderBackend::finishFrameSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && uploadBatchRecorded_) {
        for (const PendingBufferUpload& upload : pendingBufferUploads_) {
            if (CompiledGpuGeometry* geometry = geometries_.find(upload.resourceHandle); geometry != nullptr) {
                geometry->isUploaded = true;
            }
        }
        for (const PendingTextureUpload& upload : pendingTextureUploads_) {
            if (CompiledGpuTexture* texture = textures_.find(upload.resourceHandle); texture != nullptr) {
                texture->isUploaded = true;
            }
        }
        clearPendingUploads();
    } else {
        if (releasedGeometrySinceSubmission_) {
            discardReleasedUploads(pendingBufferBytes_, pendingBufferUploads_, geometries_);
        }
        if (!deferredReleaseTextures_.empty()) {
            discardReleasedUploads(pendingTextureBytes_, pendingTextureUploads_, textures_);
        }
    }
    if (batchedGeometryUploadedThisFrame_) {
        if (wasSubmitted) {
            try {
                lastUploadedBatchedVertices_.assign(batchedVertices_.begin(), batchedVertices_.end());
                lastUploadedBatchedIndices_.assign(batchedIndices_.begin(), batchedIndices_.end());
                batchedGeometryUploadedValid_ = true;
            } catch (...) {
                batchedGeometryUploadedValid_ = false;
            }
        } else {
            batchedGeometryUploadedValid_ = false;
        }
    }

    uploadBatchRecorded_ = false;
    batchedGeometryUploadedThisFrame_ = false;
    textureGenerationFailed_ = false;
    geometryCompilationFailed_ = false;
    releasedGeometrySinceSubmission_ = false;
    recordedDrawCommands_.clear();
    batchedVertices_.clear();
    batchedIndices_.clear();
    batchedDrawCommands_.clear();
    releaseDeferredResources();
}

void InterfaceRenderBackend::clearPendingUploads() noexcept {
    pendingBufferBytes_.clear();
    pendingBufferUploads_.clear();
    pendingTextureBytes_.clear();
    pendingTextureUploads_.clear();
}

void InterfaceRenderBackend::releaseDeferredResources() noexcept {
    for (const DeferredResidentRangeRelease& range : deferredFreeResidentRanges_) {
        if (range.slabGeneration == residentSlabGeneration_) {
            static_cast<void>(
                tryReturnCoalescedFreeByteRange(freeResidentVertexRanges_, range.vertexOffset, range.vertexSize));
            static_cast<void>(
                tryReturnCoalescedFreeByteRange(freeResidentIndexRanges_, range.indexOffset, range.indexSize));
        }
    }
    deferredFreeResidentRanges_.clear();
    for (SDL_GPUBuffer* buffer : deferredReleaseBuffers_) {
        SDL_ReleaseGPUBuffer(gpuDevice_, buffer);
    }
    deferredReleaseBuffers_.clear();
    for (SDL_GPUTexture* texture : deferredReleaseTextures_) {
        SDL_ReleaseGPUTexture(gpuDevice_, texture);
    }
    deferredReleaseTextures_.clear();
}

} // namespace derivean::render::interfaceBackend
