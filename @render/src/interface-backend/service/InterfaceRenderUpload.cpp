#include "interface-backend/service/InterfaceRenderBackend.hpp"

#include <algorithm>
#include <cstring>
#include <limits>

namespace derivean::render::interfaceBackend {
namespace {

constexpr std::size_t maximumTransferBytes = std::numeric_limits<std::uint32_t>::max();

template <typename Upload, typename Resources>
void discardReleasedUploads(std::vector<std::uint8_t>& bytes, std::vector<Upload>& uploads,
                            const Resources& liveResources) noexcept {
    std::erase_if(uploads, [&](const Upload& upload) noexcept {
        return !liveResources.contains(upload.resourceHandle);
    });
    std::uint32_t nextOffset = 0;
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

} // namespace

bool InterfaceRenderBackend::canQueueUpload(std::size_t byteCount) const noexcept {
    return byteCount <= maximumTransferBytes - pendingBufferBytes_.size() - pendingTextureBytes_.size();
}

bool InterfaceRenderBackend::recordPendingUploads(SDL_GPUCommandBuffer* commandBuffer) {
    const std::size_t bufferBytes = pendingBufferBytes_.size();
    const std::size_t textureBytes = pendingTextureBytes_.size();
    const std::size_t totalUploadBytes = bufferBytes + textureBytes;
    if (totalUploadBytes == 0U) {
        return false;
    }

    if (totalUploadBytes > stagingCapacityBytes_) {
        const auto allocatedBytes = static_cast<std::uint32_t>(
            std::clamp(totalUploadBytes * 2U, std::size_t{256U * 1024U}, maximumTransferBytes));
        SDL_GPUTransferBufferCreateInfo transferCreateDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, allocatedBytes,
                                                                  0};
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
    if (bufferBytes > 0U) {
        std::memcpy(mappedBytes, pendingBufferBytes_.data(), bufferBytes);
    }
    if (textureBytes > 0U) {
        std::memcpy(mappedBytes + bufferBytes, pendingTextureBytes_.data(), textureBytes);
    }
    SDL_UnmapGPUTransferBuffer(gpuDevice_, stagingTransferBuffer_);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    for (const PendingBufferUpload& upload : pendingBufferUploads_) {
        SDL_GPUTransferBufferLocation source{stagingTransferBuffer_, upload.sourceByteOffset};
        SDL_GPUBufferRegion destination{upload.destinationBuffer, 0U, upload.byteCount};
        SDL_UploadToGPUBuffer(copyPass, &source, &destination, false);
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
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

void InterfaceRenderBackend::finishFrameSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && uploadBatchRecorded_) {
        for (const PendingBufferUpload& upload : pendingBufferUploads_) {
            if (const auto geometry = geometries_.find(upload.resourceHandle); geometry != geometries_.end()) {
                geometry->second.isUploaded = true;
            }
        }
        for (const PendingTextureUpload& upload : pendingTextureUploads_) {
            if (const auto texture = textures_.find(upload.resourceHandle); texture != textures_.end()) {
                texture->second.isUploaded = true;
            }
        }
        clearPendingUploads();
    } else {
        // Remove the upload records and their bytes before releasing their GPU destinations.
        if (!deferredReleaseBuffers_.empty()) {
            discardReleasedUploads(pendingBufferBytes_, pendingBufferUploads_, geometries_);
        }
        if (!deferredReleaseTextures_.empty()) {
            discardReleasedUploads(pendingTextureBytes_, pendingTextureUploads_, textures_);
        }
    }

    uploadBatchRecorded_ = false;
    textureGenerationFailed_ = false;
    geometryCompilationFailed_ = false;
    recordedDrawCommands_.clear();
    releaseDeferredResources();
}

void InterfaceRenderBackend::clearPendingUploads() noexcept {
    pendingBufferBytes_.clear();
    pendingBufferUploads_.clear();
    pendingTextureBytes_.clear();
    pendingTextureUploads_.clear();
}

void InterfaceRenderBackend::releaseDeferredResources() noexcept {
    // At this point the frame was submitted or cancelled. SDL tracks references in submitted commands.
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
