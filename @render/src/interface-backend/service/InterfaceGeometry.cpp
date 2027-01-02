#include "interface-backend/service/InterfaceRenderBackend.hpp"
#include "slot-map/fn/SlotCapacityGrowth.hpp"

#include <cstring>
#include <limits>

namespace derivean::render::interfaceBackend {

Rml::CompiledGeometryHandle InterfaceRenderBackend::CompileGeometry(Rml::Span<const Rml::Vertex> vertices,
                                                                    Rml::Span<const int> indices) {
    if (gpuDevice_ == nullptr || vertices.empty() || indices.empty()) {
        geometryCompilationFailed_ = true;
        return 0;
    }
    const std::size_t vertexSize = vertices.size() * sizeof(Rml::Vertex);
    const std::size_t indexSize = indices.size() * sizeof(int);
    if (!canQueueUpload(vertexSize + indexSize)) {
        geometryCompilationFailed_ = true;
        return 0;
    }
    const auto vertexByteCount = static_cast<std::uint32_t>(vertexSize);
    const auto indexByteCount = static_cast<std::uint32_t>(indexSize);

    SDL_GPUBufferCreateInfo vertexBufferDescription{SDL_GPU_BUFFERUSAGE_VERTEX, vertexByteCount, 0};
    SDL_GPUBufferCreateInfo indexBufferDescription{SDL_GPU_BUFFERUSAGE_INDEX, indexByteCount, 0};
    SDL_GPUBuffer* vertexBuffer = resources_.createBuffer(gpuDevice_, &vertexBufferDescription);
    SDL_GPUBuffer* indexBuffer = resources_.createBuffer(gpuDevice_, &indexBufferDescription);
    if (vertexBuffer == nullptr || indexBuffer == nullptr) {
        if (vertexBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice_, vertexBuffer);
        }
        if (indexBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice_, indexBuffer);
        }
        geometryCompilationFailed_ = true;
        return 0;
    }

    const std::uint32_t vertexOffset = static_cast<std::uint32_t>(pendingBufferBytes_.size());
    const std::uint32_t indexOffset = vertexOffset + vertexByteCount;
    const std::size_t requiredBufferBytes = static_cast<std::size_t>(indexOffset) + indexByteCount;
    const std::size_t requiredUploadCount = pendingBufferUploads_.size() + 2U;

    CompiledGpuGeometryHandle assignedHandle{};
    try {
        if (requiredBufferBytes > pendingBufferBytes_.capacity()) {
            pendingBufferBytes_.reserve(engine::slotMap::computeGeometricSlotCapacity(
                pendingBufferBytes_.capacity(), requiredBufferBytes, std::numeric_limits<std::uint32_t>::max()));
        }
        if (requiredUploadCount > pendingBufferUploads_.capacity()) {
            pendingBufferUploads_.reserve(engine::slotMap::computeGeometricSlotCapacity(
                pendingBufferUploads_.capacity(), requiredUploadCount, std::numeric_limits<std::size_t>::max()));
        }
        assignedHandle = geometries_.emplace(CompiledGpuGeometry{
            .vertexBuffer = vertexBuffer,
            .indexBuffer = indexBuffer,
            .indexCount = static_cast<std::uint32_t>(indices.size()),
        });
    } catch (...) {
        SDL_ReleaseGPUBuffer(gpuDevice_, vertexBuffer);
        SDL_ReleaseGPUBuffer(gpuDevice_, indexBuffer);
        throw;
    }
    pendingBufferBytes_.resize(requiredBufferBytes);
    std::memcpy(pendingBufferBytes_.data() + vertexOffset, vertices.data(), vertexByteCount);
    std::memcpy(pendingBufferBytes_.data() + indexOffset, indices.data(), indexByteCount);
    pendingBufferUploads_.push_back(PendingBufferUpload{vertexBuffer, assignedHandle, vertexOffset, vertexByteCount});
    pendingBufferUploads_.push_back(PendingBufferUpload{indexBuffer, assignedHandle, indexOffset, indexByteCount});
    return static_cast<Rml::CompiledGeometryHandle>(assignedHandle.toPackedUnsigned64());
}

void InterfaceRenderBackend::RenderGeometry(Rml::CompiledGeometryHandle geometryHandle, Rml::Vector2f translationPixels,
                                            Rml::TextureHandle textureHandle) {
    const CompiledGpuGeometry* geometry =
        geometries_.find(CompiledGpuGeometryHandle::fromPackedUnsigned64(static_cast<std::uint64_t>(geometryHandle)));
    if (geometry == nullptr) {
        return;
    }
    SDL_GPUTexture* boundTexture = fallbackWhiteTexture_;
    bool requiresPendingUploads = !geometry->isUploaded;
    if (textureHandle != 0) {
        const CompiledGpuTexture* texture =
            textures_.find(CompiledGpuTextureHandle::fromPackedUnsigned64(static_cast<std::uint64_t>(textureHandle)));
        if (texture == nullptr) {
            return;
        }
        boundTexture = texture->texture;
        requiresPendingUploads |= !texture->isUploaded;
    }

    SDL_Rect scissor = scissorEnabled_ ? activeScissorRectangle_
                                       : SDL_Rect{0, 0, static_cast<int>(viewportWidthPixels_),
                                                  static_cast<int>(viewportHeightPixels_)};
    recordedDrawCommands_.push_back(RecordedDrawCommand{
        geometry->vertexBuffer,
        geometry->indexBuffer,
        geometry->indexCount,
        boundTexture,
        textureHandle != 0 ? 1.0f : 0.0f,
        translationPixels.x,
        translationPixels.y,
        activeProjectionMatrix_,
        scissor,
        requiresPendingUploads,
    });
}

void InterfaceRenderBackend::ReleaseGeometry(Rml::CompiledGeometryHandle geometryHandle) {
    const CompiledGpuGeometryHandle slotHandle =
        CompiledGpuGeometryHandle::fromPackedUnsigned64(static_cast<std::uint64_t>(geometryHandle));
    const CompiledGpuGeometry* geometry = geometries_.find(slotHandle);
    if (geometry == nullptr) {
        return;
    }
    const std::size_t requiredDeferredCount = deferredReleaseBuffers_.size() + 2U;
    if (requiredDeferredCount > deferredReleaseBuffers_.capacity()) {
        deferredReleaseBuffers_.reserve(engine::slotMap::computeGeometricSlotCapacity(
            deferredReleaseBuffers_.capacity(), requiredDeferredCount, std::numeric_limits<std::size_t>::max()));
    }
    SDL_GPUBuffer* vertexBuffer = geometry->vertexBuffer;
    SDL_GPUBuffer* indexBuffer = geometry->indexBuffer;
    static_cast<void>(geometries_.erase(slotHandle));
    if (vertexBuffer != nullptr) {
        deferredReleaseBuffers_.push_back(vertexBuffer);
    }
    if (indexBuffer != nullptr) {
        deferredReleaseBuffers_.push_back(indexBuffer);
    }
}

} // namespace derivean::render::interfaceBackend
