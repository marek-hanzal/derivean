#include "interface-backend/service/InterfaceRenderBackend.hpp"

#include <cstring>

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

    const Rml::CompiledGeometryHandle assignedHandle = nextGeometryHandle_++;
    const std::uint32_t vertexOffset = static_cast<std::uint32_t>(pendingBufferBytes_.size());
    pendingBufferBytes_.resize(vertexOffset + vertexByteCount);
    std::memcpy(pendingBufferBytes_.data() + vertexOffset, vertices.data(), vertexByteCount);
    pendingBufferUploads_.push_back(PendingBufferUpload{vertexBuffer, assignedHandle, vertexOffset, vertexByteCount});

    const std::uint32_t indexOffset = static_cast<std::uint32_t>(pendingBufferBytes_.size());
    pendingBufferBytes_.resize(indexOffset + indexByteCount);
    std::memcpy(pendingBufferBytes_.data() + indexOffset, indices.data(), indexByteCount);
    pendingBufferUploads_.push_back(PendingBufferUpload{indexBuffer, assignedHandle, indexOffset, indexByteCount});

    geometries_[assignedHandle] = CompiledGpuGeometry{
        vertexBuffer,
        indexBuffer,
        static_cast<std::uint32_t>(indices.size()),
    };
    return assignedHandle;
}

void InterfaceRenderBackend::RenderGeometry(Rml::CompiledGeometryHandle geometryHandle, Rml::Vector2f translationPixels,
                                            Rml::TextureHandle textureHandle) {
    const auto geometryIterator = geometries_.find(geometryHandle);
    if (geometryIterator == geometries_.end()) {
        return;
    }
    SDL_GPUTexture* boundTexture = fallbackWhiteTexture_;
    bool requiresPendingUploads = !geometryIterator->second.isUploaded;
    if (textureHandle != 0) {
        const auto textureIterator = textures_.find(textureHandle);
        if (textureIterator == textures_.end()) {
            return;
        }
        boundTexture = textureIterator->second.texture;
        requiresPendingUploads |= !textureIterator->second.isUploaded;
    }

    SDL_Rect scissor = scissorEnabled_ ? activeScissorRectangle_
                                       : SDL_Rect{0, 0, static_cast<int>(viewportWidthPixels_),
                                                  static_cast<int>(viewportHeightPixels_)};
    recordedDrawCommands_.push_back(RecordedDrawCommand{
        geometryIterator->second.vertexBuffer,
        geometryIterator->second.indexBuffer,
        geometryIterator->second.indexCount,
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
    const auto geometryIterator = geometries_.find(geometryHandle);
    if (geometryIterator == geometries_.end()) {
        return;
    }
    if (geometryIterator->second.vertexBuffer != nullptr) {
        deferredReleaseBuffers_.push_back(geometryIterator->second.vertexBuffer);
    }
    if (geometryIterator->second.indexBuffer != nullptr) {
        deferredReleaseBuffers_.push_back(geometryIterator->second.indexBuffer);
    }
    geometries_.erase(geometryIterator);
}

} // namespace derivean::render::interfaceBackend
