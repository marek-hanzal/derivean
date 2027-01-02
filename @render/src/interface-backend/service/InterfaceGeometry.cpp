#include "interface-backend/service/InterfaceRenderBackend.hpp"
#include "slot-map/fn/SlotCapacityGrowth.hpp"

#include <cstring>
#include <glm/vec4.hpp>
#include <limits>
#include <utility>

namespace derivean::render::interfaceBackend {
namespace {

constexpr std::size_t maximumRecycledGeometryVectorPoolSize = 64U;

[[nodiscard]] bool sameScissorRectangle(const SDL_Rect& left, const SDL_Rect& right) noexcept {
    return left.x == right.x && left.y == right.y && left.w == right.w && left.h == right.h;
}

} // namespace

Rml::CompiledGeometryHandle InterfaceRenderBackend::CompileGeometry(Rml::Span<const Rml::Vertex> vertices,
                                                                    Rml::Span<const int> indices) {
    if (gpuDevice_ == nullptr || vertices.empty() || indices.empty()) {
        geometryCompilationFailed_ = true;
        return 0;
    }
    const std::size_t vertexSize = vertices.size() * sizeof(Rml::Vertex);
    const std::size_t indexSize = indices.size() * sizeof(std::uint32_t);
    if (!canQueueUpload(vertexSize + indexSize)) {
        geometryCompilationFailed_ = true;
        return 0;
    }
    const auto vertexByteCount = static_cast<std::uint32_t>(vertexSize);
    const auto indexByteCount = static_cast<std::uint32_t>(indexSize);

    std::uint32_t residentVertexOffset = 0U;
    std::uint32_t residentIndexOffset = 0U;
    if (!allocateResidentGeometrySlots(vertexByteCount, indexByteCount, residentVertexOffset, residentIndexOffset)) {
        geometryCompilationFailed_ = true;
        return 0;
    }

    const std::uint32_t sourceVertexOffset = static_cast<std::uint32_t>(pendingBufferBytes_.size());
    const std::uint32_t sourceIndexOffset = sourceVertexOffset + vertexByteCount;
    const std::size_t requiredBufferBytes = static_cast<std::size_t>(sourceIndexOffset) + indexByteCount;
    const std::size_t requiredUploadCount = pendingBufferUploads_.size() + 2U;

    CompiledGpuGeometry storedGeometry{};
    if (!recycledVertexVectors_.empty()) {
        storedGeometry.vertices = std::move(recycledVertexVectors_.back());
        recycledVertexVectors_.pop_back();
    }
    if (!recycledIndexVectors_.empty()) {
        storedGeometry.indices = std::move(recycledIndexVectors_.back());
        recycledIndexVectors_.pop_back();
    }
    storedGeometry.vertices.assign(vertices.begin(), vertices.end());
    storedGeometry.indices.resize(indices.size());
    for (std::size_t elementIndex = 0U; elementIndex < indices.size(); ++elementIndex) {
        storedGeometry.indices[elementIndex] = static_cast<std::uint32_t>(indices[elementIndex]);
    }
    storedGeometry.slabGeneration = residentSlabGeneration_;
    storedGeometry.residentVertexByteOffset = residentVertexOffset;
    storedGeometry.residentVertexByteCount = vertexByteCount;
    storedGeometry.residentIndexByteOffset = residentIndexOffset;
    storedGeometry.residentIndexByteCount = indexByteCount;
    storedGeometry.isUploaded = false;

    if (requiredBufferBytes > pendingBufferBytes_.capacity()) {
        pendingBufferBytes_.reserve(engine::slotMap::computeGeometricSlotCapacity(
            pendingBufferBytes_.capacity(), requiredBufferBytes, std::numeric_limits<std::uint32_t>::max()));
    }
    if (requiredUploadCount > pendingBufferUploads_.capacity()) {
        pendingBufferUploads_.reserve(engine::slotMap::computeGeometricSlotCapacity(
            pendingBufferUploads_.capacity(), requiredUploadCount, std::numeric_limits<std::size_t>::max()));
    }
    const CompiledGpuGeometryHandle assignedHandle = geometries_.emplace(std::move(storedGeometry));
    const CompiledGpuGeometry* emplacedGeometry = geometries_.find(assignedHandle);

    pendingBufferBytes_.resize(requiredBufferBytes);
    std::memcpy(pendingBufferBytes_.data() + sourceVertexOffset, emplacedGeometry->vertices.data(), vertexByteCount);
    std::memcpy(pendingBufferBytes_.data() + sourceIndexOffset, emplacedGeometry->indices.data(), indexByteCount);
    pendingBufferUploads_.push_back(PendingBufferUpload{residentVertexBuffer_, assignedHandle, sourceVertexOffset,
                                                        residentVertexOffset, vertexByteCount});
    pendingBufferUploads_.push_back(PendingBufferUpload{residentIndexBuffer_, assignedHandle, sourceIndexOffset,
                                                        residentIndexOffset, indexByteCount});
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

    const SDL_Rect scissor = scissorEnabled_ ? activeScissorRectangle_
                                             : SDL_Rect{0, 0, static_cast<int>(viewportWidthPixels_),
                                                        static_cast<int>(viewportHeightPixels_)};
    const float hasTextureFlag = textureHandle != 0 ? 1.0f : 0.0f;
    recordedDrawCommands_.push_back(RecordedDrawCommand{
        residentVertexBuffer_,
        residentIndexBuffer_,
        geometry->residentVertexByteOffset,
        geometry->residentIndexByteOffset,
        static_cast<std::uint32_t>(geometry->indices.size()),
        boundTexture,
        hasTextureFlag,
        translationPixels.x,
        translationPixels.y,
        activeProjectionMatrix_,
        scissor,
        requiresPendingUploads,
    });
    if (scissor.w <= 0 || scissor.h <= 0) {
        return;
    }

    // Coalesce consecutive UI draws sharing scissor into one dynamic vertex/index buffer by baking 2D affine
    // translations/transforms into positions and encoding untextured quads via sentinel UV (-1e6) so untextured panels
    // and font-atlas text merge into ONE draw call instead of alternating texture binds (~18 HUD draws -> ~1-3 draws).
    const bool isUntexturedDraw = (textureHandle == 0);
    const auto baseVertexIndex = static_cast<std::uint32_t>(batchedVertices_.size());
    const auto firstIndex = static_cast<std::uint32_t>(batchedIndices_.size());
    const auto indexCount = static_cast<std::uint32_t>(geometry->indices.size());
    batchedVertices_.reserve(batchedVertices_.size() + geometry->vertices.size());
    if (hasAffineTransform_) {
        for (Rml::Vertex vertex : geometry->vertices) {
            const float localX = vertex.position.x + translationPixels.x;
            const float localY = vertex.position.y + translationPixels.y;
            if (hasCustomTransform_) {
                const glm::vec4 transformed = elementTransform_ * glm::vec4{localX, localY, 0.0f, 1.0f};
                vertex.position.x = transformed.x;
                vertex.position.y = transformed.y;
            } else {
                vertex.position.x = localX;
                vertex.position.y = localY;
            }
            if (isUntexturedDraw) {
                vertex.tex_coord = {-1.0e6f, -1.0e6f};
            }
            batchedVertices_.push_back(vertex);
        }
    } else {
        for (Rml::Vertex vertex : geometry->vertices) {
            if (isUntexturedDraw) {
                vertex.tex_coord = {-1.0e6f, -1.0e6f};
            }
            batchedVertices_.push_back(vertex);
        }
    }
    batchedIndices_.reserve(batchedIndices_.size() + geometry->indices.size());
    for (const std::uint32_t localIndex : geometry->indices) {
        batchedIndices_.push_back(baseVertexIndex + localIndex);
    }

    const glm::mat4 batchProjection = hasAffineTransform_ ? projectionMatrix_ : activeProjectionMatrix_;
    const float batchTranslationX = hasAffineTransform_ ? 0.0f : translationPixels.x;
    const float batchTranslationY = hasAffineTransform_ ? 0.0f : translationPixels.y;
    if (!batchedDrawCommands_.empty()) {
        BatchedDrawCommand& previousBatch = batchedDrawCommands_.back();
        const bool compatibleTransformAndScissor = previousBatch.translationX == batchTranslationX &&
                                                   previousBatch.translationY == batchTranslationY &&
                                                   previousBatch.projectionMatrix == batchProjection &&
                                                   sameScissorRectangle(previousBatch.scissorRectangle, scissor);
        if (compatibleTransformAndScissor) {
            const bool previousIsUntextured = previousBatch.hasTextureFlag < 0.5f;
            if (isUntexturedDraw || previousBatch.textureHandle == boundTexture) {
                previousBatch.indexCount += indexCount;
                return;
            }
            if (previousIsUntextured) {
                previousBatch.textureHandle = boundTexture;
                previousBatch.hasTextureFlag = 1.0f;
                previousBatch.indexCount += indexCount;
                return;
            }
        }
    }
    batchedDrawCommands_.push_back(BatchedDrawCommand{
        .firstIndex = firstIndex,
        .indexCount = indexCount,
        .textureHandle = boundTexture,
        .hasTextureFlag = hasTextureFlag,
        .translationX = batchTranslationX,
        .translationY = batchTranslationY,
        .projectionMatrix = batchProjection,
        .scissorRectangle = scissor,
    });
}

void InterfaceRenderBackend::ReleaseGeometry(Rml::CompiledGeometryHandle geometryHandle) {
    const CompiledGpuGeometryHandle slotHandle =
        CompiledGpuGeometryHandle::fromPackedUnsigned64(static_cast<std::uint64_t>(geometryHandle));
    CompiledGpuGeometry* geometry = geometries_.find(slotHandle);
    if (geometry == nullptr) {
        return;
    }
    freeResidentVertexRanges_.reserve(freeResidentVertexRanges_.size() + deferredFreeResidentRanges_.size() + 1U);
    freeResidentIndexRanges_.reserve(freeResidentIndexRanges_.size() + deferredFreeResidentRanges_.size() + 1U);
    deferredFreeResidentRanges_.push_back(DeferredResidentRangeRelease{
        .slabGeneration = geometry->slabGeneration,
        .vertexOffset = geometry->residentVertexByteOffset,
        .vertexSize = geometry->residentVertexByteCount,
        .indexOffset = geometry->residentIndexByteOffset,
        .indexSize = geometry->residentIndexByteCount,
    });
    if (recycledVertexVectors_.size() < maximumRecycledGeometryVectorPoolSize && geometry->vertices.capacity() > 0U) {
        geometry->vertices.clear();
        recycledVertexVectors_.push_back(std::move(geometry->vertices));
    }
    if (recycledIndexVectors_.size() < maximumRecycledGeometryVectorPoolSize && geometry->indices.capacity() > 0U) {
        geometry->indices.clear();
        recycledIndexVectors_.push_back(std::move(geometry->indices));
    }
    releasedGeometrySinceSubmission_ = true;
    static_cast<void>(geometries_.erase(slotHandle));
}

} // namespace derivean::render::interfaceBackend
