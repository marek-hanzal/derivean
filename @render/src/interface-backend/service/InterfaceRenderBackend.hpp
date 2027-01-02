#pragma once

#include "device/schema/SwapchainColorSpaceConfiguration.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "interface-backend/schema/InterfaceResourceFunctions.hpp"
#include "slot-map/schema/SlotMap.hpp"

#include <RmlUi/Core/RenderInterface.h>
#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstddef>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <optional>
#include <vector>

namespace derivean::render::interfaceBackend {

// RAII SDL_GPU backend implementing Rml::RenderInterface with persistent resident geometry slabs and per-frame
// coalesced draw batching (eliminates per-frame buffer allocation churn and collapses consecutive compatible UI draws).
class InterfaceRenderBackend final : public Rml::RenderInterface {
  public:
    explicit InterfaceRenderBackend(InterfaceResourceFunctions resources = {}) noexcept : resources_(resources) {
    }

    ~InterfaceRenderBackend() override;

    InterfaceRenderBackend(const InterfaceRenderBackend&) = delete;
    InterfaceRenderBackend& operator=(const InterfaceRenderBackend&) = delete;

    bool initialize(const device::GraphicsDevice& graphicsDevice);
    void shutdown() noexcept;

    [[nodiscard]] bool textureGenerationFailed() const noexcept {
        return textureGenerationFailed_;
    }

    void beginFrameRecording(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels);
    // A partial draw may still contain resident resources. Only complete frames may be captured.
    bool uploadAndDrawFrame(
        SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture,
        SDL_GPUTextureFormat targetFormatOverride = SDL_GPU_TEXTUREFORMAT_INVALID,
        const std::optional<device::SwapchainColorSpaceConfiguration>& displayOutputOverride = std::nullopt);
    // Resolve the recorded upload batch after this frame's command buffer is submitted or cancelled.
    void finishFrameSubmission(bool wasSubmitted) noexcept;

    Rml::CompiledGeometryHandle CompileGeometry(Rml::Span<const Rml::Vertex> vertices,
                                                Rml::Span<const int> indices) override;
    void RenderGeometry(Rml::CompiledGeometryHandle geometryHandle, Rml::Vector2f translationPixels,
                        Rml::TextureHandle textureHandle) override;
    void ReleaseGeometry(Rml::CompiledGeometryHandle geometryHandle) override;

    Rml::TextureHandle LoadTexture(Rml::Vector2i& textureDimensions, const Rml::String& sourcePath) override;
    Rml::TextureHandle GenerateTexture(Rml::Span<const Rml::byte> sourceBytes, Rml::Vector2i sourceDimensions) override;
    void ReleaseTexture(Rml::TextureHandle textureHandle) override;

    void EnableScissorRegion(bool enableScissor) override;
    void SetScissorRegion(Rml::Rectanglei regionPixels) override;
    void SetTransform(const Rml::Matrix4f* transform) override;

  private:
    struct CompiledGpuGeometryTag {};

    struct CompiledGpuTextureTag {};

    using CompiledGpuGeometryHandle = engine::slotMap::SlotHandle<CompiledGpuGeometryTag>;
    using CompiledGpuTextureHandle = engine::slotMap::SlotHandle<CompiledGpuTextureTag>;

    static_assert(sizeof(Rml::CompiledGeometryHandle) == sizeof(std::uint64_t));
    static_assert(sizeof(Rml::TextureHandle) == sizeof(std::uint64_t));

    struct FreeByteRange {
        std::uint32_t offset = 0U;
        std::uint32_t size = 0U;
    };

    struct DeferredResidentRangeRelease {
        std::uint64_t slabGeneration = 0U;
        std::uint32_t vertexOffset = 0U;
        std::uint32_t vertexSize = 0U;
        std::uint32_t indexOffset = 0U;
        std::uint32_t indexSize = 0U;
    };

    struct CompiledGpuGeometry {
        std::vector<Rml::Vertex> vertices;
        std::vector<std::uint32_t> indices;
        std::uint64_t slabGeneration = 0U;
        std::uint32_t residentVertexByteOffset = 0U;
        std::uint32_t residentVertexByteCount = 0U;
        std::uint32_t residentIndexByteOffset = 0U;
        std::uint32_t residentIndexByteCount = 0U;
        bool isUploaded = false;
    };

    struct CompiledGpuTexture {
        SDL_GPUTexture* texture = nullptr;
        bool isUploaded = false;
    };

    struct PendingBufferUpload {
        SDL_GPUBuffer* destinationBuffer = nullptr;
        CompiledGpuGeometryHandle resourceHandle{};
        std::uint32_t sourceByteOffset = 0U;
        std::uint32_t destinationByteOffset = 0U;
        std::uint32_t byteCount = 0U;
    };

    struct PendingTextureUpload {
        SDL_GPUTexture* destinationTexture = nullptr;
        CompiledGpuTextureHandle resourceHandle{};
        std::uint32_t sourceByteOffset = 0U;
        std::uint32_t byteCount = 0U;
        std::uint32_t widthPixels = 0U;
        std::uint32_t heightPixels = 0U;
    };

    struct RecordedDrawCommand {
        SDL_GPUBuffer* vertexBuffer = nullptr;
        SDL_GPUBuffer* indexBuffer = nullptr;
        std::uint32_t vertexByteOffset = 0U;
        std::uint32_t indexByteOffset = 0U;
        std::uint32_t indexCount = 0U;
        SDL_GPUTexture* textureHandle = nullptr;
        float hasTextureFlag = 0.0f;
        float translationX = 0.0f;
        float translationY = 0.0f;
        glm::mat4 projectionMatrix{1.0f};
        SDL_Rect scissorRectangle{};
        bool requiresPendingUploads = false;
    };

    struct BatchedDrawCommand {
        std::uint32_t firstIndex = 0U;
        std::uint32_t indexCount = 0U;
        SDL_GPUTexture* textureHandle = nullptr;
        float hasTextureFlag = 0.0f;
        float translationX = 0.0f;
        float translationY = 0.0f;
        glm::mat4 projectionMatrix{1.0f};
        SDL_Rect scissorRectangle{};
    };

    [[nodiscard]] bool canQueueUpload(std::size_t byteCount) const noexcept;
    [[nodiscard]] bool allocateResidentGeometrySlots(std::uint32_t vertexByteCount, std::uint32_t indexByteCount,
                                                     std::uint32_t& vertexOffsetOut, std::uint32_t& indexOffsetOut);
    [[nodiscard]] bool rebuildResidentSlabs(std::uint32_t minimumVertexCapacityBytes,
                                            std::uint32_t minimumIndexCapacityBytes);
    [[nodiscard]] bool ensureBatchedGeometryBuffer(std::uint32_t requiredCombinedBytes);
    [[nodiscard]] bool recordFrameUploads(SDL_GPUCommandBuffer* commandBuffer, bool& batchedUploadSucceededOut);
    void clearPendingUploads() noexcept;
    void releaseDeferredResources() noexcept;

    InterfaceResourceFunctions resources_;
    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* gpuDevice_ = nullptr;
    unifiedMemory::UnifiedMemoryUploadRing* uploadRing_ = nullptr;
    SDL_GPUGraphicsPipeline* interfacePipeline_ = nullptr;
    SDL_GPUTextureFormat cachedInterfacePipelineFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUSampler* linearSampler_ = nullptr;
    SDL_GPUTexture* fallbackWhiteTexture_ = nullptr;
    SDL_GPUTransferBuffer* stagingTransferBuffer_ = nullptr;
    std::uint32_t stagingCapacityBytes_ = 0U;

    SDL_GPUBuffer* residentVertexBuffer_ = nullptr;
    SDL_GPUBuffer* residentIndexBuffer_ = nullptr;
    std::uint32_t residentVertexCapacityBytes_ = 0U;
    std::uint32_t residentIndexCapacityBytes_ = 0U;
    std::uint64_t residentSlabGeneration_ = 0U;
    std::vector<FreeByteRange> freeResidentVertexRanges_;
    std::vector<FreeByteRange> freeResidentIndexRanges_;
    std::vector<DeferredResidentRangeRelease> deferredFreeResidentRanges_;

    SDL_GPUBuffer* batchedGeometryBuffer_ = nullptr;
    std::uint32_t batchedGeometryCapacityBytes_ = 0U;
    std::uint32_t batchedGeometryIndexByteOffset_ = 0U;
    bool batchedGeometryUploadedValid_ = false;
    bool batchedGeometryUploadedThisFrame_ = false;
    std::vector<Rml::Vertex> batchedVertices_;
    std::vector<std::uint32_t> batchedIndices_;
    std::vector<Rml::Vertex> lastUploadedBatchedVertices_;
    std::vector<std::uint32_t> lastUploadedBatchedIndices_;
    std::vector<BatchedDrawCommand> batchedDrawCommands_;
    std::vector<std::size_t> scratchSortedBufferUploadIndices_;
    std::vector<std::vector<Rml::Vertex>> recycledVertexVectors_;
    std::vector<std::vector<std::uint32_t>> recycledIndexVectors_;

    bool uploadBatchRecorded_ = false;
    bool textureGenerationFailed_ = false;
    bool geometryCompilationFailed_ = false;
    bool releasedGeometrySinceSubmission_ = false;

    std::vector<std::uint8_t> pendingBufferBytes_;
    std::vector<PendingBufferUpload> pendingBufferUploads_;
    std::vector<std::uint8_t> pendingTextureBytes_;
    std::vector<PendingTextureUpload> pendingTextureUploads_;
    std::vector<RecordedDrawCommand> recordedDrawCommands_;
    std::vector<SDL_GPUBuffer*> deferredReleaseBuffers_;
    std::vector<SDL_GPUTexture*> deferredReleaseTextures_;

    std::uint32_t viewportWidthPixels_ = 1U;
    std::uint32_t viewportHeightPixels_ = 1U;
    glm::mat4 projectionMatrix_{1.0f};
    glm::mat4 elementTransform_{1.0f};
    glm::mat4 activeProjectionMatrix_{1.0f};
    bool hasCustomTransform_ = false;
    bool hasAffineTransform_ = true;
    bool scissorEnabled_ = false;
    SDL_Rect activeScissorRectangle_{};

    engine::slotMap::SlotMap<CompiledGpuGeometry, CompiledGpuGeometryTag> geometries_{};
    engine::slotMap::SlotMap<CompiledGpuTexture, CompiledGpuTextureTag> textures_{};
};

} // namespace derivean::render::interfaceBackend
