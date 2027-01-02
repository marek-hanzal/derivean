#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "interface-backend/schema/InterfaceResourceFunctions.hpp"
#include "slot-map/schema/SlotMap.hpp"

#include <RmlUi/Core/RenderInterface.h>
#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstddef>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <vector>

namespace derivean::render::interfaceBackend {

// RAII SDL_GPU backend implementing Rml::RenderInterface with batched pre-pass uploads.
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
    bool uploadAndDrawFrame(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture);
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

    struct CompiledGpuGeometry {
        SDL_GPUBuffer* vertexBuffer = nullptr;
        SDL_GPUBuffer* indexBuffer = nullptr;
        std::uint32_t indexCount = 0;
        bool isUploaded = false;
    };

    struct CompiledGpuTexture {
        SDL_GPUTexture* texture = nullptr;
        bool isUploaded = false;
    };

    struct PendingBufferUpload {
        SDL_GPUBuffer* destinationBuffer = nullptr;
        CompiledGpuGeometryHandle resourceHandle{};
        std::uint32_t sourceByteOffset = 0;
        std::uint32_t byteCount = 0;
    };

    struct PendingTextureUpload {
        SDL_GPUTexture* destinationTexture = nullptr;
        CompiledGpuTextureHandle resourceHandle{};
        std::uint32_t sourceByteOffset = 0;
        std::uint32_t byteCount = 0;
        std::uint32_t widthPixels = 0;
        std::uint32_t heightPixels = 0;
    };

    struct RecordedDrawCommand {
        SDL_GPUBuffer* vertexBuffer = nullptr;
        SDL_GPUBuffer* indexBuffer = nullptr;
        std::uint32_t indexCount = 0;
        SDL_GPUTexture* textureHandle = nullptr;
        float hasTextureFlag = 0.0f;
        float translationX = 0.0f;
        float translationY = 0.0f;
        glm::mat4 projectionMatrix{1.0f};
        SDL_Rect scissorRectangle{};
        bool requiresPendingUploads = false;
    };

    bool canQueueUpload(std::size_t byteCount) const noexcept;
    bool recordPendingUploads(SDL_GPUCommandBuffer* commandBuffer);
    void clearPendingUploads() noexcept;
    void releaseDeferredResources() noexcept;

    InterfaceResourceFunctions resources_;
    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUGraphicsPipeline* interfacePipeline_ = nullptr;
    SDL_GPUSampler* linearSampler_ = nullptr;
    SDL_GPUTexture* fallbackWhiteTexture_ = nullptr;
    SDL_GPUTransferBuffer* stagingTransferBuffer_ = nullptr;
    std::uint32_t stagingCapacityBytes_ = 0;
    bool uploadBatchRecorded_ = false;
    bool textureGenerationFailed_ = false;
    bool geometryCompilationFailed_ = false;

    std::vector<std::uint8_t> pendingBufferBytes_;
    std::vector<PendingBufferUpload> pendingBufferUploads_;
    std::vector<std::uint8_t> pendingTextureBytes_;
    std::vector<PendingTextureUpload> pendingTextureUploads_;
    std::vector<RecordedDrawCommand> recordedDrawCommands_;
    std::vector<SDL_GPUBuffer*> deferredReleaseBuffers_;
    std::vector<SDL_GPUTexture*> deferredReleaseTextures_;

    std::uint32_t viewportWidthPixels_ = 1;
    std::uint32_t viewportHeightPixels_ = 1;
    glm::mat4 projectionMatrix_{1.0f};
    glm::mat4 activeProjectionMatrix_{1.0f};
    bool scissorEnabled_ = false;
    SDL_Rect activeScissorRectangle_{};

    engine::slotMap::SlotMap<CompiledGpuGeometry, CompiledGpuGeometryTag> geometries_{};
    engine::slotMap::SlotMap<CompiledGpuTexture, CompiledGpuTextureTag> textures_{};
};

} // namespace derivean::render::interfaceBackend
