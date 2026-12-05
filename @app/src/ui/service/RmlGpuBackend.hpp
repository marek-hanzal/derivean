#pragma once

#include <RmlUi/Core.h>
#include <SDL3/SDL.h>
#include <glm/glm.hpp>

#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::app {

// RmlUi SystemInterface backed by SDL3 timers, clipboard & logging.
class RmlSdlSystem final : public Rml::SystemInterface {
public:
    double GetElapsedTime() override;
    bool LogMessage(Rml::Log::Type type, const Rml::String& message) override;
    void SetClipboardText(const Rml::String& text) override;
    void GetClipboardText(Rml::String& text) override;
};

// RmlUi FileInterface backed 100% by build-time embedded binary resources (`AppResources`).
class RmlEmbeddedFiles final : public Rml::FileInterface {
public:
    Rml::FileHandle Open(const Rml::String& path) override;
    void Close(Rml::FileHandle file) override;
    size_t Read(void* buffer, size_t size, Rml::FileHandle file) override;
    bool Seek(Rml::FileHandle file, long offset, int origin) override;
    size_t Tell(Rml::FileHandle file) override;
    size_t Length(Rml::FileHandle file) override;

private:
    struct OpenStream {
        const uint8_t* data{};
        size_t size{};
        size_t pos{};
    };
    Rml::FileHandle nextHandle_{1};
    std::unordered_map<Rml::FileHandle, OpenStream> open_;
};

// RmlUi RenderInterface executing directly on SDL_GPU using our embedded Slang `RmlUi` shaders.
// Records draw commands during `ctx->Render()`, batches all pending geometry/texture uploads into a single
// pre-pass `SDL_GPUCopyPass` on the frame's main command buffer using a persistent cycling transfer buffer,
// and replays all draws in one `SDL_GPURenderPass` (zero mid-render-pass standalone command buffers).
class RmlGpuRenderer final : public Rml::RenderInterface {
public:
    bool init(SDL_GPUDevice* device, SDL_GPUTextureFormat targetFormat);
    void destroy();

    void beginRecord(uint32_t width, uint32_t height);
    void flushAndDraw(SDL_GPUCommandBuffer* cmd, SDL_GPUTexture* swapchain);

    Rml::CompiledGeometryHandle CompileGeometry(Rml::Span<const Rml::Vertex> vertices, Rml::Span<const int> indices) override;
    void RenderGeometry(Rml::CompiledGeometryHandle geometry, Rml::Vector2f translation, Rml::TextureHandle texture) override;
    void ReleaseGeometry(Rml::CompiledGeometryHandle geometry) override;

    Rml::TextureHandle LoadTexture(Rml::Vector2i& texture_dimensions, const Rml::String& source) override;
    Rml::TextureHandle GenerateTexture(Rml::Span<const Rml::byte> source, Rml::Vector2i source_dimensions) override;
    void ReleaseTexture(Rml::TextureHandle texture) override;

    void EnableScissorRegion(bool enable) override;
    void SetScissorRegion(Rml::Rectanglei region) override;

private:
    struct GpuGeometry {
        SDL_GPUBuffer* vbo{};
        SDL_GPUBuffer* ibo{};
        uint32_t indexCount{};
    };

    struct PendingBufUpload {
        SDL_GPUBuffer* dst{};
        uint32_t srcOffset{};
        uint32_t size{};
    };

    struct PendingTexUpload {
        SDL_GPUTexture* dst{};
        uint32_t srcOffset{};
        uint32_t width{};
        uint32_t height{};
    };

    struct DrawCmd {
        SDL_GPUBuffer* vbo{};
        SDL_GPUBuffer* ibo{};
        uint32_t indexCount{};
        SDL_GPUTexture* tex{};
        float hasTex{};
        float tx{};
        float ty{};
        SDL_Rect scissor{};
    };

    SDL_GPUDevice* device_{};
    SDL_GPUGraphicsPipeline* pipeline_{};
    SDL_GPUSampler* sampler_{};
    SDL_GPUTexture* whiteTex_{};

    SDL_GPUTransferBuffer* uploadStaging_{};
    uint32_t uploadStagingCap_{};
    std::vector<uint8_t> pendingBufBytes_;
    std::vector<PendingBufUpload> pendingBufUploads_;
    std::vector<uint8_t> pendingTexBytes_;
    std::vector<PendingTexUpload> pendingTexUploads_;
    std::vector<DrawCmd> frameDraws_;
    std::vector<SDL_GPUBuffer*> deferredReleaseBufs_;
    std::vector<SDL_GPUTexture*> deferredReleaseTexs_;
    std::vector<SDL_GPUBuffer*> prevReleaseBufs_;
    std::vector<SDL_GPUTexture*> prevReleaseTexs_;

    uint32_t viewW_{1};
    uint32_t viewH_{1};
    glm::mat4 proj_{1.0f};
    bool scissorEnabled_{false};
    SDL_Rect scissorRect_{};

    Rml::CompiledGeometryHandle nextGeomId_{1};
    Rml::TextureHandle nextTexId_{1};
    std::unordered_map<Rml::CompiledGeometryHandle, GpuGeometry> geoms_;
    std::unordered_map<Rml::TextureHandle, SDL_GPUTexture*> textures_;
};

} // namespace derivean::app
