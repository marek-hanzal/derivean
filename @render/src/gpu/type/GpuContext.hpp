#pragma once

#include <SDL3/SDL.h>

#include <array>
#include <cstdint>
#include <string_view>

namespace derivean::render {

struct ShaderMeta {
    std::string_view resourcePath;
    SDL_GPUShaderStage stage{SDL_GPU_SHADERSTAGE_VERTEX};
    uint32_t numSamplers{};
    uint32_t numStorageTextures{};
    uint32_t numStorageBuffers{};
    uint32_t numUniformBuffers{};
};

inline constexpr int ShadowCascadeCount = 4;
inline constexpr std::array<uint32_t, ShadowCascadeCount> ShadowCascadeSizes = {2048, 2048, 1024, 1024};

// Owns the SDL_GPU device, swapchain attachment, offscreen HDR/depth/shadow targets, and shared samplers.
class GpuContext {
public:
    GpuContext() = default;
    ~GpuContext();

    GpuContext(const GpuContext&) = delete;
    GpuContext& operator=(const GpuContext&) = delete;

    bool init(SDL_Window* window);
    void destroy();
    void ensureTargets(uint32_t width, uint32_t height);

    [[nodiscard]] SDL_GPUDevice* device() const noexcept { return device_; }
    [[nodiscard]] SDL_Window* window() const noexcept { return window_; }
    [[nodiscard]] SDL_GPUTextureFormat swapchainFormat() const noexcept { return swapchainFormat_; }
    [[nodiscard]] SDL_GPUTextureFormat hdrFormat() const noexcept { return SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT; }
    [[nodiscard]] SDL_GPUTextureFormat depthFormat() const noexcept { return SDL_GPU_TEXTUREFORMAT_D32_FLOAT; }

    [[nodiscard]] SDL_GPUTexture* hdrColor() const noexcept { return hdrColor_; }
    [[nodiscard]] SDL_GPUTexture* sceneDepth() const noexcept { return sceneDepth_; }
    [[nodiscard]] SDL_GPUTexture* cloudColor() const noexcept { return cloudColor_; }
    [[nodiscard]] SDL_GPUTexture* fogColor() const noexcept { return fogColor_; }
    [[nodiscard]] SDL_GPUTexture* shadowMap(int i) const noexcept { return shadowMaps_[i]; }
    [[nodiscard]] SDL_GPUSampler* linearClamp() const noexcept { return linearClamp_; }
    [[nodiscard]] SDL_GPUSampler* linearWrap() const noexcept { return linearWrap_; }
    [[nodiscard]] SDL_GPUSampler* nearestClamp() const noexcept { return nearestClamp_; }
    [[nodiscard]] uint32_t width() const noexcept { return width_; }
    [[nodiscard]] uint32_t height() const noexcept { return height_; }

private:
    void releaseTargets();

    SDL_Window* window_{};
    SDL_GPUDevice* device_{};
    SDL_GPUTextureFormat swapchainFormat_{SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM};

    SDL_GPUTexture* hdrColor_{};
    SDL_GPUTexture* sceneDepth_{};
    SDL_GPUTexture* cloudColor_{};
    SDL_GPUTexture* fogColor_{};
    std::array<SDL_GPUTexture*, ShadowCascadeCount> shadowMaps_{};

    SDL_GPUSampler* linearClamp_{};
    SDL_GPUSampler* linearWrap_{};
    SDL_GPUSampler* nearestClamp_{};

    uint32_t width_{};
    uint32_t height_{};
};

// Loads an embedded Slang-compiled shader (MSL on macOS, DXIL on Windows) into an SDL_GPUShader.
SDL_GPUShader* loadEmbeddedShader(SDL_GPUDevice* device, const ShaderMeta& meta);

// Uploads raw RGBA8 pixels into a new sampled 2D GPU texture.
SDL_GPUTexture* createTextureRgba8(SDL_GPUDevice* device, const uint8_t* rgba, uint32_t w, uint32_t h, bool srgb = false);

// Decodes an embedded image (.jpg, .png via stb_image; .webp via libwebp) directly from binary memory into a GPU texture.
SDL_GPUTexture* loadEmbeddedTexture(SDL_GPUDevice* device, std::string_view resourcePath, bool srgb = false);

// Uploads a byte blob into a GPU buffer (graphics storage, vertex, or index).
SDL_GPUBuffer* createBufferWithData(SDL_GPUDevice* device, SDL_GPUBufferUsageFlags usage, const void* data, uint32_t size);

} // namespace derivean::render
