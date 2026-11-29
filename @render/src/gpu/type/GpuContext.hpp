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
inline constexpr int CloudShadowCascadeCount = 2;
inline constexpr uint32_t CloudShadowSize = 512;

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
    [[nodiscard]] SDL_GPUTexture* bedColor() const noexcept { return bedColor_; }
    [[nodiscard]] SDL_GPUTexture* bedColorHalf() const noexcept { return bedColorHalf_; }
    [[nodiscard]] SDL_GPUTexture* sceneDepth() const noexcept { return sceneDepth_; }
    [[nodiscard]] SDL_GPUTexture* bedDepth() const noexcept { return bedDepth_; }
    [[nodiscard]] SDL_GPUTexture* depthHalf() const noexcept { return depthHalf_; }
    [[nodiscard]] SDL_GPUTexture* aoRaw() const noexcept { return aoRaw_; }
    [[nodiscard]] SDL_GPUTexture* aoBlur() const noexcept { return aoBlur_; }
    [[nodiscard]] SDL_GPUTexture* cloudColor() const noexcept { return cloudColor_; }
    [[nodiscard]] SDL_GPUTexture* cloudHistory(int i) const noexcept { return cloudHistory_[i]; }
    [[nodiscard]] SDL_GPUTexture* fogColor() const noexcept { return fogColor_; }
    [[nodiscard]] SDL_GPUTexture* shadowMap(int i) const noexcept { return shadowMaps_[i]; }
    [[nodiscard]] SDL_GPUTexture* cloudShadowMap(int i) const noexcept { return cloudShadowMaps_[i]; }
    [[nodiscard]] SDL_GPUSampler* linearClamp() const noexcept { return linearClamp_; }
    [[nodiscard]] SDL_GPUSampler* linearWrap() const noexcept { return linearWrap_; }
    [[nodiscard]] SDL_GPUSampler* nearestClamp() const noexcept { return nearestClamp_; }
    [[nodiscard]] uint32_t width() const noexcept { return width_; }
    [[nodiscard]] uint32_t height() const noexcept { return height_; }
    [[nodiscard]] uint32_t halfWidth() const noexcept { return width_ > 1u ? width_ / 2u : 1u; }
    [[nodiscard]] uint32_t halfHeight() const noexcept { return height_ > 1u ? height_ / 2u : 1u; }

private:
    void releaseTargets();

    SDL_Window* window_{};
    SDL_GPUDevice* device_{};
    SDL_GPUTextureFormat swapchainFormat_{SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM};

    SDL_GPUTexture* hdrColor_{};
    SDL_GPUTexture* bedColor_{};
    SDL_GPUTexture* bedColorHalf_{};
    SDL_GPUTexture* sceneDepth_{};
    SDL_GPUTexture* bedDepth_{};
    SDL_GPUTexture* depthHalf_{};
    SDL_GPUTexture* aoRaw_{};
    SDL_GPUTexture* aoBlur_{};
    SDL_GPUTexture* cloudColor_{};
    std::array<SDL_GPUTexture*, 2> cloudHistory_{};
    SDL_GPUTexture* fogColor_{};
    std::array<SDL_GPUTexture*, ShadowCascadeCount> shadowMaps_{};
    std::array<SDL_GPUTexture*, CloudShadowCascadeCount> cloudShadowMaps_{};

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

// Uploads raw RGBA8 voxels into a new sampled 3D GPU texture.
SDL_GPUTexture* createTexture3dRgba8(SDL_GPUDevice* device, const uint8_t* rgba, uint32_t w, uint32_t h, uint32_t d);

// Creates or updates a sampled 2D array texture of RGBA32F layers (weather band data).
SDL_GPUTexture* createTexture2dArrayRgba32f(SDL_GPUDevice* device, const float* rgba32f, uint32_t w, uint32_t h, uint32_t layers);
bool updateTexture2dArrayRgba32f(SDL_GPUDevice* device, SDL_GPUTexture* tex, const float* rgba32f, uint32_t w, uint32_t h, uint32_t layers);

// Records zero-stall texture uploads into an active frame copy pass using a persistent cycling transfer buffer.
bool uploadTexture2dArrayRgba32f(SDL_GPUDevice* device, SDL_GPUCopyPass* copy,
                                 SDL_GPUTransferBuffer*& staging, uint32_t& stagingCap,
                                 SDL_GPUTexture* tex, const float* rgba32f,
                                 uint32_t w, uint32_t h, uint32_t layers);
bool uploadTextureRgba8(SDL_GPUDevice* device, SDL_GPUCopyPass* copy,
                        SDL_GPUTransferBuffer*& staging, uint32_t& stagingCap,
                        SDL_GPUTexture* tex, const uint8_t* rgba, uint32_t w, uint32_t h);

// Decodes an embedded image (.jpg, .png via stb_image; .webp via libwebp) directly from binary memory into a GPU texture.
SDL_GPUTexture* loadEmbeddedTexture(SDL_GPUDevice* device, std::string_view resourcePath, bool srgb = false);

// Uploads a byte blob into a GPU buffer (graphics storage, vertex, or index).
SDL_GPUBuffer* createBufferWithData(SDL_GPUDevice* device, SDL_GPUBufferUsageFlags usage, const void* data, uint32_t size);

} // namespace derivean::render
