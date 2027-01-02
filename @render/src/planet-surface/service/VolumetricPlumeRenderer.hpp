#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/schema/VolumetricPlumeUniforms.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "seismic-mechanics/schema/VolumetricPlumeInstance.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <array>
#include <cstdint>
#include <glm/vec4.hpp>
#include <optional>
#include <span>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

// GPU 3D raymarched volumetric impact/landslide/fissure plume pass rendered after opaque chunks with
// D32_FLOAT soft depth clipping and premultiplied linear HDR emission feeding Jimenez HDR Bloom & AgX.
class VolumetricPlumeRenderer final {
  public:
    VolumetricPlumeRenderer() = default;
    ~VolumetricPlumeRenderer();
    VolumetricPlumeRenderer(const VolumetricPlumeRenderer&) = delete;
    VolumetricPlumeRenderer& operator=(const VolumetricPlumeRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool uploadInstances(SDL_GPUCommandBuffer* commands,
                                       const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                       const engine::surfaceExplorer::SurfaceExplorerView& view, double radiusMeters,
                                       std::span<const engine::seismicMechanics::VolumetricPlumeInstance> plumes);

    [[nodiscard]] bool drawPass(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget,
                                SDL_GPUTexture* depthTexture, std::uint32_t depthWidthPixels,
                                std::uint32_t depthHeightPixels, const PlanetSurfaceUniforms& surfaceUniforms,
                                const engine::surfaceExplorer::SurfaceExplorerView& view, float nearPlaneMeters,
                                float farPlaneMeters, bool useLinearHdrPipeline,
                                const std::optional<SDL_Rect>& viewport = std::nullopt,
                                SDL_GPUTextureFormat destinationColorFormat = SDL_GPU_TEXTUREFORMAT_INVALID,
                                SDL_GPUBuffer* volumetricBeerShadowBuffer = nullptr) const noexcept;

    [[nodiscard]] std::uint32_t uploadedInstanceCount() const noexcept {
        return uploadedInstanceCount_;
    }

    static constexpr std::size_t packedWordsPerPlumeInstance = 7U;

    [[nodiscard]] std::span<const glm::vec4> packedInstanceWords() const noexcept {
        return std::span<const glm::vec4>{
            packedInstanceWords_.data(),
            static_cast<std::size_t>(uploadedInstanceCount_) * packedWordsPerPlumeInstance,
        };
    }

  private:
    static constexpr std::size_t wordsPerPlumeInstance = packedWordsPerPlumeInstance;

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUTextureFormat cachedFallbackColorFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUGraphicsPipeline* hdrPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* sdrPipeline_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUBuffer* fallbackVolumetricBeerShadowBuffer_ = nullptr;
    bool fallbackBeerShadowInitialized_ = false;
    bool pendingFallbackBeerShadowInitialization_ = false;
    std::array<glm::vec4, engine::seismicMechanics::maximumActiveVolumetricPlumes * wordsPerPlumeInstance>
        packedInstanceWords_{};
    std::uint32_t uploadedInstanceCount_ = 0U;
};

} // namespace world
} // namespace derivean::render
