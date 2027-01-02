#pragma once

#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <cstddef>
#include <cstdint>
#include <optional>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

class VolumetricCloudNoiseTextures;

// RAII owner for GPU atmospheric lookup textures:
//   1. Hillaire (2020) 64x36x32 aerial perspective froxel volume storing 6-band spectral inscatter + 3D cumulus
//      clouds and per-channel Beer-Lambert optical depth,
//   2. Bruneton & Neyret (2008) / Hillaire (2020) cached 256x64 2D direct Beer-Lambert transmittance lookup texture.
class AtmosphereLookupTextures final {
  public:
    AtmosphereLookupTextures() = default;
    ~AtmosphereLookupTextures();
    AtmosphereLookupTextures(const AtmosphereLookupTextures&) = delete;
    AtmosphereLookupTextures& operator=(const AtmosphereLookupTextures&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool prepareFrame(SDL_GPUCommandBuffer* commandBuffer,
                                    const PlanetSurfacePreparedFrame& preparedFrame,
                                    const VolumetricCloudNoiseTextures& volumetricCloudNoise,
                                    std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
                                    const std::optional<SDL_Rect>& viewport, bool surfaceGeometryVisible) noexcept;

    [[nodiscard]] bool prepareSamplingAndTransmittancePass(SDL_GPUCommandBuffer* commandBuffer,
                                                           const PlanetSurfacePreparedFrame& preparedFrame,
                                                           std::uint32_t targetWidthPixels,
                                                           std::uint32_t targetHeightPixels,
                                                           const std::optional<SDL_Rect>& viewport,
                                                           bool surfaceGeometryVisible) noexcept;

    [[nodiscard]] bool recordAerialPerspectiveFroxelPass(SDL_GPUCommandBuffer* commandBuffer,
                                                         const PlanetSurfacePreparedFrame& preparedFrame,
                                                         const VolumetricCloudNoiseTextures& volumetricCloudNoise,
                                                         bool surfaceGeometryVisible) noexcept;

    void bind(SDL_GPURenderPass* renderPass, std::uint32_t firstSamplerSlot) const noexcept;

    [[nodiscard]] const AtmosphereLookupSamplingUniforms& samplingUniforms() const noexcept {
        return samplingUniforms_;
    }

    [[nodiscard]] SDL_GPUTexture* directTransmittanceTexture() const noexcept {
        return directTransmittanceTexture_;
    }

    [[nodiscard]] SDL_GPUTexture* aerialOpticalDepthTexture() const noexcept {
        return aerialOpticalDepthTexture_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        const std::size_t froxelVolumeBytes = static_cast<std::size_t>(aerialPerspectiveFroxelWidthTexels) *
                                              static_cast<std::size_t>(aerialPerspectiveFroxelHeightTexels) *
                                              static_cast<std::size_t>(aerialPerspectiveFroxelDepthSlices) * 8ULL;
        const std::size_t transmittanceBytes = static_cast<std::size_t>(atmosphereDirectTransmittanceWidthTexels) *
                                               static_cast<std::size_t>(atmosphereDirectTransmittanceHeightTexels) *
                                               8ULL;
        return (aerialInscatterTexture_ != nullptr ? froxelVolumeBytes : 0U) +
               (aerialOpticalDepthTexture_ != nullptr ? froxelVolumeBytes : 0U) +
               (directTransmittanceTexture_ != nullptr ? transmittanceBytes : 0U);
    }

  private:
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUComputePipeline* froxelBakePipeline_ = nullptr;
    SDL_GPUComputePipeline* transmittanceBakePipeline_ = nullptr;
    SDL_GPUTexture* aerialInscatterTexture_ = nullptr;
    SDL_GPUTexture* aerialOpticalDepthTexture_ = nullptr;
    SDL_GPUTexture* directTransmittanceTexture_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    AtmosphereLookupSamplingUniforms samplingUniforms_{};
    AtmosphereTransmittanceBakeUniforms lastBakedTransmittanceUniforms_{};
    AtmosphereTransmittanceBakeUniforms pendingTransmittanceUniforms_{};
    bool froxelTexturesInitialized_ = false;
    bool hasPendingFroxelInitialization_ = false;
    bool transmittanceTextureBaked_ = false;
    bool hasPendingTransmittanceBake_ = false;
};

} // namespace world
} // namespace derivean::render
