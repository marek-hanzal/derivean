#pragma once

#include "aurora-airglow/fn/BuildAuroraAirglowUniforms.hpp"
#include "aurora-airglow/schema/AuroraAirglowTelemetry.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace world {
struct PlanetSurfacePreparedFrame;
struct PlanetSurfaceSkyUniforms;
} // namespace world

namespace auroraAirglow {

// RAII owner for physically-based polar aurora borealis/australis and mesopause night-sky airglow compute passes:
// - Half-resolution (<= 640x360) blue-noise-jittered temporally reprojected sky curtain layer for PlanetSurfaceSky.
// - 128x128 octahedral upper-hemisphere radiance map for crisp 1-tap ocean/fjord/lake reflections.
// - 5-lobe (80 B) directional cosine-weighted irradiance buffer for zero-sampler-overhead terrain & snowpack GI.
// Lazily allocates all working targets only on emission-eligible twilight/night frames (0.00 ms and 0 working bytes
// on vacuum worlds and sunlit daytime frames).
class AuroraAirglowRenderer final {
  public:
    AuroraAirglowRenderer() = default;
    ~AuroraAirglowRenderer();
    AuroraAirglowRenderer(const AuroraAirglowRenderer&) = delete;
    AuroraAirglowRenderer& operator=(const AuroraAirglowRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;
    void resetFrameInactive() noexcept;

    [[nodiscard]] bool prepareAndRecordPasses(SDL_GPUCommandBuffer* commandBuffer,
                                              const world::PlanetSurfacePreparedFrame& preparedFrame,
                                              const world::PlanetSurfaceSkyUniforms& skyUniforms,
                                              std::uint32_t viewportWidthPixels,
                                              std::uint32_t viewportHeightPixels) noexcept;

    [[nodiscard]] SDL_GPUTexture* skyLayerTextureOrFallback() const noexcept {
        return (activeThisFrame_ && layerTextures_[currentWriteIndex_] != nullptr) ? layerTextures_[currentWriteIndex_]
                                                                                   : fallbackBlackTexture_;
    }

    [[nodiscard]] SDL_GPUTexture* hemisphereRadianceTextureOrFallback() const noexcept {
        return (activeThisFrame_ && hemisphereRadianceTexture_ != nullptr) ? hemisphereRadianceTexture_
                                                                           : fallbackBlackTexture_;
    }

    [[nodiscard]] SDL_GPUBuffer* ambientIrradianceLobesBufferOrFallback() const noexcept {
        return (activeThisFrame_ && irradianceLobesBuffer_ != nullptr) ? irradianceLobesBuffer_
                                                                       : fallbackZeroLobesBuffer_;
    }

    [[nodiscard]] bool isActiveForCurrentFrame() const noexcept {
        return activeThisFrame_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept;
    [[nodiscard]] AuroraAirglowTelemetry telemetry() const noexcept;

  private:
    [[nodiscard]] bool ensureFallbacksUploaded(SDL_GPUCommandBuffer* commandBuffer) noexcept;
    [[nodiscard]] bool ensureActiveTargetsAllocated(SDL_GPUCommandBuffer* commandBuffer, std::uint32_t layerWidthPixels,
                                                    std::uint32_t layerHeightPixels) noexcept;
    void releaseLayerTextures() noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestRepeatSampler_ = nullptr;
    SDL_GPUComputePipeline* layerBakePipeline_ = nullptr;
    SDL_GPUComputePipeline* hemisphereBakePipeline_ = nullptr;
    SDL_GPUComputePipeline* irradianceReducePipeline_ = nullptr;

    SDL_GPUTexture* fallbackBlackTexture_ = nullptr;
    SDL_GPUBuffer* fallbackZeroLobesBuffer_ = nullptr;
    SDL_GPUTexture* blueNoiseTexture_ = nullptr;
    std::array<SDL_GPUTexture*, 2U> layerTextures_{nullptr, nullptr};
    SDL_GPUTexture* hemisphereRadianceTexture_ = nullptr;
    SDL_GPUBuffer* irradianceLobesBuffer_ = nullptr;

    std::uint32_t layerWidthPixels_ = 0U;
    std::uint32_t layerHeightPixels_ = 0U;
    std::uint32_t currentWriteIndex_ = 0U;
    bool fallbacksUploaded_ = false;
    bool pendingFallbacksUpload_ = false;
    bool blueNoiseUploaded_ = false;
    bool pendingBlueNoiseUpload_ = false;
    bool activeThisFrame_ = false;
    bool pendingCommitHistory_ = false;
    AuroraTemporalCameraState committedHistory_{};
    AuroraTemporalCameraState stagedHistory_{};
    std::uint32_t committedWriteIndex_ = 0U;
    double lastEncodeMilliseconds_ = 0.0;
};

} // namespace auroraAirglow
} // namespace derivean::render
