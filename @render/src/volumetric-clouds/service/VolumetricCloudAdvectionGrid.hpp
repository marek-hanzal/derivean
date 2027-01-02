#pragma once

#include "volumetric-clouds/constant/VolumetricCloudSystemConstants.hpp"
#include "volumetric-clouds/fn/BuildVolumetricCloudAdvectionUniforms.hpp"
#include "volumetric-clouds/schema/VolumetricCloudAdvectionUniforms.hpp"
#include "volumetric-clouds/schema/VolumetricCloudImpulse.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace world {
struct PlanetSurfacePreparedFrame;
class SurfaceLightingClipmap;
class VolumetricPlumeRenderer;
} // namespace world

namespace volumetricClouds {

// RAII GPU service owning the toroidal 3D fp16 GPU cloud advection grid (192x192x32 R16G16_FLOAT density+moisture
// ping-pong = 9.0 MiB + 96x96x16 RGBA16F velocity+vorticity ping-pong = 2.25 MiB -> 11.25 MiB total; 0 MiB in vacuum).
// Simulates terrain-deflected mountain airflow, windward orographic condensation (cap/lenticular/ridge waterfall
// clouds), leeward Foehn drying, zero rock clipping, and interactive 3D impulses (flight wake, volcanic plumes, debug).
// References: Stam (1999); Schneider (2017, 2023 Nubis) (docs/credits.md).
class VolumetricCloudAdvectionGrid final {
  public:
    VolumetricCloudAdvectionGrid() = default;
    ~VolumetricCloudAdvectionGrid();
    VolumetricCloudAdvectionGrid(const VolumetricCloudAdvectionGrid&) = delete;
    VolumetricCloudAdvectionGrid& operator=(const VolumetricCloudAdvectionGrid&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void resetSimulationState() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool step(SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfacePreparedFrame& preparedFrame,
                            const world::SurfaceLightingClipmap* surfaceClipmap,
                            const world::VolumetricPlumeRenderer* volumetricPlumeRenderer,
                            std::span<const VolumetricCloudImpulse> explicitImpulses) noexcept;

    [[nodiscard]] SDL_GPUTexture* currentDensityVolume() const noexcept {
        return densityVolumes_[activeReadIndex_] != nullptr ? densityVolumes_[activeReadIndex_]
                                                            : fallbackDensityVolume_;
    }

    [[nodiscard]] SDL_GPUTexture* currentVelocityVolume() const noexcept {
        return velocityVolumes_[activeReadIndex_] != nullptr ? velocityVolumes_[activeReadIndex_]
                                                             : fallbackVelocityVolume_;
    }

    [[nodiscard]] SDL_GPUSampler* linearClampSampler() const noexcept {
        return linearClampSampler_;
    }

    [[nodiscard]] const VolumetricCloudAdvectionSamplingUniforms& samplingUniforms() const noexcept {
        return samplingUniforms_;
    }

    [[nodiscard]] bool isActiveForCurrentFrame() const noexcept {
        return samplingUniforms_.verticalMetricsAndActiveFlag.z > 0.5f && densityVolumes_[activeReadIndex_] != nullptr;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        std::size_t totalBytes = 0U;
        const std::size_t densityBytes = static_cast<std::size_t>(volumetricCloudDensityGridWidthVoxels) *
                                         static_cast<std::size_t>(volumetricCloudDensityGridDepthVoxels) *
                                         static_cast<std::size_t>(volumetricCloudDensityGridHeightVoxels) *
                                         volumetricCloudDensityGridBytesPerVoxel;
        const std::size_t velocityBytes = static_cast<std::size_t>(volumetricCloudVelocityGridWidthVoxels) *
                                          static_cast<std::size_t>(volumetricCloudVelocityGridDepthVoxels) *
                                          static_cast<std::size_t>(volumetricCloudVelocityGridHeightVoxels) *
                                          volumetricCloudVelocityGridBytesPerVoxel;
        for (SDL_GPUTexture* texture : densityVolumes_) {
            if (texture != nullptr) {
                totalBytes += densityBytes;
            }
        }
        for (SDL_GPUTexture* texture : velocityVolumes_) {
            if (texture != nullptr) {
                totalBytes += velocityBytes;
            }
        }
        return totalBytes;
    }

    [[nodiscard]] double lastStepEncodeMilliseconds() const noexcept {
        return lastStepEncodeMilliseconds_;
    }

  private:
    [[nodiscard]] bool ensureSimulationVolumesAllocated() noexcept;
    [[nodiscard]] bool ensureFallbacksInitialized(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUComputePipeline* stepVelocityPipeline_ = nullptr;
    SDL_GPUComputePipeline* stepAdvectionPipeline_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    std::array<SDL_GPUTexture*, 2U> densityVolumes_{nullptr, nullptr};
    std::array<SDL_GPUTexture*, 2U> velocityVolumes_{nullptr, nullptr};
    SDL_GPUTexture* fallbackDensityVolume_ = nullptr;
    SDL_GPUTexture* fallbackVelocityVolume_ = nullptr;
    SDL_GPUTexture* fallbackClipmapArrayTexture_ = nullptr;
    std::uint32_t activeReadIndex_ = 0U;
    std::uint32_t previousReadIndex_ = 0U;
    std::uint32_t pendingReadIndex_ = 0U;
    bool hasPendingStep_ = false;
    bool hasPendingSamplingUpdate_ = false;
    bool fallbackInitialized_ = false;
    bool pendingFallbackInitialization_ = false;
    VolumetricCloudAdvectionTrackingState tracking_{};
    VolumetricCloudAdvectionTrackingState stagedTracking_{};
    VolumetricCloudAdvectionSamplingUniforms samplingUniforms_{};
    VolumetricCloudAdvectionSamplingUniforms committedSamplingUniforms_{};
    double lastStepEncodeMilliseconds_ = 0.0;
};

} // namespace volumetricClouds
} // namespace derivean::render
