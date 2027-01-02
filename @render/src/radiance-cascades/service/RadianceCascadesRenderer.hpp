#pragma once

#include "radiance-cascades/constant/RadianceCascadesConstants.hpp"
#include "radiance-cascades/fn/RadianceCascadesResourceHelpers.hpp"
#include "radiance-cascades/schema/RadianceCascadesPassInputs.hpp"
#include "radiance-cascades/schema/RadianceCascadesTelemetry.hpp"
#include "radiance-cascades/schema/RadianceCascadesUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace radianceCascades {

// RAII owner for Sannikov (2023-2024) 4-level Radiance Cascades global illumination:
// builds a 4-mip fp16 scene radiance + R32F max-depth proxy, traces and merges Cascades 3 -> 2 -> 1 -> 0
// in ping-pong fp16 octahedral probe atlases with Sannikov Bilinear Fix and off-screen clipmap fallback,
// and resolves Cascade 0 via groupshared bilateral cosine-hemisphere integration into resolvedIrradianceTexture.
// Allocates fixed native-backing textures once (zero DRS reallocations, strictly <= 16 MiB total VRAM).
class RadianceCascadesRenderer final {
  public:
    RadianceCascadesRenderer() = default;
    ~RadianceCascadesRenderer();

    RadianceCascadesRenderer(const RadianceCascadesRenderer&) = delete;
    RadianceCascadesRenderer& operator=(const RadianceCascadesRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void invalidateHistory() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool ensureResources(std::uint32_t backingWidthPixels, std::uint32_t backingHeightPixels,
                                       SDL_GPUTexture* externalSceneRadiancePyramidTexture = nullptr) noexcept;

    [[nodiscard]] bool recordPass(const RadianceCascadesPassInputs& inputs) noexcept;
    [[nodiscard]] bool recordSceneProxyPass(const RadianceCascadesPassInputs& inputs) noexcept;
    [[nodiscard]] bool recordTraceMergeAndResolvePasses(const RadianceCascadesPassInputs& inputs) noexcept;

    [[nodiscard]] bool isInitialized() const noexcept {
        return device_ != nullptr && linearClampSampler_ != nullptr && nearestClampSampler_ != nullptr &&
               buildSceneProxyPipeline_ != nullptr && traceAndMergeCascadePipeline_ != nullptr &&
               resolveCascadesPipeline_ != nullptr && fallbacks_.fallbackColorTexture2d != nullptr &&
               fallbacks_.fallbackDepthTexture2d != nullptr && fallbacks_.fallbackClipmapTexture2dArray != nullptr;
    }

    [[nodiscard]] SDL_GPUTexture* outputTexture() const noexcept {
        return resources_.resolvedIrradianceTexture;
    }

    [[nodiscard]] const RadianceCascadesBackingLayout& backingLayout() const noexcept {
        return resources_.layout;
    }

    [[nodiscard]] std::uint32_t textureAllocationCount() const noexcept {
        return textureAllocationCount_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        const std::size_t totalLayoutBytes = computeRadianceCascadesAllocatedBytes(resources_.layout);
        if (totalLayoutBytes == 0ULL || resources_.ownsSceneRadiancePyramidTexture) {
            return totalLayoutBytes;
        }
        const std::size_t borrowedRadiancePyramidBytes =
            computeMipChainBytes(resources_.layout.sceneProxyWidthPixels, resources_.layout.sceneProxyHeightPixels,
                                 radianceSceneProxyMipCount, radianceColorBytesPerTexel);
        return totalLayoutBytes >= borrowedRadiancePyramidBytes ? (totalLayoutBytes - borrowedRadiancePyramidBytes)
                                                                : 0ULL;
    }

    [[nodiscard]] RadianceCascadesTelemetry telemetry() const noexcept {
        return latestTelemetry_;
    }

    void resetFrameInactive() noexcept {
        latestTelemetry_.radianceCascadesPassMilliseconds = 0.0;
        latestTelemetry_.radianceCascadesEnabled = false;
        latestTelemetry_.previousSceneColorReprojected = false;
    }

  private:
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUComputePipeline* buildSceneProxyPipeline_ = nullptr;
    SDL_GPUComputePipeline* traceAndMergeCascadePipeline_ = nullptr;
    SDL_GPUComputePipeline* resolveCascadesPipeline_ = nullptr;
    detail::RadianceCascadesBackingTextures resources_{};
    detail::RadianceCascadesFallbackTextures fallbacks_{};
    std::uint32_t textureAllocationCount_ = 0U;
    bool hasPendingHistoryCommit_ = false;
    RadianceCascadesPreviousFrameHistory committedHistory_{};
    RadianceCascadesPreviousFrameHistory pendingHistory_{};
    RadianceCascadesTelemetry latestTelemetry_{};
    RadianceCascadesFrameUniforms stagedFrameUniforms_{};
    double stagedProxyEncodeMilliseconds_ = 0.0;
    bool hasStagedSceneProxyPass_ = false;
};

} // namespace radianceCascades
} // namespace derivean::render
