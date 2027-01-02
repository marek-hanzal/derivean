#pragma once

#include "epipolar-god-rays/constant/EpipolarGodRaysConstants.hpp"
#include "epipolar-god-rays/schema/EpipolarGodRaysPassInputs.hpp"
#include "epipolar-god-rays/schema/EpipolarGodRaysResources.hpp"
#include "epipolar-god-rays/schema/EpipolarGodRaysTelemetry.hpp"
#include "epipolar-god-rays/schema/EpipolarGodRaysUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace unifiedMemory {
class UnifiedMemoryUploadRing;
} // namespace unifiedMemory

namespace epipolarGodRays {

// RAII GPU service owning Yusov (SIGGRAPH 2013) 4-pass Epipolar Sampling Volumetric God Rays:
//   Pass 1: BuildEpipolarSlices (512x256 Reverse-Z depth sampling, discontinuity detection, source scan, compaction)
//   Pass 2: RaymarchEpipolarScattering (indirect sparse Mie+Rayleigh raymarch over VSM, clipmap, clouds, eclipse)
//   Pass 3: InterpolateEpipolarScattering (depth-aware 1D epipolar interpolation)
//   Pass 4: CompositeEpipolarGodRays (depth-aware bilateral epipolar-to-screen additive HDR composite)
// Allocates fixed 512x256 epipolar textures (~3.3 MiB) ONCE at initialization -> strictly zero DRS reallocations.
class EpipolarGodRaysRenderer final {
  public:
    EpipolarGodRaysRenderer() = default;
    ~EpipolarGodRaysRenderer();
    EpipolarGodRaysRenderer(const EpipolarGodRaysRenderer&) = delete;
    EpipolarGodRaysRenderer& operator=(const EpipolarGodRaysRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;
    void pollCompletedReadbacks() noexcept;

    [[nodiscard]] bool recordPass(const EpipolarGodRaysPassInputs& inputs) noexcept;
    [[nodiscard]] bool recordPassWithUniforms(const EpipolarGodRaysPassInputs& inputs,
                                              const EpipolarGodRaysUniforms& epipolarUniforms) noexcept;

    [[nodiscard]] bool prepareAndRecordBuildSlicesPass(const EpipolarGodRaysPassInputs& inputs,
                                                       bool& epipolarActiveOut) noexcept;
    void dispatchRaymarchIntoComputePass(SDL_GPUComputePass* computePass,
                                         const EpipolarGodRaysPassInputs& inputs) noexcept;
    [[nodiscard]] bool recordRaymarchPass(const EpipolarGodRaysPassInputs& inputs) noexcept;
    [[nodiscard]] bool recordInterpolatePass(const EpipolarGodRaysPassInputs& inputs) noexcept;
    [[nodiscard]] bool recordCompositePass(const EpipolarGodRaysPassInputs& inputs) noexcept;

    [[nodiscard]] SDL_GPUTexture* epipolarInitialScatteringTexture() const noexcept {
        return resources_.epipolarInitialScatteringTexture;
    }

    // Synchronously harvests pending GPU counter readback (used by deterministic GPU contract tests).
    [[nodiscard]] EpipolarGodRaysTelemetry readbackTelemetrySynchronously() noexcept;

    void resetFrameInactive() noexcept {
        hasPendingSubmission_ = false;
        hasPendingTelemetryRequest_ = false;
        telemetry_.epipolarGodRaysPassMilliseconds = 0.0;
        telemetry_.epipolarGodRaysActive = false;
    }

    [[nodiscard]] bool isInitialized() const noexcept {
        return device_ != nullptr && linearClampSampler_ != nullptr && nearestClampSampler_ != nullptr &&
               pipelines_.isComplete() && resources_.hasFixedResourcesComplete();
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return resources_.allocatedGpuBytes;
    }

    [[nodiscard]] std::uint32_t textureAllocationCount() const noexcept {
        return resources_.textureAllocationCount;
    }

    [[nodiscard]] EpipolarGodRaysTelemetry telemetry() const noexcept {
        return telemetry_;
    }

    [[nodiscard]] SDL_GPUTexture* epipolarInterpolatedScatteringTexture() const noexcept {
        return resources_.epipolarInterpolatedScatteringTexture;
    }

    [[nodiscard]] SDL_GPUTexture* epipolarDepthTexture() const noexcept {
        return resources_.epipolarDepthTexture;
    }

  private:
    [[nodiscard]] SDL_GPUGraphicsPipeline* resolveActiveCompositePipeline(
        const EpipolarGodRaysPassInputs& inputs) const noexcept;
    void applyCounterWordsToTelemetry(const std::array<std::uint32_t, epipolarCounterWordCount>& words) noexcept;
    void harvestTelemetryReadbackSlot(EpipolarTelemetryReadbackSlot& slot) noexcept;
    void enqueueAsyncTelemetryReadback() noexcept;

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    unifiedMemory::UnifiedMemoryUploadRing* uploadRing_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    EpipolarGodRaysPipelineSet pipelines_{};
    EpipolarGodRaysResources resources_{};
    EpipolarGodRaysTelemetry telemetry_{};
    EpipolarGodRaysUniforms stagedUniforms_{};
    double stagedEncodeMilliseconds_ = 0.0;
    std::uint32_t nextTelemetryRingSlotIndex_ = 0U;
    bool fallbackResourcesInitialized_ = false;
    bool fallbackResourcesPendingInitialization_ = false;
    bool hasStagedAsyncComputePasses_ = false;
    bool hasPendingSubmission_ = false;
    bool hasPendingTelemetryRequest_ = false;
};

} // namespace epipolarGodRays
} // namespace derivean::render
