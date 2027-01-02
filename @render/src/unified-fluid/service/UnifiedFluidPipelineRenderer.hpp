#pragma once

#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "unified-fluid/constant/UnifiedFluidConstants.hpp"
#include "unified-fluid/fn/AcquireUnifiedFluidPipelines.hpp"
#include "unified-fluid/fn/BuildUnifiedFluidUniforms.hpp"
#include "unified-fluid/schema/UnifiedFluidParticle.hpp"
#include "unified-fluid/schema/UnifiedFluidPassInputs.hpp"
#include "unified-fluid/schema/UnifiedFluidResources.hpp"
#include "unified-fluid/schema/UnifiedFluidSamplingUniforms.hpp"
#include "unified-fluid/schema/UnifiedFluidSimulationUniforms.hpp"
#include "unified-fluid/schema/UnifiedFluidTelemetry.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render {
namespace device {
class GraphicsDevice;
} // namespace device

namespace unifiedFluid {

// Cohesive RAII GPU service owning the Unified Multi-Scale GPU Fluid Pipeline (#789), Shoreline Water Surface Wavelets
// (#724), and Analytic Refractive Water Caustics & Underwater Volumetric God-Rays (#730).
// All simulation resources allocate lazily on first active fluid frame; Layer C screen-space narrow-range textures
// allocate lazily at backing depth dimensions ONLY when 3D fluid particles are active (0 extra VRAM on calm scenes,
// zero DRS reallocations).
class UnifiedFluidPipelineRenderer final {
  public:
    UnifiedFluidPipelineRenderer() = default;
    ~UnifiedFluidPipelineRenderer();
    UnifiedFluidPipelineRenderer(const UnifiedFluidPipelineRenderer&) = delete;
    UnifiedFluidPipelineRenderer& operator=(const UnifiedFluidPipelineRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    [[nodiscard]] bool stepSimulationAndWavelets(const UnifiedFluidSimulationStepInputs& inputs) noexcept;

    [[nodiscard]] bool recordSubmergedCausticsPass(const UnifiedFluidSubmergedCausticsPassInputs& inputs,
                                                   SDL_GPUBuffer* sparseSdfGridStateBuffer) noexcept;

    [[nodiscard]] bool recordNarrowRangeSurfacePasses(const UnifiedFluidNarrowRangePassInputs& inputs) noexcept;

    [[nodiscard]] bool recordUnderwaterGodRaysPass(const UnifiedFluidUnderwaterGodRaysPassInputs& inputs) noexcept;

    // Synchronous readback diagnostics for deterministic GPU contract tests (never called on the live render loop).
    [[nodiscard]] bool readbackSimulationCountersSynchronously(
        std::array<std::uint32_t, unifiedFluidCounterBufferWordCount>& countersOut) noexcept;
    [[nodiscard]] bool readbackShallowWaterRingZeroSynchronously(std::vector<glm::vec4>& ringZeroCellsOut);
    [[nodiscard]] bool readbackWaveletFieldSynchronously(std::vector<glm::vec4>& waveletFieldOut);
    [[nodiscard]] bool readbackActiveParticlesSynchronously(std::uint32_t maximumCount,
                                                            std::vector<GpuFluidParticle>& particlesOut);
    [[nodiscard]] bool readbackNarrowRangeDepthTexturesSynchronously(std::vector<float>& rawDepthOut,
                                                                     std::vector<float>& filteredDepthOut,
                                                                     std::uint32_t& widthOut, std::uint32_t& heightOut);

    [[nodiscard]] SDL_GPUTexture* activeShallowWaterStateTexture() const noexcept {
        const bool shallowWaterReady =
            pendingSubmissionActive_ ? stagedShallowWaterInitialized_ : shallowWaterInitialized_;
        if (!simulationResourcesAllocated_ || !shallowWaterReady) {
            return resources_.fallbackFloatFourTexture2d;
        }
        const bool useBufferA =
            pendingSubmissionActive_ ? stagedShallowWaterStateInBufferA_ : shallowWaterStateInBufferA_;
        return useBufferA ? resources_.shallowWaterStateTextureA : resources_.shallowWaterStateTextureB;
    }

    [[nodiscard]] SDL_GPUTexture* activeShallowWaterFlowPatchTexture() const noexcept {
        const bool shallowWaterReady =
            pendingSubmissionActive_ ? stagedShallowWaterInitialized_ : shallowWaterInitialized_;
        if (!simulationResourcesAllocated_ || !shallowWaterReady) {
            return resources_.fallbackHalfFourTexture2d;
        }
        const bool useBufferA =
            pendingSubmissionActive_ ? stagedShallowWaterStateInBufferA_ : shallowWaterStateInBufferA_;
        return useBufferA ? resources_.shallowWaterFlowPatchTextureA : resources_.shallowWaterFlowPatchTextureB;
    }

    [[nodiscard]] SDL_GPUTexture* activeShorelineWaveletFieldTexture() const noexcept {
        const bool waveletsReady = pendingSubmissionActive_ ? stagedWaveletsInitialized_ : waveletsInitialized_;
        if (!simulationResourcesAllocated_ || !waveletsReady) {
            return resources_.fallbackHalfFourTexture2d;
        }
        return resources_.waveletResolvedFieldTexture;
    }

    [[nodiscard]] const UnifiedFluidSamplingUniforms& samplingUniforms() const noexcept {
        return samplingUniforms_;
    }

    [[nodiscard]] bool isInitialized() const noexcept {
        return device_ != nullptr && pipelines_.isComplete();
    }

    [[nodiscard]] bool hasActiveThreeDimensionalParticles() const noexcept {
        return activeThreeDimensionalParticlesThisFrame_;
    }

    [[nodiscard]] bool isCameraSubmergedUnderwater() const noexcept {
        return observerSubmersion_.submergedUnderwater;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return resources_.totalAllocatedGpuBytes();
    }

    [[nodiscard]] UnifiedFluidTelemetry telemetry() const noexcept {
        UnifiedFluidTelemetry snapshot = telemetry_;
        snapshot.allocatedGpuBytes = allocatedGpuBytes();
        return snapshot;
    }

  private:
    [[nodiscard]] bool ensureSimulationResourcesAllocated() noexcept;
    [[nodiscard]] bool ensureFallbacksInitialized(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    const device::GraphicsDevice* graphicsDevice_ = nullptr;
    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;

    UnifiedFluidPipelineSet pipelines_{};
    UnifiedFluidResources resources_{};
    UnifiedFluidRingPlacementCache ringPlacementCache_{};
    UnifiedFluidRingPlacementCache stagedRingPlacementCache_{};
    world::SurfaceFrameIdentity activeFrameIdentity_{};
    world::SurfaceFrameIdentity stagedFrameIdentity_{};
    UnifiedFluidSimulationUniforms lastSimulationUniforms_{};
    UnifiedFluidSamplingUniforms samplingUniforms_{};
    ObserverSubmersionSample observerSubmersion_{};
    UnifiedFluidTelemetry telemetry_{};

    double lastElapsedSimulationSeconds_ = 0.0;
    double stagedLastElapsedSimulationSeconds_ = 0.0;
    bool hasLastElapsedSimulationSeconds_ = false;
    bool stagedHasLastElapsedSimulationSeconds_ = false;
    std::uint64_t lastStaticForcingSignature_ = 0U;
    std::uint64_t stagedStaticForcingSignature_ = 0U;
    std::uint32_t simulationStepCounter_ = 0U;
    std::uint32_t stagedSimulationStepCounter_ = 0U;
    bool simulationResourcesAllocated_ = false;
    bool fallbacksInitialized_ = false;
    bool pendingFallbacksInitialization_ = false;
    bool shallowWaterInitialized_ = false;
    bool stagedShallowWaterInitialized_ = false;
    bool waveletsInitialized_ = false;
    bool stagedWaveletsInitialized_ = false;
    bool particlesInitialized_ = false;
    bool stagedParticlesInitialized_ = false;
    bool shallowWaterStateInBufferA_ = true;
    bool stagedShallowWaterStateInBufferA_ = true;
    bool waveletSpectrumInBufferA_ = true;
    bool stagedWaveletSpectrumInBufferA_ = true;
    bool lastShallowWaterActive_ = false;
    bool stagedShallowWaterActive_ = false;
    bool lastShorelineWaveletsActive_ = false;
    bool stagedShorelineWaveletsActive_ = false;
    bool hasInjectedTransientFluid_ = false;
    bool stagedHasInjectedTransientFluid_ = false;
    bool hasActiveClipmapFlowVelocity_ = false;
    bool stagedHasActiveClipmapFlowVelocity_ = false;
    bool hasActiveCausticForcing_ = false;
    bool hasPotentialActiveThreeDimensionalParticles_ = false;
    bool stagedHasPotentialActiveThreeDimensionalParticles_ = false;
    bool activeThreeDimensionalParticlesThisFrame_ = false;
    bool pendingSubmissionActive_ = false;
};

} // namespace unifiedFluid
} // namespace derivean::render
