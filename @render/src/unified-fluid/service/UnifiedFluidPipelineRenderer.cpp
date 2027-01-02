// Cohesive RAII GPU service (710 lines): orchestrates Unified Multi-Scale GPU Fluid Pipeline (#789 Layer A 2D
// Shallow-Water Clipmap, Layer B 3D PBF/MLS-MPM over Band A Sparse SDF, Layer C Truong & Yuksel Narrow-Range Surface),
// #724 Shoreline Water Surface Wavelets, #730 Analytic Refractive Caustics & Underwater God-Rays, and test readbacks.
#include "unified-fluid/service/UnifiedFluidPipelineRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "unified-fluid/fn/RecordUnifiedFluidRenderPasses.hpp"
#include "unified-fluid/fn/RecordUnifiedFluidSimulationPasses.hpp"
#include "unified-fluid/fn/UnifiedFluidResourceHelpers.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>

namespace derivean::render::unifiedFluid {
namespace {

[[nodiscard]] float halfBitsToFloat(std::uint16_t bits) noexcept {
    const std::uint32_t rawBits = static_cast<std::uint32_t>(bits);
    const std::uint32_t sign = (rawBits & 0x8000U) << 16U;
    const std::uint32_t exponent = (rawBits >> 10U) & 0x1FU;
    const std::uint32_t mantissa = rawBits & 0x03FFU;
    std::uint32_t floatBits = 0U;
    if (exponent == 0U) {
        if (mantissa == 0U) {
            floatBits = sign;
        } else {
            const float value = static_cast<float>(mantissa) / 1024.0f * (1.0f / 16384.0f);
            return (rawBits & 0x8000U) != 0U ? -value : value;
        }
    } else if (exponent == 31U) {
        floatBits = sign | 0x7F800000U | (mantissa << 13U);
    } else {
        floatBits = sign | ((exponent + 112U) << 23U) | (mantissa << 13U);
    }
    float output = 0.0f;
    std::memcpy(&output, &floatBits, sizeof(output));
    return output;
}

[[nodiscard]] std::uint64_t hashStaticSimulationForcing(const UnifiedFluidSimulationUniforms& uniforms,
                                                        bool hasTranslucentFluid, bool hasOpaqueFluid,
                                                        std::uint32_t dirtyFluidRingMask) noexcept {
    std::uint64_t hash = 14695981039346656037ULL;
    const auto mixWords = [&](const void* data, std::size_t byteCount) noexcept {
        const auto* bytes = static_cast<const std::uint8_t*>(data);
        for (std::size_t byteIndex = 0U; byteIndex < byteCount; ++byteIndex) {
            hash ^= bytes[byteIndex];
            hash *= 1099511628211ULL;
        }
    };
    mixWords(uniforms.currentRingOriginsSpacingAndReset, sizeof(uniforms.currentRingOriginsSpacingAndReset));
    mixWords(&uniforms.timingGravityAndAmbientTemperature, sizeof(uniforms.timingGravityAndAmbientTemperature));
    mixWords(&uniforms.waveletOriginSpanAndReset, sizeof(uniforms.waveletOriginSpanAndReset));
    mixWords(&uniforms.offshoreWaveDirectionHeightAndFrequency,
             sizeof(uniforms.offshoreWaveDirectionHeightAndFrequency));
    mixWords(&uniforms.defaultMaterialRheologyParameters, sizeof(uniforms.defaultMaterialRheologyParameters));
    mixWords(&uniforms.materialOverrideThermalParameters, sizeof(uniforms.materialOverrideThermalParameters));
    mixWords(&uniforms.materialOverrideArrheniusParameters, sizeof(uniforms.materialOverrideArrheniusParameters));
    mixWords(&uniforms.meltMaterialRheologyParameters, sizeof(uniforms.meltMaterialRheologyParameters));
    mixWords(&uniforms.meltMaterialThermalAndArrheniusParameters,
             sizeof(uniforms.meltMaterialThermalAndArrheniusParameters));
    mixWords(&uniforms.simulationFlagsAndCounts.x, sizeof(std::uint32_t) * 3U);
    const std::uint32_t flags =
        (hasTranslucentFluid ? 1U : 0U) | (hasOpaqueFluid ? 2U : 0U) | (dirtyFluidRingMask << 2U);
    mixWords(&flags, sizeof(flags));
    return hash;
}

template <typename RecordDownloadFunction>
[[nodiscard]] bool executeSynchronousTransferDownload(SDL_GPUDevice* device, std::uint32_t byteSize,
                                                      void* destinationPointer,
                                                      RecordDownloadFunction&& recordDownload) noexcept {
    if (device == nullptr || byteSize == 0U || destinationPointer == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, byteSize, 0U};
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(device, &transferInformation);
    if (transferBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(device);
    if (commands == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commands);
    recordDownload(copyPass, transferBuffer);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    bool succeeded = false;
    if (fence != nullptr) {
        SDL_WaitForGPUFences(device, true, &fence, 1U);
        SDL_ReleaseGPUFence(device, fence);
        if (const void* mapped = SDL_MapGPUTransferBuffer(device, transferBuffer, false); mapped != nullptr) {
            std::memcpy(destinationPointer, mapped, byteSize);
            SDL_UnmapGPUTransferBuffer(device, transferBuffer);
            succeeded = true;
        }
    }
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    return succeeded;
}

[[nodiscard]] bool downloadGpuBufferSynchronously(SDL_GPUDevice* device, SDL_GPUBuffer* sourceBuffer,
                                                  std::uint32_t byteSize, void* destinationPointer) noexcept {
    if (sourceBuffer == nullptr) {
        return false;
    }
    return executeSynchronousTransferDownload(
        device, byteSize, destinationPointer, [&](SDL_GPUCopyPass* copyPass, SDL_GPUTransferBuffer* transferBuffer) {
            const SDL_GPUBufferRegion sourceRegion{sourceBuffer, 0U, byteSize};
            const SDL_GPUTransferBufferLocation destinationLocation{transferBuffer, 0U};
            SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
        });
}

[[nodiscard]] bool downloadGpuTextureRegionSynchronously(SDL_GPUDevice* device, SDL_GPUTexture* sourceTexture,
                                                         std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                         std::uint32_t bytesPerPixel,
                                                         void* destinationPointer) noexcept {
    if (sourceTexture == nullptr || widthPixels == 0U || heightPixels == 0U || bytesPerPixel == 0U) {
        return false;
    }
    const std::uint32_t byteSize = widthPixels * heightPixels * bytesPerPixel;
    return executeSynchronousTransferDownload(
        device, byteSize, destinationPointer, [&](SDL_GPUCopyPass* copyPass, SDL_GPUTransferBuffer* transferBuffer) {
            const SDL_GPUTextureRegion sourceRegion{
                .texture = sourceTexture,
                .mip_level = 0U,
                .layer = 0U,
                .x = 0U,
                .y = 0U,
                .z = 0U,
                .w = widthPixels,
                .h = heightPixels,
                .d = 1U,
            };
            const SDL_GPUTextureTransferInfo destinationTransfer{
                .transfer_buffer = transferBuffer,
                .offset = 0U,
                .pixels_per_row = widthPixels,
                .rows_per_layer = heightPixels,
            };
            SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationTransfer);
        });
}

} // namespace

UnifiedFluidPipelineRenderer::~UnifiedFluidPipelineRenderer() {
    release();
}

bool UnifiedFluidPipelineRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    graphicsDevice_ = &graphicsDevice;
    device_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    nearestClampSampler_ = graphicsDevice.nearestClampSampler();
    if (device_ == nullptr || linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr) {
        release();
        return false;
    }
    pipelines_ = acquireUnifiedFluidPipelineSet(graphicsDevice);
    if (!pipelines_.isComplete()) {
        release();
        return false;
    }
    return true;
}

void UnifiedFluidPipelineRenderer::release() noexcept {
    releaseUnifiedFluidResources(device_, resources_);
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    linearClampSampler_ = nearestClampSampler_ = nullptr;
    pipelines_ = {};
    ringPlacementCache_ = {};
    stagedRingPlacementCache_ = {};
    activeFrameIdentity_ = {};
    stagedFrameIdentity_ = {};
    lastSimulationUniforms_ = {};
    samplingUniforms_ = {};
    observerSubmersion_ = {};
    telemetry_ = {};
    lastElapsedSimulationSeconds_ = stagedLastElapsedSimulationSeconds_ = 0.0;
    hasLastElapsedSimulationSeconds_ = stagedHasLastElapsedSimulationSeconds_ = false;
    lastStaticForcingSignature_ = stagedStaticForcingSignature_ = 0U;
    simulationStepCounter_ = stagedSimulationStepCounter_ = 0U;
    simulationResourcesAllocated_ = fallbacksInitialized_ = pendingFallbacksInitialization_ = false;
    shallowWaterInitialized_ = stagedShallowWaterInitialized_ = false;
    waveletsInitialized_ = stagedWaveletsInitialized_ = false;
    particlesInitialized_ = stagedParticlesInitialized_ = false;
    shallowWaterStateInBufferA_ = stagedShallowWaterStateInBufferA_ = true;
    waveletSpectrumInBufferA_ = stagedWaveletSpectrumInBufferA_ = true;
    lastShallowWaterActive_ = stagedShallowWaterActive_ = false;
    lastShorelineWaveletsActive_ = stagedShorelineWaveletsActive_ = false;
    hasInjectedTransientFluid_ = stagedHasInjectedTransientFluid_ = false;
    hasActiveClipmapFlowVelocity_ = stagedHasActiveClipmapFlowVelocity_ = false;
    hasActiveCausticForcing_ = false;
    hasPotentialActiveThreeDimensionalParticles_ = stagedHasPotentialActiveThreeDimensionalParticles_ = false;
    activeThreeDimensionalParticlesThisFrame_ = false;
    pendingSubmissionActive_ = false;
}

void UnifiedFluidPipelineRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted) {
        if (pendingFallbacksInitialization_) {
            fallbacksInitialized_ = true;
        }
        if (pendingSubmissionActive_) {
            ringPlacementCache_ = stagedRingPlacementCache_;
            activeFrameIdentity_ = stagedFrameIdentity_;
            lastElapsedSimulationSeconds_ = stagedLastElapsedSimulationSeconds_;
            hasLastElapsedSimulationSeconds_ = stagedHasLastElapsedSimulationSeconds_;
            simulationStepCounter_ = stagedSimulationStepCounter_;
            shallowWaterInitialized_ = stagedShallowWaterInitialized_;
            waveletsInitialized_ = stagedWaveletsInitialized_;
            particlesInitialized_ = stagedParticlesInitialized_;
            shallowWaterStateInBufferA_ = stagedShallowWaterStateInBufferA_;
            waveletSpectrumInBufferA_ = stagedWaveletSpectrumInBufferA_;
            lastStaticForcingSignature_ = stagedStaticForcingSignature_;
            lastShallowWaterActive_ = stagedShallowWaterActive_;
            lastShorelineWaveletsActive_ = stagedShorelineWaveletsActive_;
            hasInjectedTransientFluid_ = stagedHasInjectedTransientFluid_;
            hasActiveClipmapFlowVelocity_ = stagedHasActiveClipmapFlowVelocity_;
            hasPotentialActiveThreeDimensionalParticles_ = stagedHasPotentialActiveThreeDimensionalParticles_;
        }
    } else {
        if (pendingFallbacksInitialization_) {
            fallbacksInitialized_ = false;
        }
        activeThreeDimensionalParticlesThisFrame_ = hasPotentialActiveThreeDimensionalParticles_;
    }
    pendingFallbacksInitialization_ = false;
    pendingSubmissionActive_ = false;
}

bool UnifiedFluidPipelineRenderer::ensureSimulationResourcesAllocated() noexcept {
    if (simulationResourcesAllocated_) {
        return true;
    }
    if (device_ == nullptr || !createUnifiedFluidSimulationResources(device_, resources_)) {
        return false;
    }
    simulationResourcesAllocated_ = true;
    return true;
}

bool UnifiedFluidPipelineRenderer::ensureFallbacksInitialized(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (fallbacksInitialized_ || pendingFallbacksInitialization_) {
        return true;
    }
    if (!clearUnifiedFluidFallbackTextures(device_, commandBuffer, resources_)) {
        return false;
    }
    pendingFallbacksInitialization_ = true;
    return true;
}

bool UnifiedFluidPipelineRenderer::stepSimulationAndWavelets(const UnifiedFluidSimulationStepInputs& inputs) noexcept {
    telemetry_ = {};
    observerSubmersion_ = {};
    hasActiveCausticForcing_ = false;
    activeThreeDimensionalParticlesThisFrame_ = false;
    if (device_ == nullptr || inputs.commandBuffer == nullptr || inputs.sparseSdfGridUniforms == nullptr ||
        inputs.columnContextClipmapBuffer == nullptr || inputs.clipmapState == nullptr) {
        samplingUniforms_ = {};
        return true;
    }

    const bool identityChanged =
        !activeFrameIdentity_.initialized || !activeFrameIdentity_.matchesSolidSurface(inputs.frameIdentity);
    const bool retainsTransientFluid =
        hasInjectedTransientFluid_ && !inputs.forceResetSimulationState && !identityChanged;
    const bool hasAnyFluidOrInjections = inputs.clipmapState->hasAnyTranslucentFluidCells ||
                                         inputs.clipmapState->hasAnyOpaqueFluidCells ||
                                         !inputs.impulseInjections.empty() || retainsTransientFluid;

    // Stage all mutable state upfront so finishSubmission(false) performs an exact rollback.
    stagedFrameIdentity_ = activeFrameIdentity_;
    stagedRingPlacementCache_ = ringPlacementCache_;
    stagedLastElapsedSimulationSeconds_ = lastElapsedSimulationSeconds_;
    stagedHasLastElapsedSimulationSeconds_ = hasLastElapsedSimulationSeconds_;
    stagedSimulationStepCounter_ = simulationStepCounter_;
    stagedShallowWaterInitialized_ = shallowWaterInitialized_;
    stagedWaveletsInitialized_ = waveletsInitialized_;
    stagedParticlesInitialized_ = particlesInitialized_;
    stagedShallowWaterStateInBufferA_ = shallowWaterStateInBufferA_;
    stagedWaveletSpectrumInBufferA_ = waveletSpectrumInBufferA_;
    stagedShallowWaterActive_ = lastShallowWaterActive_;
    stagedShorelineWaveletsActive_ = lastShorelineWaveletsActive_;
    stagedHasInjectedTransientFluid_ = hasInjectedTransientFluid_;
    stagedHasActiveClipmapFlowVelocity_ = hasActiveClipmapFlowVelocity_;
    stagedHasPotentialActiveThreeDimensionalParticles_ = hasPotentialActiveThreeDimensionalParticles_;
    stagedStaticForcingSignature_ = lastStaticForcingSignature_;

    if (!hasAnyFluidOrInjections || (!inputs.enableShallowWaterClipmap && !inputs.enableShorelineWavelets &&
                                     !inputs.enableThreeDimensionalParticles && !inputs.enableRefractiveCaustics &&
                                     !inputs.enableUnderwaterGodRays)) {
        samplingUniforms_ = {};
        if (inputs.forceResetSimulationState || identityChanged) {
            stagedFrameIdentity_ = inputs.frameIdentity;
            stagedHasInjectedTransientFluid_ = false;
            stagedHasPotentialActiveThreeDimensionalParticles_ = false;
            stagedShallowWaterInitialized_ = false;
            stagedWaveletsInitialized_ = false;
            stagedParticlesInitialized_ = false;
            pendingSubmissionActive_ = true;
        }
        return true;
    }

    stagedFrameIdentity_ = inputs.frameIdentity;
    const bool resetAllState = inputs.forceResetSimulationState || identityChanged || !ringPlacementCache_.initialized;
    if (resetAllState) {
        stagedShallowWaterInitialized_ = false;
        stagedWaveletsInitialized_ = false;
        stagedParticlesInitialized_ = false;
    }
    stagedHasInjectedTransientFluid_ =
        (!resetAllState && hasInjectedTransientFluid_) || !inputs.impulseInjections.empty();

    double elapsedSeconds = inputs.liveSurfaceElapsedSeconds;
    if (inputs.relief != nullptr && inputs.relief->localFlow != nullptr &&
        inputs.relief->localFlow->sessionElapsedSeconds > elapsedSeconds) {
        elapsedSeconds = inputs.relief->localFlow->sessionElapsedSeconds;
    }
    float stepDeltaSeconds = 0.0f;
    if (inputs.explicitStepDeltaSecondsOverride >= 0.0f) {
        stepDeltaSeconds = std::clamp(inputs.explicitStepDeltaSecondsOverride, 0.0f, 0.05f);
    } else if (!resetAllState && hasLastElapsedSimulationSeconds_ && elapsedSeconds > lastElapsedSimulationSeconds_) {
        stepDeltaSeconds = std::clamp(static_cast<float>(elapsedSeconds - lastElapsedSimulationSeconds_), 0.0f, 0.05f);
    }
    stagedLastElapsedSimulationSeconds_ = elapsedSeconds;
    stagedHasLastElapsedSimulationSeconds_ = true;

    const bool hasExplicitImpulses = !inputs.impulseInjections.empty();
    const bool hasDynamicLocalFlow =
        inputs.relief != nullptr && inputs.relief->localFlow != nullptr &&
        inputs.relief->localFlow->hasActiveMobileFlow &&
        inputs.relief->localFlow->fluidKind == engine::surfaceExplorer::SurfaceFlowFluidKind::Water;
    const bool needsDynamicEvolution = (stepDeltaSeconds > 1.0e-6f) || hasExplicitImpulses;

    // Layer B Pass 1..4 runs when impulses arrive or time advances with active 3D particles/terrain/flow
    // (strictly 0.00 ms and 0 extra Layer C VRAM on calm open ocean or frozen frames).
    const bool particleZoneActive =
        inputs.enableThreeDimensionalParticles &&
        (hasExplicitImpulses ||
         (stepDeltaSeconds > 1.0e-6f && ((!resetAllState && hasPotentialActiveThreeDimensionalParticles_) ||
                                         inputs.sparseSdfBandAActive || inputs.clipmapState->hasAnyOpaqueFluidCells ||
                                         hasDynamicLocalFlow || inputs.explicitStepDeltaSecondsOverride > 0.0f)));
    const bool runThreeDimensionalParticleStep =
        inputs.enableThreeDimensionalParticles && (particleZoneActive || inputs.forceResetSimulationState);
    if (resetAllState) {
        stagedHasPotentialActiveThreeDimensionalParticles_ = hasExplicitImpulses;
    } else if (particleZoneActive) {
        stagedHasPotentialActiveThreeDimensionalParticles_ = true;
    }
    activeThreeDimensionalParticlesThisFrame_ = stagedHasPotentialActiveThreeDimensionalParticles_;

    const bool resetShallowWater = resetAllState || !shallowWaterInitialized_;
    const bool resetWavelets = resetAllState || !waveletsInitialized_;
    const bool resetParticles = resetAllState || !particlesInitialized_;

    const UnifiedFluidSimulationUniforms simulationUniforms = buildUnifiedFluidSimulationUniforms(
        inputs, stepDeltaSeconds, static_cast<float>(elapsedSeconds), simulationStepCounter_, resetShallowWater,
        resetWavelets, resetParticles, runThreeDimensionalParticleStep, ringPlacementCache_, stagedRingPlacementCache_);
    lastSimulationUniforms_ = simulationUniforms;

    const std::uint64_t currentForcingSignature = hashStaticSimulationForcing(
        simulationUniforms, inputs.clipmapState->hasAnyTranslucentFluidCells,
        inputs.clipmapState->hasAnyOpaqueFluidCells, inputs.clipmapState->lastDirtyFluidRingMask);
    stagedStaticForcingSignature_ = currentForcingSignature;

    const bool forcingOrPlacementChanged = resetAllState || (currentForcingSignature != lastStaticForcingSignature_) ||
                                           (inputs.clipmapState->lastDirtyFluidRingMask != 0U) ||
                                           (inputs.clipmapState->lastMutatedSolidRingMask != 0U);
    const bool hasOffshoreWaveForcing = simulationUniforms.offshoreWaveDirectionHeightAndFrequency.z > 1.0e-4f;

    if (forcingOrPlacementChanged) {
        stagedHasActiveClipmapFlowVelocity_ = false;
        if (inputs.clipmapState->hasAnyTranslucentFluidCells && !inputs.clipmapState->cpuCells.empty()) {
            const std::size_t ringSide =
                std::max<std::size_t>(inputs.sparseSdfGridUniforms->clipmapDimensionsAndCounts.x, 1U);
            const std::size_t ringZeroCellCount = std::min(ringSide * ringSide, inputs.clipmapState->cpuCells.size());
            for (std::size_t cellIndex = 0U; cellIndex < ringZeroCellCount; ++cellIndex) {
                const auto& cell = inputs.clipmapState->cpuCells[cellIndex];
                if (cell.waterDepthMeters > 0.02f && cell.fluidOpticsAndVelocity.w > 0.05f) {
                    stagedHasActiveClipmapFlowVelocity_ = true;
                    break;
                }
            }
        }
    }

    if (inputs.explorer != nullptr && inputs.explorerView != nullptr) {
        observerSubmersion_ =
            evaluateObserverUnderwaterSubmersion(*inputs.explorer, *inputs.explorerView, inputs.planetRadiusMeters,
                                                 inputs.relief, inputs.sparseSdfGridUniforms, inputs.clipmapState);
    }

    const bool runShallowWaterPass =
        inputs.enableShallowWaterClipmap && (inputs.forceResetSimulationState || needsDynamicEvolution);
    const bool runWaveletsPass = inputs.enableShorelineWavelets && inputs.clipmapState->hasAnyTranslucentFluidCells &&
                                 hasOffshoreWaveForcing &&
                                 (resetWavelets || forcingOrPlacementChanged || needsDynamicEvolution);
    const bool dynamicShallowWaterDeltaActive =
        inputs.enableShallowWaterClipmap && (stepDeltaSeconds > 1.0e-6f || hasExplicitImpulses);
    const bool causticForcingActive = inputs.enableRefractiveCaustics &&
                                      inputs.clipmapState->hasAnyTranslucentFluidCells &&
                                      (hasOffshoreWaveForcing || runWaveletsPass || dynamicShallowWaterDeltaActive ||
                                       hasDynamicLocalFlow || stagedHasActiveClipmapFlowVelocity_);
    hasActiveCausticForcing_ = causticForcingActive;

    const bool needsGpuSimulationResources =
        runShallowWaterPass || runWaveletsPass || runThreeDimensionalParticleStep || causticForcingActive ||
        (inputs.enableUnderwaterGodRays && observerSubmersion_.submergedUnderwater);
    if (!needsGpuSimulationResources && !simulationResourcesAllocated_) {
        stagedShallowWaterActive_ = false;
        stagedShorelineWaveletsActive_ = false;
        samplingUniforms_ = buildUnifiedFluidSamplingUniforms(simulationUniforms, observerSubmersion_, 0U,
                                                              simulationStepCounter_, false, false);
        telemetry_.cameraSubmergedUnderwater = observerSubmersion_.submergedUnderwater;
        pendingSubmissionActive_ = true;
        return true;
    }
    if (!ensureSimulationResourcesAllocated() || !ensureFallbacksInitialized(inputs.commandBuffer)) {
        return false;
    }

    if (runShallowWaterPass || runThreeDimensionalParticleStep) {
        if (!detail::recordClearFluidParticleGridAndCountersPass(inputs.commandBuffer, pipelines_, resources_,
                                                                 simulationUniforms)) {
            return false;
        }
    }

    if (runShallowWaterPass) {
        const auto started = std::chrono::steady_clock::now();
        if (!detail::recordShallowWaterClipmapStepPasses(
                inputs.commandBuffer, pipelines_, resources_, linearClampSampler_, *inputs.sparseSdfGridUniforms,
                inputs.columnContextClipmapBuffer, inputs.liveMesoTilePoolBindings, simulationUniforms,
                shallowWaterStateInBufferA_, stagedShallowWaterStateInBufferA_)) {
            return false;
        }
        telemetry_.layerAShallowWaterEncodeMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        stagedShallowWaterActive_ = true;
        stagedShallowWaterInitialized_ = true;
    } else if (!inputs.enableShallowWaterClipmap) {
        stagedShallowWaterActive_ = false;
    }
    telemetry_.shallowWaterActive = stagedShallowWaterActive_;

    if (runWaveletsPass) {
        const auto started = std::chrono::steady_clock::now();
        if (!detail::recordShorelineWaveletPasses(inputs.commandBuffer, pipelines_, resources_, linearClampSampler_,
                                                  *inputs.sparseSdfGridUniforms, inputs.columnContextClipmapBuffer,
                                                  inputs.liveMesoTilePoolBindings, simulationUniforms,
                                                  waveletSpectrumInBufferA_, stagedWaveletSpectrumInBufferA_)) {
            return false;
        }
        telemetry_.shorelineWaveletsEncodeMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        stagedShorelineWaveletsActive_ = true;
        stagedWaveletsInitialized_ = true;
    } else if (!inputs.enableShorelineWavelets || !inputs.clipmapState->hasAnyTranslucentFluidCells ||
               !hasOffshoreWaveForcing) {
        stagedShorelineWaveletsActive_ = false;
    }
    telemetry_.shorelineWaveletsActive = stagedShorelineWaveletsActive_;

    if (runThreeDimensionalParticleStep) {
        const auto started = std::chrono::steady_clock::now();
        SDL_GPUTexture* const activeStateTexture = stagedShallowWaterStateInBufferA_
                                                       ? resources_.shallowWaterStateTextureA
                                                       : resources_.shallowWaterStateTextureB;
        if (!detail::recordThreeDimensionalParticleGridStepPasses(
                inputs.commandBuffer, pipelines_, resources_, linearClampSampler_, *inputs.sparseSdfGridUniforms,
                inputs.columnContextClipmapBuffer, inputs.sparseSdfBrickAtlasTexture,
                inputs.sparseSdfIndirectionClipmapTexture, activeStateTexture, simulationUniforms)) {
            return false;
        }
        telemetry_.layerBParticleSimulationEncodeMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        stagedParticlesInitialized_ = true;
    }

    samplingUniforms_ = buildUnifiedFluidSamplingUniforms(
        simulationUniforms, observerSubmersion_, activeThreeDimensionalParticlesThisFrame_ ? 1U : 0U,
        simulationStepCounter_, dynamicShallowWaterDeltaActive, telemetry_.shorelineWaveletsActive);
    stagedSimulationStepCounter_ = simulationStepCounter_ + 1U;
    telemetry_.shallowWaterSimulationStepCount = stagedSimulationStepCounter_;
    telemetry_.cameraSubmergedUnderwater = observerSubmersion_.submergedUnderwater;
    pendingSubmissionActive_ = true;
    return true;
}

bool UnifiedFluidPipelineRenderer::recordSubmergedCausticsPass(const UnifiedFluidSubmergedCausticsPassInputs& inputs,
                                                               SDL_GPUBuffer* sparseSdfGridStateBuffer) noexcept {
    if (device_ == nullptr || graphicsDevice_ == nullptr || !simulationResourcesAllocated_ ||
        !hasActiveCausticForcing_ || inputs.commandBuffer == nullptr || inputs.activeSceneColorTarget == nullptr ||
        inputs.visibilityDepthBuffer == nullptr || inputs.resolvedSurfaceBuffer == nullptr ||
        inputs.columnContextClipmapBuffer == nullptr || sparseSdfGridStateBuffer == nullptr ||
        inputs.oceanWaveFieldTextures == nullptr || inputs.surfaceClipmap == nullptr ||
        inputs.cameraFrameUniforms == nullptr || inputs.surfaceUniforms == nullptr || inputs.backingWidthPixels == 0U ||
        inputs.backingHeightPixels == 0U) {
        return true;
    }
    if ((samplingUniforms_.featureFlagsAndParticleCounters.x & unifiedFluidFlagRefractiveCausticsActive) == 0U) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();
    const UnifiedFluidSubmergedOpticsUniforms opticsUniforms = buildUnifiedFluidSubmergedOpticsUniforms(
        inputs.backingWidthPixels, inputs.backingHeightPixels, inputs.activeSceneViewport, inputs.nearPlaneMeters,
        inputs.farPlaneMeters, inputs.useLinearHdrPipeline, true, observerSubmersion_);
    if (!detail::recordSubmergedCausticsRenderPass(*graphicsDevice_, pipelines_, resources_, linearClampSampler_,
                                                   activeShallowWaterStateTexture(),
                                                   activeShorelineWaveletFieldTexture(), sparseSdfGridStateBuffer,
                                                   samplingUniforms_, opticsUniforms, inputs)) {
        return false;
    }
    telemetry_.submergedCausticsEncodeMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    telemetry_.submergedCausticsActive = true;
    return true;
}

bool UnifiedFluidPipelineRenderer::recordNarrowRangeSurfacePasses(
    const UnifiedFluidNarrowRangePassInputs& inputs) noexcept {
    if (device_ == nullptr || graphicsDevice_ == nullptr || !simulationResourcesAllocated_ ||
        !activeThreeDimensionalParticlesThisFrame_ || inputs.commandBuffer == nullptr ||
        inputs.activeSceneColorTarget == nullptr || inputs.cameraFrameUniforms == nullptr ||
        inputs.surfaceUniforms == nullptr || inputs.backingWidthPixels == 0U || inputs.backingHeightPixels == 0U) {
        return true;
    }
    if (!ensureUnifiedFluidNarrowRangeResources(device_, inputs.backingWidthPixels, inputs.backingHeightPixels,
                                                resources_)) {
        return false;
    }
    const auto started = std::chrono::steady_clock::now();
    if (!detail::recordNarrowRangeSurfaceReconstructionPasses(*graphicsDevice_, pipelines_, resources_,
                                                              linearClampSampler_, inputs)) {
        return false;
    }
    telemetry_.layerCNarrowRangeSurfaceEncodeMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    telemetry_.narrowRangeSurfaceActive = true;
    return true;
}

bool UnifiedFluidPipelineRenderer::recordUnderwaterGodRaysPass(
    const UnifiedFluidUnderwaterGodRaysPassInputs& inputs) noexcept {
    if (device_ == nullptr || graphicsDevice_ == nullptr || !observerSubmersion_.submergedUnderwater ||
        inputs.commandBuffer == nullptr || inputs.activeSceneColorTarget == nullptr ||
        inputs.visibilityDepthBuffer == nullptr || inputs.oceanWaveFieldTextures == nullptr ||
        inputs.surfaceClipmap == nullptr || inputs.cameraFrameUniforms == nullptr ||
        inputs.surfaceUniforms == nullptr || inputs.backingWidthPixels == 0U || inputs.backingHeightPixels == 0U) {
        return true;
    }
    if ((samplingUniforms_.featureFlagsAndParticleCounters.x & unifiedFluidFlagUnderwaterGodRaysActive) == 0U) {
        return true;
    }
    const auto started = std::chrono::steady_clock::now();
    const UnifiedFluidSubmergedOpticsUniforms opticsUniforms = buildUnifiedFluidSubmergedOpticsUniforms(
        inputs.backingWidthPixels, inputs.backingHeightPixels, inputs.activeSceneViewport, inputs.nearPlaneMeters,
        inputs.farPlaneMeters, inputs.useLinearHdrPipeline, true, observerSubmersion_);
    if (!detail::recordUnderwaterGodRaysAndExtinctionPasses(*graphicsDevice_, pipelines_, resources_,
                                                            linearClampSampler_, activeShorelineWaveletFieldTexture(),
                                                            samplingUniforms_, opticsUniforms, inputs)) {
        return false;
    }
    telemetry_.underwaterGodRaysEncodeMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool UnifiedFluidPipelineRenderer::readbackSimulationCountersSynchronously(
    std::array<std::uint32_t, unifiedFluidCounterBufferWordCount>& countersOut) noexcept {
    countersOut.fill(0U);
    if (!simulationResourcesAllocated_) {
        return false;
    }
    const bool downloaded = downloadGpuBufferSynchronously(device_, resources_.simulationCountersAndIndirectDrawBuffer,
                                                           unifiedFluidCounterBufferByteSize, countersOut.data());
    if (downloaded) {
        telemetry_.activeThreeDimensionalParticleCount = countersOut[5U];
    }
    return downloaded;
}

bool UnifiedFluidPipelineRenderer::readbackShallowWaterRingZeroSynchronously(std::vector<glm::vec4>& ringZeroCellsOut) {
    ringZeroCellsOut.clear();
    if (!simulationResourcesAllocated_) {
        return false;
    }
    const std::size_t ringZeroCellCount =
        static_cast<std::size_t>(unifiedFluidShallowWaterRingCellsPerSide) * unifiedFluidShallowWaterRingCellsPerSide;
    if (!shallowWaterInitialized_) {
        ringZeroCellsOut.assign(ringZeroCellCount, glm::vec4{0.0f});
        return true;
    }
    std::vector<glm::vec4> fullAtlas(static_cast<std::size_t>(unifiedFluidShallowWaterAtlasWidthCells) *
                                     unifiedFluidShallowWaterAtlasHeightCells);
    if (!downloadGpuTextureRegionSynchronously(device_, activeShallowWaterStateTexture(),
                                               unifiedFluidShallowWaterAtlasWidthCells,
                                               unifiedFluidShallowWaterAtlasHeightCells, 16U, fullAtlas.data())) {
        return false;
    }
    ringZeroCellsOut.resize(ringZeroCellCount);
    for (std::uint32_t row = 0U; row < unifiedFluidShallowWaterRingCellsPerSide; ++row) {
        for (std::uint32_t column = 0U; column < unifiedFluidShallowWaterRingCellsPerSide; ++column) {
            ringZeroCellsOut[static_cast<std::size_t>(row) * unifiedFluidShallowWaterRingCellsPerSide + column] =
                fullAtlas[static_cast<std::size_t>(row) * unifiedFluidShallowWaterAtlasWidthCells + column];
        }
    }
    return true;
}

bool UnifiedFluidPipelineRenderer::readbackWaveletFieldSynchronously(std::vector<glm::vec4>& waveletFieldOut) {
    waveletFieldOut.clear();
    if (!simulationResourcesAllocated_) {
        return false;
    }
    const std::size_t texelCount =
        static_cast<std::size_t>(unifiedFluidWaveletFieldCellsPerSide) * unifiedFluidWaveletFieldCellsPerSide;
    if (!waveletsInitialized_) {
        waveletFieldOut.assign(texelCount, glm::vec4{0.0f});
        return true;
    }
    std::vector<std::uint16_t> rawHalfValues(texelCount * 4U);
    if (!downloadGpuTextureRegionSynchronously(device_, resources_.waveletResolvedFieldTexture,
                                               unifiedFluidWaveletFieldCellsPerSide,
                                               unifiedFluidWaveletFieldCellsPerSide, 8U, rawHalfValues.data())) {
        return false;
    }
    waveletFieldOut.resize(texelCount);
    for (std::size_t texelIndex = 0U; texelIndex < texelCount; ++texelIndex) {
        waveletFieldOut[texelIndex] = {
            halfBitsToFloat(rawHalfValues[texelIndex * 4U + 0U]),
            halfBitsToFloat(rawHalfValues[texelIndex * 4U + 1U]),
            halfBitsToFloat(rawHalfValues[texelIndex * 4U + 2U]),
            halfBitsToFloat(rawHalfValues[texelIndex * 4U + 3U]),
        };
    }
    return true;
}

bool UnifiedFluidPipelineRenderer::readbackActiveParticlesSynchronously(std::uint32_t maximumCount,
                                                                        std::vector<GpuFluidParticle>& particlesOut) {
    particlesOut.clear();
    if (!simulationResourcesAllocated_ || maximumCount == 0U) {
        return false;
    }
    std::array<std::uint32_t, unifiedFluidCounterBufferWordCount> counters{};
    if (!readbackSimulationCountersSynchronously(counters)) {
        return false;
    }
    const std::uint32_t activeCount = std::min({counters[5U], maximumCount, unifiedFluidParticleCapacity});
    if (activeCount == 0U) {
        return true;
    }
    std::vector<std::uint32_t> activeIndices(activeCount);
    if (!downloadGpuBufferSynchronously(device_, resources_.activeParticleIndicesBuffer,
                                        activeCount * static_cast<std::uint32_t>(sizeof(std::uint32_t)),
                                        activeIndices.data())) {
        return false;
    }
    std::vector<GpuFluidParticle> allParticles(unifiedFluidParticleCapacity);
    if (!downloadGpuBufferSynchronously(
            device_, resources_.particlePoolBuffer,
            unifiedFluidParticleCapacity * static_cast<std::uint32_t>(sizeof(GpuFluidParticle)), allParticles.data())) {
        return false;
    }
    particlesOut.reserve(activeCount);
    for (const std::uint32_t particleIndex : activeIndices) {
        if (particleIndex < unifiedFluidParticleCapacity) {
            particlesOut.push_back(allParticles[particleIndex]);
        }
    }
    return true;
}

bool UnifiedFluidPipelineRenderer::readbackNarrowRangeDepthTexturesSynchronously(std::vector<float>& rawDepthOut,
                                                                                 std::vector<float>& filteredDepthOut,
                                                                                 std::uint32_t& widthOut,
                                                                                 std::uint32_t& heightOut) {
    rawDepthOut.clear();
    filteredDepthOut.clear();
    widthOut = resources_.narrowRangeBackingWidthPixels;
    heightOut = resources_.narrowRangeBackingHeightPixels;
    if (widthOut == 0U || heightOut == 0U || resources_.narrowRangeRawLinearDepthTexture == nullptr ||
        resources_.narrowRangeFilteredDepthTexture == nullptr) {
        return false;
    }
    const std::size_t pixelCount = static_cast<std::size_t>(widthOut) * static_cast<std::size_t>(heightOut);
    rawDepthOut.resize(pixelCount);
    filteredDepthOut.resize(pixelCount);
    return downloadGpuTextureRegionSynchronously(device_, resources_.narrowRangeRawLinearDepthTexture, widthOut,
                                                 heightOut, 4U, rawDepthOut.data()) &&
           downloadGpuTextureRegionSynchronously(device_, resources_.narrowRangeFilteredDepthTexture, widthOut,
                                                 heightOut, 4U, filteredDepthOut.data());
}

} // namespace derivean::render::unifiedFluid
