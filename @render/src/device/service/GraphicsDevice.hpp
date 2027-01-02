// Cohesive SDL_GPUDevice RAII service header (268 lines): window claim, swapchain pacing & HDR color-space
// negotiation, depth target, samplers, unified-memory upload ring, and thread-safe single-flight pipeline cache.
#pragma once

#include "device/fn/CachedPipelineRegistryHelpers.hpp"
#include "device/schema/DisplayHdrProperties.hpp"
#include "device/schema/DisplayOutputMode.hpp"
#include "device/schema/DisplayRefreshMetrics.hpp"
#include "device/schema/FramePacingPolicy.hpp"
#include "device/schema/ShaderLoadSpecification.hpp"
#include "device/schema/SwapchainColorSpaceCapabilities.hpp"
#include "device/schema/SwapchainColorSpaceConfiguration.hpp"
#include "device/schema/SwapchainPacingConfiguration.hpp"
#include "device/schema/SwapchainPresentCapabilities.hpp"
#include "pipeline-cache/schema/BinaryPipelineCacheLoadStatus.hpp"
#include "pipeline-cache/schema/PipelineCacheTelemetry.hpp"
#include "pipeline-cache/service/BinaryPipelineCache.hpp"
#include "resource/schema/EmbeddedComputePipelineSpecification.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"
#include "string-identifier/schema/StringIdentifier.hpp"
#include "string-identifier/schema/StringIdentifierHash.hpp"
#include "unified-memory/service/UnifiedMemoryUploadRing.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_gpu.h>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <mutex>
#include <unordered_map>
#include <unordered_set>

namespace derivean::render::device {

// RAII owner for the native SDL_GPUDevice, window claim, depth render target, samplers,
// thread-safe single-flight pipeline cache, and persistent binary pipeline cache state.
class GraphicsDevice {
  public:
    GraphicsDevice() = default;
    ~GraphicsDevice();

    GraphicsDevice(const GraphicsDevice&) = delete;
    GraphicsDevice& operator=(const GraphicsDevice&) = delete;

    bool initialize(SDL_Window* window, bool enableGpuValidation = false,
                    const pipelineCache::BinaryPipelineCacheConfiguration& cacheConfiguration = {});
    void shutdown() noexcept;
    bool configureSwapchainPacing(FramePacingPolicy policy) noexcept;
    bool configureSwapchainColorSpace(HighDynamicRangePreference preference,
                                      bool allowHiddenWindowHighDynamicRange = false) noexcept;
    DisplayRefreshMetrics refreshDisplayMetrics() noexcept;
    SwapchainColorSpaceConfiguration refreshDisplayColorSpace() noexcept;
    void releaseMismatchedDepth(std::uint32_t widthPixels, std::uint32_t heightPixels) noexcept;
    [[nodiscard]] SDL_GPUTexture* prepareDepthTarget(
        std::uint32_t widthPixels, std::uint32_t heightPixels,
        decltype(&SDL_CreateGPUTexture) createTexture = SDL_CreateGPUTexture);

    SDL_GPUShader* createEmbeddedShader(const ShaderLoadSpecification& specification) const;
    SDL_GPUComputePipeline* createEmbeddedComputePipeline(
        const terrain::EmbeddedComputePipelineSpecification& specification) const;
    SDL_GPUComputePipeline* acquireCachedComputePipeline(
        const terrain::EmbeddedComputePipelineSpecification& specification) const;
    SDL_GPUComputePipeline* acquireCachedTerrainComputePipeline(
        const terrain::EmbeddedComputePipelineSpecification& specification) const;

    SDL_GPUGraphicsPipeline* acquireCachedGraphicsPipeline(
        engine::stringIdentifier::StringIdentifier cacheIdentifier, SDL_GPUTextureFormat colorFormat,
        const std::function<SDL_GPUGraphicsPipeline*(SDL_GPUDevice*)>& pipelineBuilder) const;

    SDL_GPUGraphicsPipeline* acquireCachedGraphicsPipeline(
        engine::stringIdentifier::CompileTimeStringIdentifier cacheIdentifier, SDL_GPUTextureFormat colorFormat,
        const std::function<SDL_GPUGraphicsPipeline*(SDL_GPUDevice*)>& pipelineBuilder) const;

    SDL_GPUTexture* createTextureRgba8(const std::uint8_t* pixelData, std::uint32_t widthPixels,
                                       std::uint32_t heightPixels) const;

    void registerPreShutdownHook(void (*preShutdownCallback)(void*) noexcept, void* preShutdownContext) const noexcept;
    void clearPreShutdownHook() const noexcept;
    bool flushBinaryPipelineCacheToDisk() const;
    void recordFirstSurfaceFrameCompilation(std::uint64_t compiledPipelineCount,
                                            double compileStutterMilliseconds) const noexcept;

    [[nodiscard]] pipelineCache::PipelineCompilationSnapshot pipelineCompilationSnapshot() const noexcept {
        return binaryPipelineCache_.compilationSnapshot();
    }

    [[nodiscard]] pipelineCache::PipelineCacheTelemetry pipelineCacheTelemetry() const noexcept {
        return binaryPipelineCache_.snapshotTelemetry();
    }

    [[nodiscard]] const pipelineCache::BinaryPipelineCache& binaryPipelineCache() const noexcept {
        return binaryPipelineCache_;
    }

    [[nodiscard]] unifiedMemory::UnifiedMemoryUploadRing& unifiedMemoryUploadRing() const noexcept {
        return unifiedMemoryUploadRing_;
    }

    [[nodiscard]] const unifiedMemory::UnifiedMemoryCapabilities& unifiedMemoryCapabilities() const noexcept {
        return unifiedMemoryUploadRing_.capabilities();
    }

    [[nodiscard]] unifiedMemory::UnifiedMemoryUploadTelemetry unifiedMemoryTelemetry() const noexcept {
        return unifiedMemoryUploadRing_.lastCompletedFrameTelemetry();
    }

    void setUnifiedMemoryPathOverride(unifiedMemory::UnifiedMemoryPathOverride pathOverride) const noexcept {
        unifiedMemoryUploadRing_.setPathOverride(pathOverride);
    }

    void beginFrameUploadEpoch() const noexcept {
        unifiedMemoryUploadRing_.beginFrameUploadEpoch();
    }

    void finishFrameUploadSubmission(bool wasSubmitted, SDL_GPUFence* ownedCompletionFence = nullptr) const noexcept {
        unifiedMemoryUploadRing_.finishFrameUploadSubmission(wasSubmitted, ownedCompletionFence);
    }

    SDL_GPUDevice* deviceHandle() const noexcept {
        return gpuDevice_;
    }

    SDL_Window* windowHandle() const noexcept {
        return window_;
    }

    SDL_GPUTextureFormat swapchainFormat() const noexcept {
        return swapchainFormat_;
    }

    [[nodiscard]] SDL_GPUTextureFormat swapchainTextureFormat() const noexcept {
        return swapchainFormat_;
    }

    [[nodiscard]] SDL_GPUSwapchainComposition swapchainComposition() const noexcept {
        return swapchainColorSpaceConfiguration_.swapchainComposition;
    }

    [[nodiscard]] DisplayOutputMode activeHdrOutputMode() const noexcept {
        return swapchainColorSpaceConfiguration_.activeOutputMode;
    }

    [[nodiscard]] float displayHdrHeadroom() const noexcept {
        return swapchainColorSpaceConfiguration_.displayHdrHeadroom;
    }

    [[nodiscard]] float displayPeakLuminanceNits() const noexcept {
        return swapchainColorSpaceConfiguration_.displayPeakLuminanceNits;
    }

    [[nodiscard]] float sdrPaperWhiteNits() const noexcept {
        return swapchainColorSpaceConfiguration_.sdrPaperWhiteNits;
    }

    [[nodiscard]] HighDynamicRangePreference highDynamicRangePreference() const noexcept {
        return highDynamicRangePreference_;
    }

    [[nodiscard]] DisplayRefreshMetrics displayRefreshMetrics() const noexcept {
        return displayRefreshMetrics_;
    }

    [[nodiscard]] SwapchainPresentCapabilities swapchainPresentCapabilities() const noexcept {
        return swapchainPresentCapabilities_;
    }

    [[nodiscard]] SwapchainPacingConfiguration swapchainPacingConfiguration() const noexcept {
        return swapchainPacingConfiguration_;
    }

    [[nodiscard]] SwapchainColorSpaceCapabilities swapchainColorSpaceCapabilities() const noexcept {
        return swapchainColorSpaceCapabilities_;
    }

    [[nodiscard]] DisplayHdrProperties displayHdrProperties() const noexcept {
        return displayHdrProperties_;
    }

    [[nodiscard]] SwapchainColorSpaceConfiguration swapchainColorSpaceConfiguration() const noexcept {
        return swapchainColorSpaceConfiguration_;
    }

    SDL_GPUTexture* depthTexture() const noexcept {
        return depthTexture_;
    }

    SDL_GPUSampler* linearClampSampler() const noexcept {
        return linearClampSampler_;
    }

    SDL_GPUSampler* nearestClampSampler() const noexcept {
        return nearestClampSampler_;
    }

    std::uint32_t depthWidthPixels() const noexcept {
        return depthWidthPixels_;
    }

    std::uint32_t depthHeightPixels() const noexcept {
        return depthHeightPixels_;
    }

    [[nodiscard]] bool gpuValidationEnabled() const noexcept {
        return gpuValidationEnabled_;
    }

    [[nodiscard]] std::size_t depthTargetAllocatedGpuBytes() const noexcept {
        return depthTexture_ != nullptr
                   ? static_cast<std::size_t>(depthWidthPixels_) * static_cast<std::size_t>(depthHeightPixels_) * 4ULL
                   : 0U;
    }

  private:
    [[nodiscard]] bool applySwapchainParameters(
        SwapchainPacingConfiguration targetPacingConfiguration,
        SwapchainColorSpaceConfiguration targetColorSpaceConfiguration) noexcept;
    [[nodiscard]] SDL_GPUComputePipeline* acquireCachedComputePipelineInternal(
        const terrain::EmbeddedComputePipelineSpecification& specification, bool isTerrainBundle) const;

    SDL_Window* window_ = nullptr;
    SDL_GPUDevice* gpuDevice_ = nullptr;
    SDL_GPUTextureFormat swapchainFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    DisplayRefreshMetrics displayRefreshMetrics_{};
    SwapchainPresentCapabilities swapchainPresentCapabilities_{};
    SwapchainPacingConfiguration swapchainPacingConfiguration_{};
    SwapchainColorSpaceCapabilities swapchainColorSpaceCapabilities_{};
    DisplayHdrProperties displayHdrProperties_{};
    SwapchainColorSpaceConfiguration swapchainColorSpaceConfiguration_{};
    HighDynamicRangePreference highDynamicRangePreference_ = HighDynamicRangePreference::Automatic;
    bool allowHiddenWindowHighDynamicRange_ = false;
    bool swapchainParametersApplied_ = false;
    SDL_GPUTexture* depthTexture_ = nullptr;
    SDL_GPUSampler* linearClampSampler_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    std::uint32_t depthWidthPixels_ = 0;
    std::uint32_t depthHeightPixels_ = 0;
    bool gpuValidationEnabled_ = false;

    mutable std::mutex preShutdownHookMutex_;
    mutable void (*preShutdownCallback_)(void*) noexcept = nullptr;
    mutable void* preShutdownContext_ = nullptr;

    mutable pipelineCache::BinaryPipelineCache binaryPipelineCache_;
    mutable unifiedMemory::UnifiedMemoryUploadRing unifiedMemoryUploadRing_;

    mutable std::mutex shaderDigestCacheMutex_;
    mutable std::unordered_map<engine::stringIdentifier::StringIdentifier, detail::EmbeddedShaderDigestRecord,
                               engine::stringIdentifier::StringIdentifierHash>
        shaderDigestCache_;

    mutable std::mutex pipelineCacheMutex_;
    mutable std::condition_variable pipelineCacheCondition_;
    mutable std::unordered_map<engine::stringIdentifier::StringIdentifier, SDL_GPUGraphicsPipeline*,
                               engine::stringIdentifier::StringIdentifierHash>
        graphicsPipelineCache_;
    mutable std::unordered_set<engine::stringIdentifier::StringIdentifier,
                               engine::stringIdentifier::StringIdentifierHash>
        inFlightGraphicsPipelineKeys_;
    mutable std::unordered_map<engine::stringIdentifier::StringIdentifier, SDL_GPUComputePipeline*,
                               engine::stringIdentifier::StringIdentifierHash>
        computePipelineCache_;
    mutable std::unordered_set<engine::stringIdentifier::StringIdentifier,
                               engine::stringIdentifier::StringIdentifierHash>
        inFlightComputePipelineKeys_;
};

} // namespace derivean::render::device
