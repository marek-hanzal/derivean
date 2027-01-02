// Cohesion note (1021 lines): headless real-GPU contract verification suite for Issue #842 (Zero-Copy Unified Memory
// Fast-Path on Apple Silicon UMA and Windows ReBAR): verifies hardware capability detection and telemetry, bitwise
// buffer and texture parity between unified shared-memory ring uploads and forced staged fallback, 18-frame async
// 3-slot fence wrap-around stress with zero corruption under MTL_DEBUG_LAYER=1, non-surface desktop upload epoch
// rotation, unfenced window-swapchain-paced synchronization, nested epoch inner-failure preservation, and full Seed 42
// surface frame parity with before/after CPU upload timing, transfer-buffer allocation, and copy-pass measurements.
#include "GpuContractTests.hpp"

#include "SurfaceLightingFixtures.hpp"
#include "ballistic-voxels/schema/DynamicSurfaceVoxelInstance.hpp"
#include "desktop/fn/DrawDesktop.hpp"
#include "device/fn/CreateEmbeddedShaders.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "unified-memory/service/UnifiedMemoryUploadRing.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/gtc/quaternion.hpp>
#include <glm/vec3.hpp>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr double testPlanetRadiusMeters = 6'371'000.0;

class ScopedUnifiedMemoryOverrideGuard {
  public:
    ScopedUnifiedMemoryOverrideGuard(render::device::GraphicsDevice& graphicsDevice,
                                     render::unifiedMemory::UnifiedMemoryPathOverride targetOverride) noexcept
        : graphicsDevice_(graphicsDevice), previousOverride_(graphicsDevice.unifiedMemoryUploadRing().pathOverride()) {
        graphicsDevice_.setUnifiedMemoryPathOverride(targetOverride);
    }

    ~ScopedUnifiedMemoryOverrideGuard() {
        graphicsDevice_.setUnifiedMemoryPathOverride(previousOverride_);
    }

    ScopedUnifiedMemoryOverrideGuard(const ScopedUnifiedMemoryOverrideGuard&) = delete;
    ScopedUnifiedMemoryOverrideGuard& operator=(const ScopedUnifiedMemoryOverrideGuard&) = delete;

  private:
    render::device::GraphicsDevice& graphicsDevice_;
    render::unifiedMemory::UnifiedMemoryPathOverride previousOverride_;
};

[[nodiscard]] std::uint32_t deterministicPatternWord(std::uint32_t frameIndex, std::uint32_t streamIndex,
                                                     std::uint32_t wordIndex) noexcept {
    std::uint32_t state = (frameIndex + 1U) * 0x9E3779B9U ^ (streamIndex + 7U) * 0x85EBCA6BU ^ wordIndex * 0xC2B2AE35U;
    state ^= state >> 16U;
    state *= 0x7FEB352DU;
    state ^= state >> 15U;
    state *= 0x846CA68BU;
    state ^= state >> 16U;
    return state;
}

[[nodiscard]] bool downloadGpuBufferBytes(SDL_GPUDevice* gpuDevice, SDL_GPUBuffer* sourceBuffer,
                                          std::uint32_t byteCount, std::vector<std::uint8_t>& bytesOut) {
    bytesOut.clear();
    if (gpuDevice == nullptr || sourceBuffer == nullptr || byteCount == 0U) {
        return false;
    }
    const SDL_GPUTransferBufferCreateInfo downloadDescription{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, byteCount, 0U};
    SDL_GPUTransferBuffer* const downloadBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &downloadDescription);
    if (downloadBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* const commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    SDL_GPUCopyPass* const copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        SDL_ReleaseGPUTransferBuffer(gpuDevice, downloadBuffer);
        return false;
    }
    const SDL_GPUBufferRegion sourceRegion{sourceBuffer, 0U, byteCount};
    const SDL_GPUTransferBufferLocation destinationLocation{downloadBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* const fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr || !SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U)) {
        if (fence != nullptr) {
            SDL_ReleaseGPUFence(gpuDevice, fence);
        }
        SDL_ReleaseGPUTransferBuffer(gpuDevice, downloadBuffer);
        return false;
    }
    SDL_ReleaseGPUFence(gpuDevice, fence);

    const void* const mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice, downloadBuffer, false);
    if (mappedPointer != nullptr) {
        bytesOut.resize(byteCount);
        std::memcpy(bytesOut.data(), mappedPointer, byteCount);
        SDL_UnmapGPUTransferBuffer(gpuDevice, downloadBuffer);
    }
    SDL_ReleaseGPUTransferBuffer(gpuDevice, downloadBuffer);
    return bytesOut.size() == byteCount;
}

[[nodiscard]] bool downloadRgba8TextureBytes(SDL_GPUDevice* gpuDevice, SDL_GPUTexture* sourceTexture,
                                             std::uint32_t widthPixels, std::uint32_t heightPixels,
                                             std::vector<std::uint8_t>& bytesOut) {
    bytesOut.clear();
    if (gpuDevice == nullptr || sourceTexture == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return false;
    }
    const std::uint32_t alignedPixelsPerRow = (widthPixels + 63U) & ~63U;
    const std::uint32_t transferBytes = alignedPixelsPerRow * heightPixels * 4U;
    const SDL_GPUTransferBufferCreateInfo downloadDescription{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, transferBytes, 0U};
    SDL_GPUTransferBuffer* const downloadBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &downloadDescription);
    if (downloadBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* const commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    SDL_GPUCopyPass* const copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        SDL_ReleaseGPUTransferBuffer(gpuDevice, downloadBuffer);
        return false;
    }
    SDL_GPUTextureRegion sourceRegion{};
    sourceRegion.texture = sourceTexture;
    sourceRegion.w = widthPixels;
    sourceRegion.h = heightPixels;
    sourceRegion.d = 1U;
    const SDL_GPUTextureTransferInfo destinationInformation{downloadBuffer, 0U, alignedPixelsPerRow, heightPixels};
    SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationInformation);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* const fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr || !SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U)) {
        if (fence != nullptr) {
            SDL_ReleaseGPUFence(gpuDevice, fence);
        }
        SDL_ReleaseGPUTransferBuffer(gpuDevice, downloadBuffer);
        return false;
    }
    SDL_ReleaseGPUFence(gpuDevice, fence);

    const auto* const mappedBytes =
        static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(gpuDevice, downloadBuffer, false));
    if (mappedBytes != nullptr) {
        bytesOut.resize(static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels) * 4U);
        const std::size_t rowByteCount = static_cast<std::size_t>(widthPixels) * 4U;
        const std::size_t sourceRowStride = static_cast<std::size_t>(alignedPixelsPerRow) * 4U;
        for (std::uint32_t row = 0U; row < heightPixels; ++row) {
            std::memcpy(bytesOut.data() + static_cast<std::size_t>(row) * rowByteCount,
                        mappedBytes + static_cast<std::size_t>(row) * sourceRowStride, rowByteCount);
        }
        SDL_UnmapGPUTransferBuffer(gpuDevice, downloadBuffer);
    }
    SDL_ReleaseGPUTransferBuffer(gpuDevice, downloadBuffer);
    return bytesOut.size() == static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels) * 4U;
}

[[nodiscard]] bool verifyCapabilityDetection(const render::device::GraphicsDevice& graphicsDevice) {
    const auto& capabilities = graphicsDevice.unifiedMemoryCapabilities();
    bool passed =
        capabilities.frameSlotCount == render::unifiedMemory::unifiedMemoryFrameSlotCount &&
        capabilities.bufferAlignmentBytes == render::unifiedMemory::unifiedMemoryBufferPlacementAlignmentBytes &&
        capabilities.textureAlignmentBytes == render::unifiedMemory::unifiedMemoryTexturePlacementAlignmentBytes;
#if defined(__APPLE__) && (defined(__arm64__) || defined(__aarch64__))
    passed &= capabilities.architectureKind ==
                  render::unifiedMemory::UnifiedMemoryArchitectureKind::AppleSiliconUnifiedMemory &&
              capabilities.hardwareSupportsUnifiedMemory && capabilities.appleSiliconArm64 &&
              capabilities.metalUnifiedMemoryReported && capabilities.isZeroCopyFastPathCapable() &&
              capabilities.recommendedWorkingSetBytes > 0ULL;
#endif
    std::printf("[unified-memory-fast-path] capabilities: arch=%u hardwareUnified=%d appleArm64=%d metalUnified=%d "
                "winReBar=%d workingSetMiB=%.1f ringMiB=%.2f\n",
                static_cast<unsigned>(capabilities.architectureKind),
                capabilities.hardwareSupportsUnifiedMemory ? 1 : 0, capabilities.appleSiliconArm64 ? 1 : 0,
                capabilities.metalUnifiedMemoryReported ? 1 : 0, capabilities.windowsResizableBarReported ? 1 : 0,
                static_cast<double>(capabilities.recommendedWorkingSetBytes) / (1024.0 * 1024.0),
                static_cast<double>(graphicsDevice.unifiedMemoryUploadRing().allocatedGpuBytes()) / (1024.0 * 1024.0));
    return passed;
}

[[nodiscard]] bool verifyBufferAndTextureBitwiseParity(render::device::GraphicsDevice& graphicsDevice) {
    SDL_GPUDevice* const gpuDevice = graphicsDevice.deviceHandle();
    auto& uploadRing = graphicsDevice.unifiedMemoryUploadRing();

    constexpr std::uint32_t payloadWordCount = 4096U;
    constexpr std::uint32_t payloadByteCount = payloadWordCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    constexpr std::uint32_t textureSidePixels = 64U;
    constexpr std::uint32_t textureByteCount = textureSidePixels * textureSidePixels * 4U;

    std::vector<std::uint32_t> expectedBufferWords(payloadWordCount, 0U);
    for (std::uint32_t wordIndex = 0U; wordIndex < payloadWordCount; ++wordIndex) {
        expectedBufferWords[wordIndex] = deterministicPatternWord(99U, 3U, wordIndex);
    }
    std::vector<std::uint8_t> expectedTextureBytes(textureByteCount, 0U);
    for (std::uint32_t byteIndex = 0U; byteIndex < textureByteCount; ++byteIndex) {
        expectedTextureBytes[byteIndex] =
            static_cast<std::uint8_t>(deterministicPatternWord(77U, 5U, byteIndex >> 2U) >> ((byteIndex & 3U) * 8U));
    }

    const SDL_GPUBufferCreateInfo bufferDescription{SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, payloadByteCount, 0U};
    SDL_GPUBuffer* const unifiedBuffer = SDL_CreateGPUBuffer(gpuDevice, &bufferDescription);
    SDL_GPUBuffer* const stagedBuffer = SDL_CreateGPUBuffer(gpuDevice, &bufferDescription);
    SDL_GPUTextureCreateInfo textureDescription{};
    textureDescription.type = SDL_GPU_TEXTURETYPE_2D;
    textureDescription.format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
    textureDescription.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    textureDescription.width = textureSidePixels;
    textureDescription.height = textureSidePixels;
    textureDescription.layer_count_or_depth = 1U;
    textureDescription.num_levels = 1U;
    textureDescription.sample_count = SDL_GPU_SAMPLECOUNT_1;
    SDL_GPUTexture* const unifiedTexture = SDL_CreateGPUTexture(gpuDevice, &textureDescription);
    SDL_GPUTexture* const stagedTexture = SDL_CreateGPUTexture(gpuDevice, &textureDescription);
    if (unifiedBuffer == nullptr || stagedBuffer == nullptr || unifiedTexture == nullptr || stagedTexture == nullptr) {
        if (unifiedBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, unifiedBuffer);
        }
        if (stagedBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, stagedBuffer);
        }
        if (unifiedTexture != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice, unifiedTexture);
        }
        if (stagedTexture != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice, stagedTexture);
        }
        return false;
    }

    const auto uploadPair = [&](render::unifiedMemory::UnifiedMemoryPathOverride modeOverride,
                                SDL_GPUBuffer* destinationBuffer, SDL_GPUTexture* destinationTexture) {
        const ScopedUnifiedMemoryOverrideGuard guard(graphicsDevice, modeOverride);
        graphicsDevice.beginFrameUploadEpoch();
        SDL_GPUCommandBuffer* const commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
        if (commandBuffer == nullptr) {
            graphicsDevice.finishFrameUploadSubmission(false);
            return false;
        }
        auto batch = uploadRing.beginBatch();
        constexpr std::uint32_t quarterBytes = payloadByteCount / 4U;
        const auto* const sourceBytes = reinterpret_cast<const std::uint8_t*>(expectedBufferWords.data());
        bool stagedOk = batch.isActive() &&
                        batch.queueBufferUploadCopy(destinationBuffer, 0U, sourceBytes, quarterBytes, false) &&
                        batch.queueBufferUploadCopy(destinationBuffer, quarterBytes, sourceBytes + quarterBytes,
                                                    quarterBytes, false) &&
                        batch.queueBufferUploadCopy(destinationBuffer, 2U * quarterBytes,
                                                    sourceBytes + 2U * quarterBytes, 2U * quarterBytes, false);
        void* const textureWritePointer =
            stagedOk ? batch.reserveTextureUpload(destinationTexture, textureSidePixels, textureSidePixels, 1U,
                                                  textureByteCount, 0U, 0U, textureSidePixels, textureSidePixels, false)
                     : nullptr;
        if (textureWritePointer != nullptr) {
            std::memcpy(textureWritePointer, expectedTextureBytes.data(), textureByteCount);
        } else {
            stagedOk = false;
        }
        const bool flushed = stagedOk && batch.flush(commandBuffer);
        SDL_GPUFence* fence = nullptr;
        if (flushed) {
            fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        } else {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        graphicsDevice.finishFrameUploadSubmission(fence != nullptr, fence);
        return fence != nullptr;
    };

    const bool uploadedUnified =
        uploadPair(render::unifiedMemory::UnifiedMemoryPathOverride::Automatic, unifiedBuffer, unifiedTexture);
    const bool uploadedStaged =
        uploadPair(render::unifiedMemory::UnifiedMemoryPathOverride::ForceStagedFallback, stagedBuffer, stagedTexture);
    SDL_WaitForGPUIdle(gpuDevice);

    std::vector<std::uint8_t> unifiedBufferBytes{};
    std::vector<std::uint8_t> stagedBufferBytes{};
    std::vector<std::uint8_t> unifiedTextureBytes{};
    std::vector<std::uint8_t> stagedTextureBytes{};
    const bool downloadedOk =
        uploadedUnified && uploadedStaged &&
        downloadGpuBufferBytes(gpuDevice, unifiedBuffer, payloadByteCount, unifiedBufferBytes) &&
        downloadGpuBufferBytes(gpuDevice, stagedBuffer, payloadByteCount, stagedBufferBytes) &&
        downloadRgba8TextureBytes(gpuDevice, unifiedTexture, textureSidePixels, textureSidePixels,
                                  unifiedTextureBytes) &&
        downloadRgba8TextureBytes(gpuDevice, stagedTexture, textureSidePixels, textureSidePixels, stagedTextureBytes);

    SDL_ReleaseGPUBuffer(gpuDevice, unifiedBuffer);
    SDL_ReleaseGPUBuffer(gpuDevice, stagedBuffer);
    SDL_ReleaseGPUTexture(gpuDevice, unifiedTexture);
    SDL_ReleaseGPUTexture(gpuDevice, stagedTexture);

    const bool bufferParityOk =
        downloadedOk && std::memcmp(unifiedBufferBytes.data(), stagedBufferBytes.data(), payloadByteCount) == 0 &&
        std::memcmp(unifiedBufferBytes.data(), expectedBufferWords.data(), payloadByteCount) == 0;
    const bool textureParityOk =
        downloadedOk && std::memcmp(unifiedTextureBytes.data(), stagedTextureBytes.data(), textureByteCount) == 0 &&
        std::memcmp(unifiedTextureBytes.data(), expectedTextureBytes.data(), textureByteCount) == 0;
    std::printf("[unified-memory-fast-path] bitwise-parity: buffer=%d texture=%d\n", bufferParityOk ? 1 : 0,
                textureParityOk ? 1 : 0);
    return bufferParityOk && textureParityOk;
}

[[nodiscard]] bool verifyThreeSlotAsyncWrapAroundStress(render::device::GraphicsDevice& graphicsDevice) {
    const ScopedUnifiedMemoryOverrideGuard guard(graphicsDevice,
                                                 render::unifiedMemory::UnifiedMemoryPathOverride::Automatic);
    SDL_GPUDevice* const gpuDevice = graphicsDevice.deviceHandle();
    auto& uploadRing = graphicsDevice.unifiedMemoryUploadRing();

    constexpr std::uint32_t stressFrameCount = 18U;
    constexpr std::uint32_t streamsPerFrame = 3U;
    constexpr std::uint32_t wordsPerSlice = 4096U;
    constexpr std::uint32_t bytesPerSlice = wordsPerSlice * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    constexpr std::uint32_t totalStreamBufferBytes = stressFrameCount * bytesPerSlice;

    std::array<SDL_GPUBuffer*, streamsPerFrame> streamBuffers{};
    const SDL_GPUBufferCreateInfo streamDescription{SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, totalStreamBufferBytes,
                                                    0U};
    for (SDL_GPUBuffer*& buffer : streamBuffers) {
        buffer = SDL_CreateGPUBuffer(gpuDevice, &streamDescription);
        if (buffer == nullptr) {
            for (SDL_GPUBuffer* releaseTarget : streamBuffers) {
                if (releaseTarget != nullptr) {
                    SDL_ReleaseGPUBuffer(gpuDevice, releaseTarget);
                }
            }
            return false;
        }
    }

    bool submissionOk = true;
    std::uint32_t steadyStateAllocationsTotal = 0U;
    std::uint32_t minimumCoalescedCopyPassesSaved = 999U;
    std::uint64_t minimumZeroCopyBytes = UINT64_MAX;
    for (std::uint32_t frameIndex = 0U; frameIndex < stressFrameCount && submissionOk; ++frameIndex) {
        graphicsDevice.beginFrameUploadEpoch();
        SDL_GPUCommandBuffer* const commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
        if (commandBuffer == nullptr) {
            graphicsDevice.finishFrameUploadSubmission(false);
            submissionOk = false;
            break;
        }
        auto batch = uploadRing.beginBatch();
        bool frameReservedOk = batch.isActive();
        for (std::uint32_t streamIndex = 0U; streamIndex < streamsPerFrame && frameReservedOk; ++streamIndex) {
            auto* const writeWords = static_cast<std::uint32_t*>(batch.reserveBufferUpload(
                streamBuffers[streamIndex], frameIndex * bytesPerSlice, bytesPerSlice, false));
            if (writeWords == nullptr) {
                frameReservedOk = false;
                break;
            }
            for (std::uint32_t wordIndex = 0U; wordIndex < wordsPerSlice; ++wordIndex) {
                writeWords[wordIndex] = deterministicPatternWord(frameIndex, streamIndex, wordIndex);
            }
        }
        const bool flushed = frameReservedOk && batch.flush(commandBuffer);
        SDL_GPUFence* const completionFence =
            flushed ? SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer) : nullptr;
        if (!flushed) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        graphicsDevice.finishFrameUploadSubmission(completionFence != nullptr, completionFence);
        submissionOk &= (completionFence != nullptr);

        const auto telemetry = graphicsDevice.unifiedMemoryTelemetry();
        if (telemetry.completedFrameCount > render::unifiedMemory::unifiedMemoryFrameSlotCount) {
            steadyStateAllocationsTotal += telemetry.steadyStateTransferBufferAllocations;
            minimumCoalescedCopyPassesSaved =
                std::min(minimumCoalescedCopyPassesSaved, telemetry.coalescedCopyPassesSavedThisFrame);
            minimumZeroCopyBytes = std::min(minimumZeroCopyBytes, telemetry.zeroCopyBytesPerFrame);
        }
    }

    SDL_WaitForGPUIdle(gpuDevice);

    std::size_t corruptedWordCount = 0U;
    std::vector<std::uint8_t> downloadedBytes{};
    for (std::uint32_t streamIndex = 0U; streamIndex < streamsPerFrame && submissionOk; ++streamIndex) {
        if (!downloadGpuBufferBytes(gpuDevice, streamBuffers[streamIndex], totalStreamBufferBytes, downloadedBytes)) {
            submissionOk = false;
            break;
        }
        const auto* const downloadedWords = reinterpret_cast<const std::uint32_t*>(downloadedBytes.data());
        for (std::uint32_t frameIndex = 0U; frameIndex < stressFrameCount; ++frameIndex) {
            const std::size_t baseOffsetWords = static_cast<std::size_t>(frameIndex) * wordsPerSlice;
            for (std::uint32_t wordIndex = 0U; wordIndex < wordsPerSlice; ++wordIndex) {
                if (downloadedWords[baseOffsetWords + wordIndex] !=
                    deterministicPatternWord(frameIndex, streamIndex, wordIndex)) {
                    ++corruptedWordCount;
                }
            }
        }
    }

    for (SDL_GPUBuffer* releaseTarget : streamBuffers) {
        SDL_ReleaseGPUBuffer(gpuDevice, releaseTarget);
    }

    const bool fastPathCapable = graphicsDevice.unifiedMemoryCapabilities().isZeroCopyFastPathCapable();
    const bool stressOk =
        submissionOk && corruptedWordCount == 0U &&
        (!fastPathCapable || (steadyStateAllocationsTotal == 0U && minimumCoalescedCopyPassesSaved >= 2U &&
                              minimumZeroCopyBytes >= streamsPerFrame * bytesPerSlice));
    std::printf("[unified-memory-fast-path] async-wrap-stress: frames=%u corruptedWords=%zu steadyAllocs=%u "
                "minCoalescedSaved=%u minZeroCopyBytes=%llu\n",
                stressFrameCount, corruptedWordCount, steadyStateAllocationsTotal,
                minimumCoalescedCopyPassesSaved == 999U ? 0U : minimumCoalescedCopyPassesSaved,
                static_cast<unsigned long long>(minimumZeroCopyBytes == UINT64_MAX ? 0ULL : minimumZeroCopyBytes));
    return stressOk;
}

[[nodiscard]] engine::surfaceExplorer::SurfaceRelief buildSeed42BenchmarkRelief(std::uint64_t revision) {
    using namespace engine::surfaceExplorer;
    const auto grid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(3U, testPlanetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->planetSeed = 42U;
    planetary->sourceRunIdentity = 842U;
    planetary->sourceMatterRevision = revision;
    planetary->referenceRadiusMeters = testPlanetRadiusMeters;
    planetary->hasAuthoritativeSurfaceWater = false;
    planetary->cellElevationsMeters.resize(cellCount, 260.0);
    planetary->cellColumns.resize(cellCount);
    planetary->cellSurfaceTemperaturesKelvin.resize(cellCount, 282.0f);
    planetary->cellMatteAlbedoRgb.resize(cellCount, {0.31f, 0.29f, 0.27f});
    planetary->cellSlopeMagnitudes.resize(cellCount, 0.36f);
    planetary->processFields.valid = true;
    planetary->processFields.hasActiveMultiscaleLandforms = true;
    planetary->processFields.hasAtmosphere = true;
    planetary->processFields.hasSurfaceHydrosphere = true;
    planetary->processFields.cellTopographicReliefSlope.assign(cellCount, 0.48f);
    planetary->processFields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 280.0f);
    planetary->processFields.cellFineSiliciclasticThicknessMeters.assign(cellCount, 75.0f);
    planetary->processFields.cellCarbonateThicknessMeters.assign(cellCount, 45.0f);
    planetary->processFields.cellSedimentLithificationFraction.assign(cellCount, 0.85f);
    planetary->processFields.cellSoilThicknessMeters.assign(cellCount, 0.25f);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        const double ridgeMeters = 260.0 + 340.0 * std::sin(direction.coordinateX * 4.5 + direction.coordinateZ * 4.0);
        planetary->cellElevationsMeters[cellIndex] = ridgeMeters;
        planetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(ridgeMeters);
    }
    refreshPlanetarySurfaceReliefBounds(*planetary);

    SurfaceRelief relief{};
    relief.reference = makeSurfaceVoxelColumn(260.0);
    relief.planetaryCells = std::move(planetary);
    relief.sourceRunIdentity = 842U;
    relief.sourceMatterRevision = revision;
    relief.baseRevision = revision;
    relief.revision = revision;
    return relief;
}

[[nodiscard]] std::vector<engine::ballisticVoxels::DynamicSurfaceVoxelInstance> buildDynamicBouldersForFrame(
    std::uint32_t frameStep) {
    constexpr std::uint32_t boulderCount = 64U;
    std::vector<engine::ballisticVoxels::DynamicSurfaceVoxelInstance> boulders(boulderCount);
    const double verticalOffsetMeters = 0.08 * static_cast<double>(frameStep);
    for (std::uint32_t index = 0U; index < boulderCount; ++index) {
        const std::uint32_t gridColumn = index % 8U;
        const std::uint32_t gridRow = index / 8U;
        const double eastMeters = 32.0 + 2.2 * static_cast<double>(gridColumn);
        const double southMeters = -16.0 + 4.5 * static_cast<double>(gridRow);
        const double altitudeMeters = 268.0 + verticalOffsetMeters + 0.35 * static_cast<double>(index % 5U);
        const glm::dvec3 radialDirection = glm::normalize(glm::dvec3{eastMeters, testPlanetRadiusMeters, southMeters});
        boulders[index] = engine::ballisticVoxels::DynamicSurfaceVoxelInstance{
            .worldPositionMeters = radialDirection * (testPlanetRadiusMeters + altitudeMeters),
            .worldOrientation = glm::normalize(glm::quat{1.0f, 0.08f * static_cast<float>(index % 4U), 0.12f, 0.04f}),
            .voxelEdgeMeters = 0.65f + 0.05f * static_cast<float>(index % 6U),
            .matteAlbedoRgb = {0.29f, 0.27f, 0.25f},
            .temperatureKelvin = 285.0f,
            .materialSeed = 84200U + index,
        };
    }
    return boulders;
}

struct Seed42UploadBenchmarkTotals {
    bool succeeded = false;
    std::uint32_t measuredFrameCount = 0U;
    std::uint32_t steadyStateAllocations = 0U;
    std::uint32_t stagedFallbackAllocations = 0U;
    std::uint32_t mapTransferBufferCalls = 0U;
    std::uint32_t copyPassCount = 0U;
    std::uint32_t coalescedCopyPassesSaved = 0U;
    std::uint32_t elidedIdenticalUploads = 0U;
    std::uint64_t zeroCopyBytes = 0ULL;
    std::uint64_t copyPassBytesExecuted = 0ULL;
    std::uint64_t copyPassBytesSaved = 0ULL;
    double cpuUploadMicrosecondsTotal = 0.0;
    double frameTotalMillisecondsTotal = 0.0;
    PresentedFrame::Surface finalFrame{nullptr, SDL_DestroySurface};
};

[[nodiscard]] Seed42UploadBenchmarkTotals runSeed42SurfaceBenchmarkPass(
    render::device::GraphicsDevice& graphicsDevice, const render::world::SpaceSkyTextures& skyTextures,
    const engine::surfaceExplorer::SurfaceRelief& relief, const render::world::SpaceSkyLayout& skyLayout,
    render::unifiedMemory::UnifiedMemoryPathOverride modeOverride) {
    Seed42UploadBenchmarkTotals totals{};
    const ScopedUnifiedMemoryOverrideGuard overrideGuard(graphicsDevice, modeOverride);

    render::world::PlanetSurfaceRenderer renderer;
    if (!renderer.initialize(graphicsDevice)) {
        return totals;
    }

    constexpr std::uint32_t widthPixels = 640U;
    constexpr std::uint32_t heightPixels = 360U;
    constexpr std::uint32_t warmupFrames = 3U;
    constexpr std::uint32_t measuredFrames = 6U;
    SDL_GPUTexture* const depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        renderer.release();
        return totals;
    }

    render::world::PlanetSurfaceDrawOptions baseOptions{};
    baseOptions.allowProgressiveChunkStreaming = false;
    baseOptions.allowStaggeredClipmapReset = false;
    baseOptions.enableEpipolarGodRays = true;
    baseOptions.enableVirtualTerrainTexturing = true;
    baseOptions.surfaceAtmosphericPressureScale = 1.0f;
    baseOptions.atmosphericScaleHeightMeters = 8400.0f;
    baseOptions.exposureAdaptationDeltaSeconds = 0.0f;
    baseOptions.atmosphericOptics = render::world::resolveAtmosphericOpticalUniforms(1.0f, {});
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);

    for (std::uint32_t frameIndex = 0U; frameIndex < warmupFrames + measuredFrames; ++frameIndex) {
        const bool isMeasured = frameIndex >= warmupFrames;
        const std::uint32_t measuredStep = isMeasured ? (frameIndex - warmupFrames) : 0U;
        // First 3 measured frames hold camera & boulders static (tests identical-buffer elision + coalescing);
        // final 3 measured frames gently pan & advance boulders (tests active multi-subsystem unified uploads).
        const std::uint32_t motionStep = measuredStep >= 3U ? (measuredStep - 2U) : 0U;
        const auto explorer = makeTestSurfaceExplorer(true, 45.0, 0.5 * std::numbers::pi + 0.02 * motionStep, -0.08,
                                                      {static_cast<double>(motionStep) * 1.5, 0.0});
        const auto boulders = buildDynamicBouldersForFrame(motionStep);
        render::world::PlanetSurfaceDrawOptions frameOptions = baseOptions;
        frameOptions.dynamicVoxels = boulders;

        const auto frameStarted = std::chrono::steady_clock::now();
        auto surface = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                                    [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                        return renderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                             testPlanetRadiusMeters, aspectRatio, skyLayout, &relief,
                                                             frameOptions);
                                    });
        renderer.finishSubmission(static_cast<bool>(surface));
        const double frameMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frameStarted).count();
        if (!surface) {
            renderer.release();
            return totals;
        }
        if (isMeasured) {
            const auto telemetry = graphicsDevice.unifiedMemoryTelemetry();
            ++totals.measuredFrameCount;
            totals.steadyStateAllocations += telemetry.steadyStateTransferBufferAllocations;
            totals.stagedFallbackAllocations += telemetry.stagedFallbackTransferBufferAllocationsThisFrame;
            totals.mapTransferBufferCalls += telemetry.mapTransferBufferCallsThisFrame;
            totals.copyPassCount += telemetry.copyPassCountThisFrame;
            totals.coalescedCopyPassesSaved += telemetry.coalescedCopyPassesSavedThisFrame;
            totals.elidedIdenticalUploads += telemetry.elidedIdenticalUploadsThisFrame;
            totals.zeroCopyBytes += telemetry.zeroCopyBytesPerFrame;
            totals.copyPassBytesExecuted += telemetry.copyPassBytesExecutedThisFrame;
            totals.copyPassBytesSaved += telemetry.copyPassBytesSavedThisFrame;
            totals.cpuUploadMicrosecondsTotal += telemetry.cpuUploadMicrosecondsThisFrame;
            totals.frameTotalMillisecondsTotal += frameMilliseconds;
            if (frameIndex + 1U == warmupFrames + measuredFrames) {
                totals.finalFrame = std::move(surface);
            }
        }
    }

    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    renderer.release();
    totals.succeeded = (totals.measuredFrameCount == measuredFrames && static_cast<bool>(totals.finalFrame));
    return totals;
}

[[nodiscard]] bool verifySeed42SurfaceParityAndMetrics(render::device::GraphicsDevice& graphicsDevice) {
    render::world::SpaceSkyTextures skyTextures;
    if (!skyTextures.initialize(graphicsDevice)) {
        return false;
    }
    const auto relief = buildSeed42BenchmarkRelief(84201U);
    const render::world::SpaceSkyLayout skyLayout =
        makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.84, 0.42, -0.34}));

    const Seed42UploadBenchmarkTotals stagedBaseline =
        runSeed42SurfaceBenchmarkPass(graphicsDevice, skyTextures, relief, skyLayout,
                                      render::unifiedMemory::UnifiedMemoryPathOverride::ForceStagedFallback);
    const Seed42UploadBenchmarkTotals unifiedFastPath = runSeed42SurfaceBenchmarkPass(
        graphicsDevice, skyTextures, relief, skyLayout, render::unifiedMemory::UnifiedMemoryPathOverride::Automatic);
    skyTextures.release();

    if (!stagedBaseline.succeeded || !unifiedFastPath.succeeded) {
        std::fprintf(stderr, "[unified-memory-fast-path] Seed 42 A/B surface render failed.\n");
        return false;
    }

    const SDL_Surface& stagedSurface = *stagedBaseline.finalFrame;
    const SDL_Surface& unifiedSurface = *unifiedFastPath.finalFrame;
    std::uint32_t maximumChannelDifference = 0U;
    std::size_t mismatchedPixelCount = 0U;
    const bool dimensionsMatch = stagedSurface.w == unifiedSurface.w && stagedSurface.h == unifiedSurface.h;
    if (dimensionsMatch) {
        for (int row = 0; row < stagedSurface.h; ++row) {
            const auto* const stagedRow =
                static_cast<const std::uint8_t*>(stagedSurface.pixels) + row * stagedSurface.pitch;
            const auto* const unifiedRow =
                static_cast<const std::uint8_t*>(unifiedSurface.pixels) + row * unifiedSurface.pitch;
            for (int column = 0; column < stagedSurface.w; ++column) {
                std::uint32_t pixelDelta = 0U;
                for (int channel = 0; channel < 3; ++channel) {
                    const int difference = std::abs(static_cast<int>(stagedRow[column * 3 + channel]) -
                                                    static_cast<int>(unifiedRow[column * 3 + channel]));
                    pixelDelta = std::max(pixelDelta, static_cast<std::uint32_t>(difference));
                }
                if (pixelDelta > 0U) {
                    ++mismatchedPixelCount;
                    maximumChannelDifference = std::max(maximumChannelDifference, pixelDelta);
                }
            }
        }
    }

    const double divisor = static_cast<double>(std::max(stagedBaseline.measuredFrameCount, 1U));
    std::printf("[unified-memory-fast-path] Seed42 BEFORE (staged fallback, %u frames): cpuUpload=%.2fus/frame "
                "allocs=%.2f/frame maps=%.2f/frame copyPasses=%.2f/frame copyBytes=%.0fB/frame frame=%.2fms\n",
                stagedBaseline.measuredFrameCount, stagedBaseline.cpuUploadMicrosecondsTotal / divisor,
                static_cast<double>(stagedBaseline.stagedFallbackAllocations) / divisor,
                static_cast<double>(stagedBaseline.mapTransferBufferCalls) / divisor,
                static_cast<double>(stagedBaseline.copyPassCount) / divisor,
                static_cast<double>(stagedBaseline.copyPassBytesExecuted) / divisor,
                stagedBaseline.frameTotalMillisecondsTotal / divisor);
    std::printf("[unified-memory-fast-path] Seed42 AFTER  (unified memory, %u frames): cpuUpload=%.2fus/frame "
                "steadyAllocs=%u maps=%.2f/frame copyPasses=%.2f/frame coalescedSaved=%u elided=%u "
                "zeroCopyBytes=%.0fB/frame copyBytesSaved=%.0fB/frame frame=%.2fms\n",
                unifiedFastPath.measuredFrameCount, unifiedFastPath.cpuUploadMicrosecondsTotal / divisor,
                unifiedFastPath.steadyStateAllocations,
                static_cast<double>(unifiedFastPath.mapTransferBufferCalls) / divisor,
                static_cast<double>(unifiedFastPath.copyPassCount) / divisor, unifiedFastPath.coalescedCopyPassesSaved,
                unifiedFastPath.elidedIdenticalUploads, static_cast<double>(unifiedFastPath.zeroCopyBytes) / divisor,
                static_cast<double>(unifiedFastPath.copyPassBytesSaved) / divisor,
                unifiedFastPath.frameTotalMillisecondsTotal / divisor);
    std::printf("[unified-memory-fast-path] Seed42 visual-parity: dimensionsMatch=%d maxChannelDelta=%u "
                "mismatchedPixels=%zu\n",
                dimensionsMatch ? 1 : 0, maximumChannelDifference, mismatchedPixelCount);

    const bool fastPathCapable = graphicsDevice.unifiedMemoryCapabilities().isZeroCopyFastPathCapable();
    const bool parityOk = dimensionsMatch && maximumChannelDifference == 0U && mismatchedPixelCount == 0U;
    const bool metricsOk =
        !fastPathCapable ||
        (unifiedFastPath.steadyStateAllocations == 0U && stagedBaseline.stagedFallbackAllocations > 0U &&
         unifiedFastPath.copyPassCount < stagedBaseline.copyPassCount && unifiedFastPath.zeroCopyBytes > 0ULL &&
         unifiedFastPath.copyPassBytesSaved > 0ULL);
    return parityOk && metricsOk;
}

[[nodiscard]] bool verifyNonSurfaceDesktopEpochRotationAndRetiredDrain(render::device::GraphicsDevice& graphicsDevice) {
    const ScopedUnifiedMemoryOverrideGuard guard(graphicsDevice,
                                                 render::unifiedMemory::UnifiedMemoryPathOverride::Automatic);
    auto& uploadRing = graphicsDevice.unifiedMemoryUploadRing();
    const bool fastPathCapable = graphicsDevice.unifiedMemoryCapabilities().isZeroCopyFastPathCapable();

    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphicsDevice, 320, 200, 1.0f, false, false)) {
        std::fprintf(stderr, "[unified-memory-fast-path] DiagnosticHud init failed for non-surface epoch test.\n");
        return false;
    }

    constexpr std::uint32_t nonSurfaceFrameCount = 9U;
    std::array<bool, render::unifiedMemory::unifiedMemoryFrameSlotCount> visitedSlots{};
    bool allFramesCompleted = true;
    bool zeroStagedFallback = true;
    bool zeroEpochLeak = true;
    std::uint64_t previousCompletedFrames = uploadRing.lastCompletedFrameTelemetry().completedFrameCount;
    for (std::uint32_t frameIndex = 0U; frameIndex < nonSurfaceFrameCount; ++frameIndex) {
        PresentedFrame captureFrame;
        const DesktopFrameResult result = drawDesktop(graphicsDevice, desktop, &captureFrame, nullptr);
        allFramesCompleted &= (result == DesktopFrameResult::Complete);
        zeroEpochLeak &= (uploadRing.activeFrameEpochDepth() == 0U);
        const auto telemetry = uploadRing.lastCompletedFrameTelemetry();
        allFramesCompleted &= (telemetry.completedFrameCount == previousCompletedFrames + 1ULL);
        previousCompletedFrames = telemetry.completedFrameCount;
        if (telemetry.activeFrameSlotIndex < visitedSlots.size()) {
            visitedSlots[telemetry.activeFrameSlotIndex] = true;
        }
        if (fastPathCapable) {
            zeroStagedFallback &= (telemetry.stagedFallbackTransferBufferAllocationsThisFrame == 0U);
        }
    }

    // Also trigger an oversized single-frame ring growth on an isolated device and verify rotating all 3 fenced slots
    // drains every retired transfer buffer with zero staged fallback and zero accumulation.
    SDL_GPUDevice* const isolatedDevice =
        SDL_CreateGPUDevice(render::device::embeddedGpuShaderFormat, graphicsDevice.gpuValidationEnabled(), nullptr);
    bool retiredDrainOk = false;
    if (isolatedDevice != nullptr) {
        render::unifiedMemory::UnifiedMemoryUploadRing isolatedRing;
        if (isolatedRing.initialize(isolatedDevice, false)) {
            constexpr std::uint32_t growthBurstBytes =
                render::unifiedMemory::unifiedMemoryInitialSlotCapacityBytes + 65536U;
            constexpr std::uint32_t steadyBurstBytes = 16384U;
            const SDL_GPUBufferCreateInfo burstBufferDescription{SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
                                                                 growthBurstBytes, 0U};
            SDL_GPUBuffer* const burstBuffer = SDL_CreateGPUBuffer(isolatedDevice, &burstBufferDescription);
            if (burstBuffer != nullptr) {
                bool rotationSucceeded = true;
                bool growthStagedFallbackZero = true;
                std::size_t retiredAfterGrowthFrame = 0U;
                for (std::uint32_t epochIndex = 0U; epochIndex < 6U && rotationSucceeded; ++epochIndex) {
                    const std::uint32_t uploadBytes = (epochIndex == 0U) ? growthBurstBytes : steadyBurstBytes;
                    isolatedRing.beginFrameUploadEpoch();
                    SDL_GPUCommandBuffer* const commandBuffer = SDL_AcquireGPUCommandBuffer(isolatedDevice);
                    if (commandBuffer == nullptr) {
                        isolatedRing.finishFrameUploadSubmission(false);
                        rotationSucceeded = false;
                        break;
                    }
                    auto batch = isolatedRing.beginBatch();
                    void* const destinationWrite =
                        batch.isActive() ? batch.reserveBufferUpload(burstBuffer, 0U, uploadBytes, false) : nullptr;
                    if (destinationWrite != nullptr) {
                        std::memset(destinationWrite, static_cast<int>(0x30U + epochIndex), uploadBytes);
                    }
                    const bool flushed = (destinationWrite != nullptr) && batch.flush(commandBuffer);
                    SDL_GPUFence* const completionFence =
                        flushed ? SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer) : nullptr;
                    if (!flushed) {
                        SDL_CancelGPUCommandBuffer(commandBuffer);
                    }
                    isolatedRing.finishFrameUploadSubmission(completionFence != nullptr, completionFence);
                    rotationSucceeded &= (completionFence != nullptr);
                    if (epochIndex == 0U) {
                        retiredAfterGrowthFrame = isolatedRing.pendingRetiredTransferBufferCount();
                    }
                    if (isolatedRing.isUnifiedFastPathActive()) {
                        growthStagedFallbackZero &= (isolatedRing.lastCompletedFrameTelemetry()
                                                         .stagedFallbackTransferBufferAllocationsThisFrame == 0U);
                    }
                }
                SDL_WaitForGPUIdle(isolatedDevice);
                const std::size_t retiredAfterWrap = isolatedRing.pendingRetiredTransferBufferCount();
                retiredDrainOk = rotationSucceeded && growthStagedFallbackZero && retiredAfterWrap == 0U &&
                                 (!isolatedRing.isUnifiedFastPathActive() || retiredAfterGrowthFrame == 1U);
                SDL_ReleaseGPUBuffer(isolatedDevice, burstBuffer);
            }
            isolatedRing.shutdown();
        }
        SDL_DestroyGPUDevice(isolatedDevice);
    }

    const bool allThreeSlotsVisited = visitedSlots[0U] && visitedSlots[1U] && visitedSlots[2U];
    const bool zeroRetiredLeft = uploadRing.pendingRetiredTransferBufferCount() == 0U;
    const bool passed = allFramesCompleted && allThreeSlotsVisited && zeroEpochLeak && zeroStagedFallback &&
                        zeroRetiredLeft && retiredDrainOk;
    std::printf("[unified-memory-fast-path] non-surface-epochs: framesOk=%d slots=(%d,%d,%d) epochClean=%d "
                "zeroStaged=%d retiredDrain=%d pass=%d\n",
                allFramesCompleted ? 1 : 0, visitedSlots[0U] ? 1 : 0, visitedSlots[1U] ? 1 : 0,
                visitedSlots[2U] ? 1 : 0, zeroEpochLeak ? 1 : 0, zeroStagedFallback ? 1 : 0, retiredDrainOk ? 1 : 0,
                passed ? 1 : 0);
    return passed;
}

[[nodiscard]] bool verifyUnfencedSwapchainPacedSlotSynchronization(render::device::GraphicsDevice& graphicsDevice) {
    SDL_GPUDevice* const isolatedDevice =
        SDL_CreateGPUDevice(render::device::embeddedGpuShaderFormat, graphicsDevice.gpuValidationEnabled(), nullptr);
    if (isolatedDevice == nullptr) {
        return false;
    }
    render::unifiedMemory::UnifiedMemoryUploadRing isolatedRing;
    if (!isolatedRing.initialize(isolatedDevice, true)) {
        SDL_DestroyGPUDevice(isolatedDevice);
        return false;
    }

    constexpr std::uint32_t frameCount = 12U;
    constexpr std::uint32_t wordsPerFrame = 65536U;
    constexpr std::uint32_t bytesPerFrame = wordsPerFrame * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    constexpr std::uint32_t totalBufferBytes = frameCount * bytesPerFrame;
    const SDL_GPUBufferCreateInfo destinationBufferDescription{SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
                                                               totalBufferBytes, 0U};
    SDL_GPUBuffer* const destinationBuffer = SDL_CreateGPUBuffer(isolatedDevice, &destinationBufferDescription);
    if (destinationBuffer == nullptr) {
        isolatedRing.shutdown();
        SDL_DestroyGPUDevice(isolatedDevice);
        return false;
    }

    bool submissionOk = isolatedRing.isWindowSwapchainPaced();
    for (std::uint32_t frameIndex = 0U; frameIndex < frameCount && submissionOk; ++frameIndex) {
        isolatedRing.beginFrameUploadEpoch();
        SDL_GPUCommandBuffer* const commandBuffer = SDL_AcquireGPUCommandBuffer(isolatedDevice);
        if (commandBuffer == nullptr) {
            isolatedRing.finishFrameUploadSubmission(false);
            submissionOk = false;
            break;
        }
        auto batch = isolatedRing.beginBatch();
        auto* const writeWords = static_cast<std::uint32_t*>(
            batch.isActive()
                ? batch.reserveBufferUpload(destinationBuffer, frameIndex * bytesPerFrame, bytesPerFrame, false)
                : nullptr);
        if (writeWords != nullptr) {
            for (std::uint32_t wordIndex = 0U; wordIndex < wordsPerFrame; ++wordIndex) {
                writeWords[wordIndex] = deterministicPatternWord(frameIndex + 100U, 11U, wordIndex);
            }
        }
        const bool flushed = (writeWords != nullptr) && batch.flush(commandBuffer);
        bool submitted = false;
        if (flushed) {
            submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
        } else {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        // Intentionally pass nullptr completion fence so slot.submittedWithoutFence == true with windowSwapchainPaced.
        isolatedRing.finishFrameUploadSubmission(submitted, nullptr);
        submissionOk &= submitted;
    }

    SDL_WaitForGPUIdle(isolatedDevice);
    std::vector<std::uint8_t> downloadedBytes{};
    std::size_t corruptedWordCount = 0U;
    const bool downloadedOk =
        submissionOk && downloadGpuBufferBytes(isolatedDevice, destinationBuffer, totalBufferBytes, downloadedBytes);
    if (downloadedOk) {
        const auto* const downloadedWords = reinterpret_cast<const std::uint32_t*>(downloadedBytes.data());
        for (std::uint32_t frameIndex = 0U; frameIndex < frameCount; ++frameIndex) {
            const std::size_t baseWordOffset = static_cast<std::size_t>(frameIndex) * wordsPerFrame;
            for (std::uint32_t wordIndex = 0U; wordIndex < wordsPerFrame; ++wordIndex) {
                if (downloadedWords[baseWordOffset + wordIndex] !=
                    deterministicPatternWord(frameIndex + 100U, 11U, wordIndex)) {
                    ++corruptedWordCount;
                }
            }
        }
    }

    const std::uint64_t idleWaitCount = isolatedRing.unfencedGpuIdleWaitCount();
    const bool fastPathActive = isolatedRing.isUnifiedFastPathActive();
    const std::size_t remainingRetired = isolatedRing.pendingRetiredTransferBufferCount();
    SDL_ReleaseGPUBuffer(isolatedDevice, destinationBuffer);
    isolatedRing.shutdown();
    SDL_DestroyGPUDevice(isolatedDevice);

    const bool passed = downloadedOk && corruptedWordCount == 0U && remainingRetired == 0U &&
                        (!fastPathActive || idleWaitCount >= 3ULL);
    std::printf("[unified-memory-fast-path] unfenced-swapchain-sync: frames=%u idleWaits=%llu corruptedWords=%zu "
                "pass=%d\n",
                frameCount, static_cast<unsigned long long>(idleWaitCount), corruptedWordCount, passed ? 1 : 0);
    return passed;
}

[[nodiscard]] bool verifyNestedEpochInnerFailurePreservesOuterUploads(render::device::GraphicsDevice& graphicsDevice) {
    const ScopedUnifiedMemoryOverrideGuard guard(graphicsDevice,
                                                 render::unifiedMemory::UnifiedMemoryPathOverride::Automatic);
    SDL_GPUDevice* const gpuDevice = graphicsDevice.deviceHandle();
    auto& uploadRing = graphicsDevice.unifiedMemoryUploadRing();

    constexpr std::uint32_t payloadWordCount = 16384U;
    constexpr std::uint32_t payloadByteCount = payloadWordCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    const SDL_GPUBufferCreateInfo bufferDescription{SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, payloadByteCount, 0U};
    SDL_GPUBuffer* const outerBeforeBuffer = SDL_CreateGPUBuffer(gpuDevice, &bufferDescription);
    SDL_GPUBuffer* const innerBeforeFailureBuffer = SDL_CreateGPUBuffer(gpuDevice, &bufferDescription);
    SDL_GPUBuffer* const outerAfterFailureBuffer = SDL_CreateGPUBuffer(gpuDevice, &bufferDescription);
    SDL_GPUBuffer* const overwriteBuffer = SDL_CreateGPUBuffer(gpuDevice, &bufferDescription);
    if (outerBeforeBuffer == nullptr || innerBeforeFailureBuffer == nullptr || outerAfterFailureBuffer == nullptr ||
        overwriteBuffer == nullptr) {
        if (outerBeforeBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, outerBeforeBuffer);
        }
        if (innerBeforeFailureBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, innerBeforeFailureBuffer);
        }
        if (outerAfterFailureBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, outerAfterFailureBuffer);
        }
        if (overwriteBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, overwriteBuffer);
        }
        return false;
    }

    const auto recordPatternUpload = [&](SDL_GPUCommandBuffer* commandBuffer, SDL_GPUBuffer* targetBuffer,
                                         std::uint32_t patternSeed) {
        auto batch = uploadRing.beginBatch();
        auto* const writeWords = static_cast<std::uint32_t*>(
            batch.isActive() ? batch.reserveBufferUpload(targetBuffer, 0U, payloadByteCount, false) : nullptr);
        if (writeWords == nullptr) {
            return false;
        }
        for (std::uint32_t wordIndex = 0U; wordIndex < payloadWordCount; ++wordIndex) {
            writeWords[wordIndex] = deterministicPatternWord(patternSeed, 23U, wordIndex);
        }
        return batch.flush(commandBuffer);
    };

    graphicsDevice.beginFrameUploadEpoch();
    bool epochContractOk = (uploadRing.activeFrameEpochDepth() == 1U);
    SDL_GPUCommandBuffer* const commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (commandBuffer == nullptr) {
        graphicsDevice.finishFrameUploadSubmission(false);
        SDL_ReleaseGPUBuffer(gpuDevice, outerBeforeBuffer);
        SDL_ReleaseGPUBuffer(gpuDevice, innerBeforeFailureBuffer);
        SDL_ReleaseGPUBuffer(gpuDevice, outerAfterFailureBuffer);
        SDL_ReleaseGPUBuffer(gpuDevice, overwriteBuffer);
        return false;
    }

    const bool recordedOuterBefore = recordPatternUpload(commandBuffer, outerBeforeBuffer, 301U);
    const std::uint32_t cursorAfterOuterBefore = uploadRing.activeSlotCursorBytes();

    // Open nested inner epoch (matching PlanetSurfaceRenderer::draw inside DrawDesktopDirectSwapchain), record partial
    // GPU work, and fail the inner epoch while the outer epoch still owns and submits commandBuffer.
    graphicsDevice.beginFrameUploadEpoch();
    epochContractOk &= (uploadRing.activeFrameEpochDepth() == 2U);
    const bool recordedInnerBeforeFailure = recordPatternUpload(commandBuffer, innerBeforeFailureBuffer, 302U);
    const std::uint32_t cursorAfterInnerBeforeFailure = uploadRing.activeSlotCursorBytes();
    graphicsDevice.finishFrameUploadSubmission(false);
    const std::uint32_t cursorAfterInnerFailure = uploadRing.activeSlotCursorBytes();
    epochContractOk &= (uploadRing.activeFrameEpochDepth() == 1U);
    if (uploadRing.isUnifiedFastPathActive()) {
        epochContractOk &= (cursorAfterOuterBefore >= payloadByteCount) &&
                           (cursorAfterInnerBeforeFailure >= cursorAfterOuterBefore + payloadByteCount) &&
                           (cursorAfterInnerFailure == cursorAfterInnerBeforeFailure);
    }

    // Outer epoch records subsequent upload (e.g. HUD overlay) into the SAME command buffer and submits with a fence.
    const bool recordedOuterAfterFailure = recordPatternUpload(commandBuffer, outerAfterFailureBuffer, 303U);
    const bool allRecorded = recordedOuterBefore && recordedInnerBeforeFailure && recordedOuterAfterFailure;
    SDL_GPUFence* const completionFence =
        allRecorded ? SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer) : nullptr;
    if (!allRecorded) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
    }
    graphicsDevice.finishFrameUploadSubmission(completionFence != nullptr, completionFence);
    epochContractOk &= (completionFence != nullptr) && (uploadRing.activeFrameEpochDepth() == 0U);

    // Follow immediately with 3 fenced epochs writing distinct data across all 3 ring slots.
    for (std::uint32_t followIndex = 0U; followIndex < 3U && epochContractOk; ++followIndex) {
        graphicsDevice.beginFrameUploadEpoch();
        SDL_GPUCommandBuffer* const followCommands = SDL_AcquireGPUCommandBuffer(gpuDevice);
        const bool followRecorded =
            (followCommands != nullptr) && recordPatternUpload(followCommands, overwriteBuffer, 400U + followIndex);
        SDL_GPUFence* const followFence =
            followRecorded ? SDL_SubmitGPUCommandBufferAndAcquireFence(followCommands) : nullptr;
        if (followCommands != nullptr && !followRecorded) {
            SDL_CancelGPUCommandBuffer(followCommands);
        }
        graphicsDevice.finishFrameUploadSubmission(followFence != nullptr, followFence);
        epochContractOk &= (followFence != nullptr);
    }

    SDL_WaitForGPUIdle(gpuDevice);

    const auto verifyDownloadedPattern = [&](SDL_GPUBuffer* buffer, std::uint32_t patternSeed) {
        std::vector<std::uint8_t> downloadedBytes{};
        if (!downloadGpuBufferBytes(gpuDevice, buffer, payloadByteCount, downloadedBytes)) {
            return false;
        }
        const auto* const words = reinterpret_cast<const std::uint32_t*>(downloadedBytes.data());
        for (std::uint32_t wordIndex = 0U; wordIndex < payloadWordCount; ++wordIndex) {
            if (words[wordIndex] != deterministicPatternWord(patternSeed, 23U, wordIndex)) {
                return false;
            }
        }
        return true;
    };
    const bool outerBeforeIntact = epochContractOk && verifyDownloadedPattern(outerBeforeBuffer, 301U);
    const bool innerBeforeIntact = epochContractOk && verifyDownloadedPattern(innerBeforeFailureBuffer, 302U);
    const bool outerAfterIntact = epochContractOk && verifyDownloadedPattern(outerAfterFailureBuffer, 303U);

    SDL_ReleaseGPUBuffer(gpuDevice, outerBeforeBuffer);
    SDL_ReleaseGPUBuffer(gpuDevice, innerBeforeFailureBuffer);
    SDL_ReleaseGPUBuffer(gpuDevice, outerAfterFailureBuffer);
    SDL_ReleaseGPUBuffer(gpuDevice, overwriteBuffer);

    const bool passed = epochContractOk && outerBeforeIntact && innerBeforeIntact && outerAfterIntact;
    std::printf("[unified-memory-fast-path] nested-inner-failure: contract=%d outerBefore=%d innerBefore=%d "
                "outerAfter=%d cursorPreserved=(%u->%u) pass=%d\n",
                epochContractOk ? 1 : 0, outerBeforeIntact ? 1 : 0, innerBeforeIntact ? 1 : 0, outerAfterIntact ? 1 : 0,
                cursorAfterInnerBeforeFailure, cursorAfterInnerFailure, passed ? 1 : 0);
    return passed;
}

} // namespace

bool verifyUnifiedMemoryFastPathGpu(render::device::GraphicsDevice& graphicsDevice) {
    const bool capabilitiesOk = verifyCapabilityDetection(graphicsDevice);
    const bool bitwiseParityOk = verifyBufferAndTextureBitwiseParity(graphicsDevice);
    const bool asyncStressOk = verifyThreeSlotAsyncWrapAroundStress(graphicsDevice);
    const bool nonSurfaceEpochsOk = verifyNonSurfaceDesktopEpochRotationAndRetiredDrain(graphicsDevice);
    const bool unfencedSwapchainSyncOk = verifyUnfencedSwapchainPacedSlotSynchronization(graphicsDevice);
    const bool nestedInnerFailureOk = verifyNestedEpochInnerFailurePreservesOuterUploads(graphicsDevice);
    const bool seed42ParityAndMetricsOk = verifySeed42SurfaceParityAndMetrics(graphicsDevice);
    return capabilitiesOk && bitwiseParityOk && asyncStressOk && nonSurfaceEpochsOk && unfencedSwapchainSyncOk &&
           nestedInnerFailureOk && seed42ParityAndMetricsOk;
}

} // namespace derivean::application::test
