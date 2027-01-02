// Cohesive readback, parity analysis, queue-counter inspection, and interleaved paired Metal GPU benchmark helpers
// (279 lines) for GpuSoftwareRasterizerGpuTests (Issue #826).
#pragma once

#include "EnclosedSkyHoleMetrics.hpp"
#include "OffscreenGpuReadbackTarget.hpp"
#include "TemporalSuperResolutionTestHelpers.hpp"
#include "TerrainPolishTestHelpers.hpp"
#include "WaveTileClassificationTestHelpers.hpp"
#include "adaptive-terrain/constant/AdaptiveTerrainConstants.hpp"
#include "adaptive-terrain/service/AdaptiveTerrainRenderer.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/service/GpuTerrainMeshletRenderer.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::application::test {

struct SoftwareRasterParityMetrics {
    double peakSignalToNoiseRatioDecibels = 0.0;
    double meanAbsoluteChannelDifference = 255.0;
    std::uint32_t maximumChannelDifference = 255U;
    std::size_t hardwareHitSoftwareMissedPixels = 0U;
    std::size_t bothHitDepthDivergentPixels = 0U;
    std::size_t hardwareCoveredPixelCount = 0U;
    std::size_t hybridCoveredPixelCount = 0U;
    double maximumDepthDifference = 0.0;
};

struct AdaptiveRasterQueueCounts {
    std::uint32_t activeLeafCount = 0U;
    std::uint32_t hardwareLeafCount = 0U;
    std::uint32_t softwareLeafCount = 0U;
    std::uint32_t frustumSkippedShadowLeafCount = 0U;
    bool valid = false;
};

struct MeshletRingQueueCounts {
    std::uint32_t hardwareNoCutoutCount = 0U;
    std::uint32_t hardwareCutoutCount = 0U;
    std::uint32_t softwarePassOneCount = 0U;
    bool valid = false;
};

[[nodiscard]] inline SoftwareRasterParityMetrics compareHardwareAndHybridFrames(
    const CapturedRgbFrame& hardwareFrame, const CapturedRgbFrame& hybridFrame,
    const std::vector<float>& hardwareDepths, const std::vector<float>& hybridDepths) noexcept {
    SoftwareRasterParityMetrics metrics{};
    if (hardwareFrame.widthPixels != hybridFrame.widthPixels ||
        hardwareFrame.heightPixels != hybridFrame.heightPixels || hardwareFrame.rgbPixels.empty() ||
        hardwareFrame.rgbPixels.size() != hybridFrame.rgbPixels.size()) {
        return metrics;
    }
    const std::size_t pixelCount =
        static_cast<std::size_t>(hardwareFrame.widthPixels) * static_cast<std::size_t>(hardwareFrame.heightPixels);
    double squaredErrorSum = 0.0;
    double absoluteDifferenceSum = 0.0;
    metrics.maximumChannelDifference = 0U;
    for (std::size_t pixelIndex = 0U; pixelIndex < pixelCount; ++pixelIndex) {
        const std::size_t baseOffset = pixelIndex * 3U;
        for (std::size_t channel = 0U; channel < 3U; ++channel) {
            const double delta = std::abs(static_cast<double>(hardwareFrame.rgbPixels[baseOffset + channel]) -
                                          static_cast<double>(hybridFrame.rgbPixels[baseOffset + channel]));
            squaredErrorSum += delta * delta;
            absoluteDifferenceSum += delta;
            metrics.maximumChannelDifference =
                std::max(metrics.maximumChannelDifference, static_cast<std::uint32_t>(std::lround(delta)));
        }
    }
    const double channelCount = static_cast<double>(std::max<std::size_t>(pixelCount * 3U, 1U));
    const double meanSquaredError = squaredErrorSum / channelCount;
    metrics.meanAbsoluteChannelDifference = absoluteDifferenceSum / channelCount;
    metrics.peakSignalToNoiseRatioDecibels =
        meanSquaredError > 1.0e-12 ? (10.0 * std::log10((255.0 * 255.0) / meanSquaredError)) : 99.0;

    const std::size_t depthCount = std::min({pixelCount, hardwareDepths.size(), hybridDepths.size()});
    for (std::size_t pixelIndex = 0U; pixelIndex < depthCount; ++pixelIndex) {
        const float hardwareDepth = hardwareDepths[pixelIndex];
        const float hybridDepth = hybridDepths[pixelIndex];
        const bool hardwareHit = hardwareDepth > 0.0f;
        const bool hybridHit = hybridDepth > 0.0f;
        if (hardwareHit) {
            ++metrics.hardwareCoveredPixelCount;
        }
        if (hybridHit) {
            ++metrics.hybridCoveredPixelCount;
        }
        if (hardwareHit && !hybridHit) {
            ++metrics.hardwareHitSoftwareMissedPixels;
        }
        if (hardwareHit && hybridHit) {
            const double depthDelta = std::abs(static_cast<double>(hardwareDepth) - static_cast<double>(hybridDepth));
            metrics.maximumDepthDifference = std::max(metrics.maximumDepthDifference, depthDelta);
            if (depthDelta > 2.5e-3) {
                ++metrics.bothHitDepthDivergentPixels;
            }
        }
    }
    return metrics;
}

[[nodiscard]] inline AdaptiveRasterQueueCounts readAdaptiveRasterQueueCounts(
    SDL_GPUDevice* device, const render::adaptiveTerrain::AdaptiveTerrainRenderer& adaptiveTerrain) noexcept {
    AdaptiveRasterQueueCounts counts{};
    SDL_GPUBuffer* rasterCommandsBuffer = adaptiveTerrain.activeRasterQueueIndirectCommandsBuffer();
    if (device == nullptr || rasterCommandsBuffer == nullptr) {
        return counts;
    }
    std::array<std::uint32_t, render::adaptiveTerrain::adaptiveTerrainRasterQueueCommandWordCount> words{};
    if (!downloadGpuBufferToHost(device, rasterCommandsBuffer, sizeof(words), words.data())) {
        return counts;
    }
    counts.hardwareLeafCount = words[render::adaptiveTerrain::adaptiveTerrainRasterQueueHardwareInstanceWordOffset];
    counts.softwareLeafCount = words[render::adaptiveTerrain::adaptiveTerrainRasterQueueSoftwareDispatchWordOffset];
    counts.frustumSkippedShadowLeafCount =
        words[render::adaptiveTerrain::adaptiveTerrainRasterQueueSkippedShadowWordOffset];
    counts.activeLeafCount = words[7U];
    counts.valid = true;
    return counts;
}

[[nodiscard]] inline MeshletRingQueueCounts readMeshletRingQueueCounts(
    SDL_GPUDevice* device, const render::gpuMeshlets::GpuTerrainMeshletRenderer& meshletRenderer) noexcept {
    MeshletRingQueueCounts counts{};
    if (device == nullptr || meshletRenderer.indirectDrawCommandsBuffer() == nullptr ||
        meshletRenderer.cullCountersBuffer() == nullptr) {
        return counts;
    }
    std::array<SDL_GPUIndexedIndirectDrawCommand, render::gpuMeshlets::gpuTerrainIndirectSlotCount> drawCommands{};
    std::array<std::uint32_t, render::gpuMeshlets::gpuTerrainCullCounterWordCount> counterWords{};
    if (!downloadGpuBufferToHost(device, meshletRenderer.indirectDrawCommandsBuffer(), sizeof(drawCommands),
                                 drawCommands.data()) ||
        !downloadGpuBufferToHost(device, meshletRenderer.cullCountersBuffer(), sizeof(counterWords),
                                 counterWords.data())) {
        return counts;
    }
    counts.hardwareNoCutoutCount =
        drawCommands[render::gpuMeshlets::gpuTerrainIndirectSlotCameraPassOneNoCutout].num_instances;
    counts.hardwareCutoutCount =
        drawCommands[render::gpuMeshlets::gpuTerrainIndirectSlotCameraPassOneCutout].num_instances;
    counts.softwarePassOneCount = counterWords[render::gpuMeshlets::gpuTerrainSoftwarePassOneDispatchWordOffset];
    counts.valid = true;
    return counts;
}

struct PairedVisibilityBenchmarkResult {
    double hardwareOnlyMilliseconds = 0.0;
    double hybridMilliseconds = 0.0;
    bool valid = false;
};

// Runs a single fenced batch of isolated Visibility Buffer rasterization (cull/classify + optional SW clear & 64-bit
// atomicMax SW raster + HW visibility pass + SyncVisibilityDepth merge) and returns milliseconds per iteration.
[[nodiscard]] inline double runSingleMeshletRingVisibilityBatchMilliseconds(
    SDL_GPUDevice* device, render::gpuMeshlets::GpuTerrainMeshletRenderer& meshletRenderer,
    render::visibilityBuffer::VisibilityBufferRenderer& visibilityRenderer,
    const render::world::PlanetSurfaceUniforms& surfaceUniforms,
    const render::visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const glm::vec3& observerChartMeters, float farPlaneMeters, const SDL_Rect& viewport,
    float softwareMaximumTriangleSpanPixels, float softwareMaximumMeshletExtentPixels,
    std::uint32_t iterationsPerBatch) noexcept {
    if (device == nullptr || iterationsPerBatch == 0U || !visibilityRenderer.ensureSoftwareVisibilityBuffer()) {
        return 0.0;
    }
    const bool enableSoftware = softwareMaximumTriangleSpanPixels > 0.0f;
    const auto started = std::chrono::steady_clock::now();
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (commandBuffer == nullptr) {
        return 0.0;
    }
    bool succeeded = visibilityRenderer.initializeFallbackTexturesOnce(commandBuffer);
    for (std::uint32_t step = 0U; step < iterationsPerBatch && succeeded; ++step) {
        succeeded &= meshletRenderer.cullCameraPassOne(
            commandBuffer, surfaceUniforms, observerChartMeters, 0.0f,
            render::world::planetSurfaceCameraNearPlaneMeters, farPlaneMeters, false, nullptr, 0U, 0U, 0U,
            surfaceUniforms.viewProjection, glm::vec3(surfaceUniforms.eyeMetersAndRadius), viewport,
            cameraFrameUniforms.targetAndViewportDimensions.x, cameraFrameUniforms.targetAndViewportDimensions.y,
            softwareMaximumTriangleSpanPixels, softwareMaximumMeshletExtentPixels);
        if (succeeded && enableSoftware) {
            succeeded &= meshletRenderer.recordSoftwareRasterizePassOne(
                commandBuffer, surfaceUniforms, cameraFrameUniforms, visibilityRenderer.softwareVisibilityBuffer());
        }
        if (succeeded) {
            SDL_GPURenderPass* visibilityPass = visibilityRenderer.beginVisibilityRenderPass(commandBuffer, viewport);
            if (visibilityPass == nullptr) {
                succeeded = false;
            } else {
                meshletRenderer.drawVisibilityPassOne(visibilityPass, commandBuffer, surfaceUniforms,
                                                      observerChartMeters, 0.0f);
                SDL_EndGPURenderPass(visibilityPass);
            }
        }
        if (succeeded) {
            succeeded &= visibilityRenderer.recordSyncVisibilityDepthPass(
                commandBuffer, cameraFrameUniforms,
                enableSoftware ? visibilityRenderer.softwareVisibilityBuffer() : nullptr,
                enableSoftware ? meshletRenderer.cullCountersBuffer() : nullptr,
                render::gpuMeshlets::gpuTerrainSoftwarePassOneDispatchWordOffset);
        }
    }
    if (!succeeded) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return 0.0;
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return 0.0;
    }
    const bool waited = SDL_WaitForGPUFences(device, true, &fence, 1U);
    SDL_ReleaseGPUFence(device, fence);
    visibilityRenderer.finishSubmission(waited);
    meshletRenderer.finishSubmission(waited);
    if (!waited) {
        return 0.0;
    }
    const double elapsedMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return elapsedMilliseconds / static_cast<double>(iterationsPerBatch);
}

// Interleaves HW-only and HW+SW batches on real Metal hardware to eliminate GPU DVFS drift between modes.
[[nodiscard]] inline PairedVisibilityBenchmarkResult measurePairedHardwareVsHybridVisibilityMilliseconds(
    SDL_GPUDevice* device, render::gpuMeshlets::GpuTerrainMeshletRenderer& meshletRenderer,
    render::visibilityBuffer::VisibilityBufferRenderer& visibilityRenderer,
    const render::world::PlanetSurfaceUniforms& surfaceUniforms,
    const render::visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const glm::vec3& observerChartMeters, float farPlaneMeters, const SDL_Rect& viewport,
    float softwareMaximumTriangleSpanPixels, float softwareMaximumMeshletExtentPixels,
    std::uint32_t iterationsPerBatch = 10U, std::uint32_t sampleCount = 7U) noexcept {
    PairedVisibilityBenchmarkResult result{};
    if (runSingleMeshletRingVisibilityBatchMilliseconds(device, meshletRenderer, visibilityRenderer, surfaceUniforms,
                                                        cameraFrameUniforms, observerChartMeters, farPlaneMeters,
                                                        viewport, 0.0f, 0.0f, 2U) <= 0.0 ||
        runSingleMeshletRingVisibilityBatchMilliseconds(device, meshletRenderer, visibilityRenderer, surfaceUniforms,
                                                        cameraFrameUniforms, observerChartMeters, farPlaneMeters,
                                                        viewport, softwareMaximumTriangleSpanPixels,
                                                        softwareMaximumMeshletExtentPixels, 2U) <= 0.0) {
        return result;
    }
    std::vector<double> hardwareSamples;
    std::vector<double> hybridSamples;
    hardwareSamples.reserve(sampleCount);
    hybridSamples.reserve(sampleCount);
    for (std::uint32_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const double hardwareMilliseconds = runSingleMeshletRingVisibilityBatchMilliseconds(
            device, meshletRenderer, visibilityRenderer, surfaceUniforms, cameraFrameUniforms, observerChartMeters,
            farPlaneMeters, viewport, 0.0f, 0.0f, iterationsPerBatch);
        const double hybridMilliseconds = runSingleMeshletRingVisibilityBatchMilliseconds(
            device, meshletRenderer, visibilityRenderer, surfaceUniforms, cameraFrameUniforms, observerChartMeters,
            farPlaneMeters, viewport, softwareMaximumTriangleSpanPixels, softwareMaximumMeshletExtentPixels,
            iterationsPerBatch);
        if (hardwareMilliseconds <= 0.0 || hybridMilliseconds <= 0.0) {
            return result;
        }
        hardwareSamples.push_back(hardwareMilliseconds);
        hybridSamples.push_back(hybridMilliseconds);
    }
    std::sort(hardwareSamples.begin(), hardwareSamples.end());
    std::sort(hybridSamples.begin(), hybridSamples.end());
    result.hardwareOnlyMilliseconds = hardwareSamples[hardwareSamples.size() / 2U];
    result.hybridMilliseconds = hybridSamples[hybridSamples.size() / 2U];
    result.valid = true;
    return result;
}

} // namespace derivean::application::test
