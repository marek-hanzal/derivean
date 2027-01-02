#pragma once

#include "WaveTileClassificationTestHelpers.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"
#include "visibility-buffer/service/VisibilityBufferRenderer.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::application::test {

struct VariableRateQualityMetrics {
    double fullFramePeakSignalToNoiseRatioDecibels = 0.0;
    double foveaCenterPeakSignalToNoiseRatioDecibels = 0.0;
    int maximumFoveaStandardRgbByteDifference = 0;
    int maximumFullStandardRgbByteDifference = 0;
    std::uint64_t nonFiniteSampleCount = 0U;
};

struct VariableRateTileDistribution {
    std::uint32_t fullRateTileCount = 0U;
    std::uint32_t coarseTileCount = 0U;
    double coarseCoverageFraction = 0.0;
};

[[nodiscard]] inline bool isPixelInsideFoveaEllipse(std::uint32_t pixelX, std::uint32_t pixelY,
                                                    std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                    float foveaNormalizedRadius) noexcept {
    const float normalizedX = (static_cast<float>(pixelX) + 0.5f) / static_cast<float>(widthPixels) * 2.0f - 1.0f;
    const float normalizedY = (static_cast<float>(pixelY) + 0.5f) / static_cast<float>(heightPixels) * 2.0f - 1.0f;
    return (normalizedX * normalizedX + normalizedY * normalizedY) < (foveaNormalizedRadius * foveaNormalizedRadius);
}

[[nodiscard]] inline VariableRateQualityMetrics evaluateVariableRateHighDynamicRangeQuality(
    const std::vector<std::uint16_t>& referenceHalfRgba, const std::vector<std::uint16_t>& candidateHalfRgba,
    std::uint32_t widthPixels, std::uint32_t heightPixels, float foveaNormalizedRadius) noexcept {
    VariableRateQualityMetrics metrics{};
    const std::size_t pixelCount = std::min(static_cast<std::size_t>(widthPixels) * heightPixels,
                                            std::min(referenceHalfRgba.size(), candidateHalfRgba.size()) / 4U);
    const auto linearToStandardRgbFloat = [](float linearValue) noexcept -> double {
        const float clamped = std::max(linearValue, 0.0f);
        const float toneMapped = clamped / (1.0f + clamped);
        return std::pow(static_cast<double>(std::clamp(toneMapped, 0.0f, 1.0f)), 1.0 / 2.2) * 255.0;
    };
    double fullSquaredErrorSum = 0.0;
    double foveaSquaredErrorSum = 0.0;
    std::size_t foveaChannelCount = 0U;
    for (std::size_t pixelIndex = 0U; pixelIndex < pixelCount; ++pixelIndex) {
        const auto pixelX = static_cast<std::uint32_t>(pixelIndex % widthPixels);
        const auto pixelY = static_cast<std::uint32_t>(pixelIndex / widthPixels);
        const bool insideFovea =
            isPixelInsideFoveaEllipse(pixelX, pixelY, widthPixels, heightPixels, foveaNormalizedRadius);
        for (std::size_t channel = 0U; channel < 3U; ++channel) {
            const float referenceValue = halfBitsToFloat(referenceHalfRgba[pixelIndex * 4U + channel]);
            const float candidateValue = halfBitsToFloat(candidateHalfRgba[pixelIndex * 4U + channel]);
            if (!std::isfinite(referenceValue) || !std::isfinite(candidateValue)) {
                ++metrics.nonFiniteSampleCount;
                continue;
            }
            const double referenceStandardRgb = linearToStandardRgbFloat(referenceValue);
            const double candidateStandardRgb = linearToStandardRgbFloat(candidateValue);
            const double delta = std::abs(referenceStandardRgb - candidateStandardRgb);
            const int byteDelta = static_cast<int>(std::lround(delta));
            fullSquaredErrorSum += delta * delta;
            metrics.maximumFullStandardRgbByteDifference =
                std::max(metrics.maximumFullStandardRgbByteDifference, byteDelta);
            if (insideFovea) {
                foveaSquaredErrorSum += delta * delta;
                ++foveaChannelCount;
                metrics.maximumFoveaStandardRgbByteDifference =
                    std::max(metrics.maximumFoveaStandardRgbByteDifference, byteDelta);
            }
        }
    }
    const double fullMeanSquaredError =
        fullSquaredErrorSum / static_cast<double>(std::max<std::size_t>(pixelCount * 3U, 1U));
    const double foveaMeanSquaredError =
        foveaSquaredErrorSum / static_cast<double>(std::max<std::size_t>(foveaChannelCount, 1U));
    metrics.fullFramePeakSignalToNoiseRatioDecibels =
        fullMeanSquaredError > 1.0e-12 ? (10.0 * std::log10((255.0 * 255.0) / fullMeanSquaredError)) : 99.0;
    metrics.foveaCenterPeakSignalToNoiseRatioDecibels =
        foveaMeanSquaredError > 1.0e-12 ? (10.0 * std::log10((255.0 * 255.0) / foveaMeanSquaredError)) : 99.0;
    return metrics;
}

[[nodiscard]] inline bool readbackVariableRateTileDistribution(
    SDL_GPUDevice* device, const render::visibilityBuffer::VisibilityBufferRenderer& visibilityRenderer,
    VariableRateTileDistribution& distributionOut) noexcept {
    distributionOut = {};
    constexpr std::size_t wordCount = render::visibilityBuffer::deferredTileBinCount * 4U;
    std::array<std::uint32_t, wordCount> indirectCommandsHost{};
    if (!downloadGpuBufferToHost(device, visibilityRenderer.resources().deferredTileIndirectDrawBuffer,
                                 sizeof(indirectCommandsHost), indirectCommandsHost.data())) {
        return false;
    }
    std::uint32_t fullRateTiles = 0U;
    for (std::uint32_t binIndex = 0U; binIndex < render::visibilityBuffer::deferredFullRateTileBinCount; ++binIndex) {
        fullRateTiles += indirectCommandsHost[binIndex * 4U + 1U];
    }
    const std::uint32_t coarseTiles =
        indirectCommandsHost[render::visibilityBuffer::deferredTileBinCoarseVrsComposite * 4U + 1U];
    const std::uint32_t totalTiles = fullRateTiles + coarseTiles;
    distributionOut = VariableRateTileDistribution{
        .fullRateTileCount = fullRateTiles,
        .coarseTileCount = coarseTiles,
        .coarseCoverageFraction =
            totalTiles > 0U ? (static_cast<double>(coarseTiles) / static_cast<double>(totalTiles)) : 0.0,
    };
    return true;
}

[[nodiscard]] inline bool renderSingleVariableRateDeferredPass(
    SDL_GPUDevice* device, render::visibilityBuffer::VisibilityBufferRenderer& visibilityRenderer,
    const render::visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const render::world::PlanetSurfaceUniforms& surfaceUniforms,
    const render::visibilityBuffer::DeferredSurfaceShadingBindings& bindings,
    const render::visibilityBuffer::VariableRateShadingClassificationInputs& variableRateInputs,
    SDL_GPUTexture* highDynamicRangeColorTarget, SDL_GPUTexture* depthTarget) noexcept {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (commandBuffer == nullptr) {
        return false;
    }
    if (!visibilityRenderer.recordClassifyDeferredShadingTilesPass(commandBuffer, cameraFrameUniforms, surfaceUniforms,
                                                                   bindings.virtualTerrainTexturingRenderer,
                                                                   variableRateInputs)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    if (variableRateInputs.enableVariableRateShading &&
        !visibilityRenderer.recordCoarseVariableRateShadingPass(commandBuffer, cameraFrameUniforms, surfaceUniforms,
                                                                bindings)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    const SDL_GPUColorTargetInfo colorTargetInformation{
        .texture = highDynamicRangeColorTarget,
        .clear_color = SDL_FColor{0.05f, 0.09f, 0.16f, 1.0f},
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    const SDL_GPUDepthStencilTargetInfo depthTargetInformation{
        .texture = depthTarget,
        .clear_depth = 0.0f,
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* renderPass =
        SDL_BeginGPURenderPass(commandBuffer, &colorTargetInformation, 1U, &depthTargetInformation);
    if (renderPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    visibilityRenderer.recordDeferredSurfaceShadingDraw(renderPass, commandBuffer, cameraFrameUniforms, surfaceUniforms,
                                                        bindings, true, true, true);
    SDL_EndGPURenderPass(renderPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    const bool waited = fence != nullptr && SDL_WaitForGPUFences(device, true, &fence, 1U);
    if (fence != nullptr) {
        SDL_ReleaseGPUFence(device, fence);
    }
    return waited;
}

[[nodiscard]] inline double measureIsolatedVariableRateDeferredMilliseconds(
    SDL_GPUDevice* device, render::visibilityBuffer::VisibilityBufferRenderer& visibilityRenderer,
    const render::visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const render::world::PlanetSurfaceUniforms& surfaceUniforms,
    const render::visibilityBuffer::DeferredSurfaceShadingBindings& bindings,
    const render::visibilityBuffer::VariableRateShadingClassificationInputs& variableRateInputs,
    SDL_GPUTexture* highDynamicRangeColorTarget, SDL_GPUTexture* depthTarget) {
    constexpr int passesPerSubmission = 6;
    constexpr int warmupSubmissions = 3;
    constexpr int measuredSubmissions = 10;
    const auto runSubmission = [&](double& millisecondsPerPassOut) noexcept -> bool {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
        if (commandBuffer == nullptr) {
            return false;
        }
        for (int passIndex = 0; passIndex < passesPerSubmission; ++passIndex) {
            if (!visibilityRenderer.recordClassifyDeferredShadingTilesPass(
                    commandBuffer, cameraFrameUniforms, surfaceUniforms, bindings.virtualTerrainTexturingRenderer,
                    variableRateInputs)) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                return false;
            }
            if (variableRateInputs.enableVariableRateShading &&
                !visibilityRenderer.recordCoarseVariableRateShadingPass(commandBuffer, cameraFrameUniforms,
                                                                        surfaceUniforms, bindings)) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                return false;
            }
            const SDL_GPUColorTargetInfo colorTargetInformation{
                .texture = highDynamicRangeColorTarget,
                .clear_color = SDL_FColor{0.0f, 0.0f, 0.0f, 1.0f},
                .load_op = SDL_GPU_LOADOP_DONT_CARE,
                .store_op = SDL_GPU_STOREOP_STORE,
            };
            const SDL_GPUDepthStencilTargetInfo depthTargetInformation{
                .texture = depthTarget,
                .clear_depth = 0.0f,
                .load_op = SDL_GPU_LOADOP_DONT_CARE,
                .store_op = SDL_GPU_STOREOP_DONT_CARE,
            };
            SDL_GPURenderPass* renderPass =
                SDL_BeginGPURenderPass(commandBuffer, &colorTargetInformation, 1U, &depthTargetInformation);
            if (renderPass == nullptr) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                return false;
            }
            visibilityRenderer.recordDeferredSurfaceShadingDraw(renderPass, commandBuffer, cameraFrameUniforms,
                                                                surfaceUniforms, bindings, true, true, true);
            SDL_EndGPURenderPass(renderPass);
        }
        const auto started = std::chrono::steady_clock::now();
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            return false;
        }
        const bool completed = SDL_WaitForGPUFences(device, true, &fence, 1U);
        const double elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        SDL_ReleaseGPUFence(device, fence);
        millisecondsPerPassOut = elapsedMilliseconds / static_cast<double>(passesPerSubmission);
        return completed;
    };
    for (int warmupIndex = 0; warmupIndex < warmupSubmissions; ++warmupIndex) {
        double ignoredMilliseconds = 0.0;
        if (!runSubmission(ignoredMilliseconds)) {
            return -1.0;
        }
    }
    std::vector<double> measuredSamplesMilliseconds;
    measuredSamplesMilliseconds.reserve(measuredSubmissions);
    for (int sampleIndex = 0; sampleIndex < measuredSubmissions; ++sampleIndex) {
        double sampleMilliseconds = 0.0;
        if (!runSubmission(sampleMilliseconds)) {
            return -1.0;
        }
        measuredSamplesMilliseconds.push_back(sampleMilliseconds);
    }
    return computeMedianDouble(std::move(measuredSamplesMilliseconds));
}

} // namespace derivean::application::test
