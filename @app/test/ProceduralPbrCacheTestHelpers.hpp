#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "procedural-pbr-cache/constant/ProceduralPbrCacheConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

namespace derivean::application::test {

struct ProceduralPbrSliceStatistics {
    double meanLinearLuminance = 0.0;
    double meanHeight = 0.0;
    double heightStandardDeviation = 0.0;
    double meanRoughness = 0.0;
    double meanOcclusion = 0.0;
    double meanAbsoluteNormalX = 0.0;
    double meanAbsoluteNormalY = 0.0;
    double normalDispersionRootMeanSquare = 0.0;
    double horizontalSeamMeanDelta = 0.0;
    double verticalSeamMeanDelta = 0.0;
    double interiorStepMeanDelta = 0.0;
};

[[nodiscard]] inline bool downloadProceduralPbrTextureSlice(SDL_GPUDevice* device, SDL_GPUTexture* texture,
                                                            std::uint32_t layerIndex, std::uint32_t mipLevel,
                                                            std::uint32_t mipExtent,
                                                            std::vector<std::uint8_t>& rgbaBytesOut) noexcept {
    rgbaBytesOut.clear();
    if (device == nullptr || texture == nullptr || mipExtent == 0U) {
        return false;
    }
    const std::uint32_t byteCount = mipExtent * mipExtent * 4U;
    const SDL_GPUTransferBufferCreateInfo transferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, byteCount, 0U};
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(device, &transferDescription);
    if (transferBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (commandBuffer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    const SDL_GPUTextureRegion sourceRegion{
        .texture = texture,
        .mip_level = mipLevel,
        .layer = layerIndex,
        .x = 0U,
        .y = 0U,
        .z = 0U,
        .w = mipExtent,
        .h = mipExtent,
        .d = 1U,
    };
    const SDL_GPUTextureTransferInfo destinationTransfer{
        .transfer_buffer = transferBuffer,
        .offset = 0U,
        .pixels_per_row = mipExtent,
        .rows_per_layer = mipExtent,
    };
    SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationTransfer);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    const bool waited = SDL_WaitForGPUFences(device, true, &fence, 1U);
    SDL_ReleaseGPUFence(device, fence);
    if (!waited) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }

    const void* mapped = SDL_MapGPUTransferBuffer(device, transferBuffer, false);
    if (mapped == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    rgbaBytesOut.resize(byteCount);
    std::memcpy(rgbaBytesOut.data(), mapped, byteCount);
    SDL_UnmapGPUTransferBuffer(device, transferBuffer);
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    return true;
}

[[nodiscard]] inline ProceduralPbrSliceStatistics analyzeProceduralPbrSlicePair(
    const std::vector<std::uint8_t>& albedoHeightBytes, const std::vector<std::uint8_t>& normalRoughnessOcclusionBytes,
    std::uint32_t extent) noexcept {
    ProceduralPbrSliceStatistics statistics{};
    const std::size_t texelCount = static_cast<std::size_t>(extent) * extent;
    if (extent == 0U || albedoHeightBytes.size() < texelCount * 4U ||
        normalRoughnessOcclusionBytes.size() < texelCount * 4U) {
        return statistics;
    }

    double luminanceSum = 0.0;
    double heightSum = 0.0;
    double heightSquaredSum = 0.0;
    double roughnessSum = 0.0;
    double occlusionSum = 0.0;
    double absoluteNormalXSum = 0.0;
    double absoluteNormalYSum = 0.0;
    double normalXySquaredSum = 0.0;

    for (std::size_t texelIndex = 0U; texelIndex < texelCount; ++texelIndex) {
        const std::size_t byteOffset = texelIndex * 4U;
        const double encodedRed = static_cast<double>(albedoHeightBytes[byteOffset]) / 255.0;
        const double encodedGreen = static_cast<double>(albedoHeightBytes[byteOffset + 1U]) / 255.0;
        const double encodedBlue = static_cast<double>(albedoHeightBytes[byteOffset + 2U]) / 255.0;
        const double linearLuminance = 0.2126 * encodedRed * encodedRed + 0.7152 * encodedGreen * encodedGreen +
                                       0.0722 * encodedBlue * encodedBlue;
        const double height = static_cast<double>(albedoHeightBytes[byteOffset + 3U]) / 255.0;

        const double normalX = (static_cast<double>(normalRoughnessOcclusionBytes[byteOffset]) / 255.0) * 2.0 - 1.0;
        const double normalY =
            (static_cast<double>(normalRoughnessOcclusionBytes[byteOffset + 1U]) / 255.0) * 2.0 - 1.0;
        const double roughness = static_cast<double>(normalRoughnessOcclusionBytes[byteOffset + 2U]) / 255.0;
        const double occlusion = static_cast<double>(normalRoughnessOcclusionBytes[byteOffset + 3U]) / 255.0;

        luminanceSum += linearLuminance;
        heightSum += height;
        heightSquaredSum += height * height;
        roughnessSum += roughness;
        occlusionSum += occlusion;
        absoluteNormalXSum += std::abs(normalX);
        absoluteNormalYSum += std::abs(normalY);
        normalXySquaredSum += normalX * normalX + normalY * normalY;
    }

    const double inverseCount = 1.0 / static_cast<double>(texelCount);
    statistics.meanLinearLuminance = luminanceSum * inverseCount;
    statistics.meanHeight = heightSum * inverseCount;
    const double heightVariance =
        std::max(0.0, heightSquaredSum * inverseCount - statistics.meanHeight * statistics.meanHeight);
    statistics.heightStandardDeviation = std::sqrt(heightVariance);
    statistics.meanRoughness = roughnessSum * inverseCount;
    statistics.meanOcclusion = occlusionSum * inverseCount;
    statistics.meanAbsoluteNormalX = absoluteNormalXSum * inverseCount;
    statistics.meanAbsoluteNormalY = absoluteNormalYSum * inverseCount;
    statistics.normalDispersionRootMeanSquare = std::sqrt(normalXySquaredSum * inverseCount);

    if (extent >= 4U) {
        const auto rgbaDifference = [](const std::vector<std::uint8_t>& bytes, std::uint32_t extentPixels,
                                       std::uint32_t firstX, std::uint32_t firstY, std::uint32_t secondX,
                                       std::uint32_t secondY) noexcept {
            const std::size_t firstOffset = (static_cast<std::size_t>(firstY) * extentPixels + firstX) * 4U;
            const std::size_t secondOffset = (static_cast<std::size_t>(secondY) * extentPixels + secondX) * 4U;
            double channelDelta = 0.0;
            for (std::size_t channel = 0U; channel < 4U; ++channel) {
                channelDelta += std::abs(static_cast<double>(bytes[firstOffset + channel]) -
                                         static_cast<double>(bytes[secondOffset + channel]));
            }
            return channelDelta / (4.0 * 255.0);
        };

        double horizontalSeamSum = 0.0;
        double verticalSeamSum = 0.0;
        double interiorStepSum = 0.0;
        for (std::uint32_t coordinate = 0U; coordinate < extent; ++coordinate) {
            horizontalSeamSum +=
                0.5 * (rgbaDifference(albedoHeightBytes, extent, 0U, coordinate, extent - 1U, coordinate) +
                       rgbaDifference(normalRoughnessOcclusionBytes, extent, 0U, coordinate, extent - 1U, coordinate));
            verticalSeamSum +=
                0.5 * (rgbaDifference(albedoHeightBytes, extent, coordinate, 0U, coordinate, extent - 1U) +
                       rgbaDifference(normalRoughnessOcclusionBytes, extent, coordinate, 0U, coordinate, extent - 1U));
            const std::uint32_t interiorCoordinate = (coordinate + 1U) % extent;
            interiorStepSum += 0.5 * (rgbaDifference(albedoHeightBytes, extent, coordinate, extent / 2U,
                                                     interiorCoordinate, extent / 2U) +
                                      rgbaDifference(normalRoughnessOcclusionBytes, extent, extent / 2U, coordinate,
                                                     extent / 2U, interiorCoordinate));
        }
        statistics.horizontalSeamMeanDelta = horizontalSeamSum / static_cast<double>(extent);
        statistics.verticalSeamMeanDelta = verticalSeamSum / static_cast<double>(extent);
        statistics.interiorStepMeanDelta = interiorStepSum / static_cast<double>(extent);
    }
    return statistics;
}

} // namespace derivean::application::test
