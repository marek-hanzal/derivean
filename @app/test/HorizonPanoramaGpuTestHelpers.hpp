#pragma once

#include "horizon-panorama/constant/HorizonPanoramaConstants.hpp"
#include "horizon-panorama/service/HorizonPanoramaRenderer.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

namespace derivean::application::test {

struct HorizonPanoramaReadbackData {
    std::vector<std::uint16_t> halfRadianceRgba;
    std::vector<float> radialDistancesMeters;
};

struct HorizonPanoramaReadbackSummary {
    std::uint32_t nonFiniteCount = 0U;
    std::uint32_t activeTerrainTexelCount = 0U;
    std::uint32_t columnsWithTerrainCount = 0U;
    std::uint32_t minimumSilhouetteRow = render::horizonPanorama::horizonPanoramaHeightTexels;
    std::uint32_t maximumSilhouetteRow = 0U;
    float minimumHitDistanceMeters = 1.0e9f;
    float maximumHitDistanceMeters = 0.0f;
    double meanActiveLuminance = 0.0;
};

[[nodiscard]] inline bool downloadHorizonPanoramaTextures(
    SDL_GPUDevice* device, const render::horizonPanorama::HorizonPanoramaRenderer& panoramaRenderer,
    HorizonPanoramaReadbackData& outputData) {
    using namespace render::horizonPanorama;
    if (device == nullptr || panoramaRenderer.radianceAndCoverageTexture() == nullptr ||
        panoramaRenderer.radialDistanceTexture() == nullptr) {
        return false;
    }
    const std::uint32_t width = horizonPanoramaWidthTexels;
    const std::uint32_t height = horizonPanoramaHeightTexels;
    const std::uint32_t radianceBytes = width * height * 8U;
    const std::uint32_t distanceBytes = width * height * 4U;

    const SDL_GPUTransferBufferCreateInfo radianceTransferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = radianceBytes,
        .props = 0U,
    };
    const SDL_GPUTransferBufferCreateInfo distanceTransferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = distanceBytes,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* radianceTransfer = SDL_CreateGPUTransferBuffer(device, &radianceTransferInfo);
    SDL_GPUTransferBuffer* distanceTransfer = SDL_CreateGPUTransferBuffer(device, &distanceTransferInfo);
    if (radianceTransfer == nullptr || distanceTransfer == nullptr) {
        if (radianceTransfer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, radianceTransfer);
        }
        if (distanceTransfer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, distanceTransfer);
        }
        return false;
    }

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (commandBuffer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, radianceTransfer);
        SDL_ReleaseGPUTransferBuffer(device, distanceTransfer);
        return false;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        SDL_ReleaseGPUTransferBuffer(device, radianceTransfer);
        SDL_ReleaseGPUTransferBuffer(device, distanceTransfer);
        return false;
    }
    const SDL_GPUTextureRegion radianceSource{
        .texture = panoramaRenderer.radianceAndCoverageTexture(), .w = width, .h = height, .d = 1U};
    const SDL_GPUTextureTransferInfo radianceDestination{
        .transfer_buffer = radianceTransfer, .pixels_per_row = width, .rows_per_layer = height};
    const SDL_GPUTextureRegion distanceSource{
        .texture = panoramaRenderer.radialDistanceTexture(), .w = width, .h = height, .d = 1U};
    const SDL_GPUTextureTransferInfo distanceDestination{
        .transfer_buffer = distanceTransfer, .pixels_per_row = width, .rows_per_layer = height};
    SDL_DownloadFromGPUTexture(copyPass, &radianceSource, &radianceDestination);
    SDL_DownloadFromGPUTexture(copyPass, &distanceSource, &distanceDestination);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    const bool waited = fence != nullptr && SDL_WaitForGPUFences(device, true, &fence, 1U);
    if (fence != nullptr) {
        SDL_ReleaseGPUFence(device, fence);
    }

    bool succeeded = false;
    if (waited) {
        const void* mappedRadiance = SDL_MapGPUTransferBuffer(device, radianceTransfer, false);
        const void* mappedDistance = SDL_MapGPUTransferBuffer(device, distanceTransfer, false);
        if (mappedRadiance != nullptr && mappedDistance != nullptr) {
            outputData.halfRadianceRgba.resize(static_cast<std::size_t>(width) * height * 4U);
            outputData.radialDistancesMeters.resize(static_cast<std::size_t>(width) * height);
            std::memcpy(outputData.halfRadianceRgba.data(), mappedRadiance, radianceBytes);
            std::memcpy(outputData.radialDistancesMeters.data(), mappedDistance, distanceBytes);
            succeeded = true;
        }
        if (mappedRadiance != nullptr) {
            SDL_UnmapGPUTransferBuffer(device, radianceTransfer);
        }
        if (mappedDistance != nullptr) {
            SDL_UnmapGPUTransferBuffer(device, distanceTransfer);
        }
    }
    SDL_ReleaseGPUTransferBuffer(device, radianceTransfer);
    SDL_ReleaseGPUTransferBuffer(device, distanceTransfer);
    return succeeded;
}

[[nodiscard]] inline HorizonPanoramaReadbackSummary summarizeHorizonPanoramaReadback(
    const HorizonPanoramaReadbackData& data) noexcept {
    using namespace render::horizonPanorama;
    HorizonPanoramaReadbackSummary summary{};
    const std::size_t texelCount = static_cast<std::size_t>(horizonPanoramaWidthTexels) * horizonPanoramaHeightTexels;
    if (data.halfRadianceRgba.size() != texelCount * 4U || data.radialDistancesMeters.size() != texelCount) {
        return summary;
    }
    double activeLuminanceSum = 0.0;
    for (std::uint32_t column = 0U; column < horizonPanoramaWidthTexels; ++column) {
        std::uint32_t topHitRow = horizonPanoramaHeightTexels;
        for (std::uint32_t row = 0U; row < horizonPanoramaHeightTexels; ++row) {
            const std::size_t texelIndex = static_cast<std::size_t>(row) * horizonPanoramaWidthTexels + column;
            const float red =
                engine::surfaceExplorer::decodeBinary16ToFloat(data.halfRadianceRgba[texelIndex * 4U + 0U]);
            const float green =
                engine::surfaceExplorer::decodeBinary16ToFloat(data.halfRadianceRgba[texelIndex * 4U + 1U]);
            const float blue =
                engine::surfaceExplorer::decodeBinary16ToFloat(data.halfRadianceRgba[texelIndex * 4U + 2U]);
            const float alpha =
                engine::surfaceExplorer::decodeBinary16ToFloat(data.halfRadianceRgba[texelIndex * 4U + 3U]);
            const float distanceMeters = data.radialDistancesMeters[texelIndex];
            if (!std::isfinite(red) || !std::isfinite(green) || !std::isfinite(blue) || !std::isfinite(alpha) ||
                !std::isfinite(distanceMeters)) {
                ++summary.nonFiniteCount;
                continue;
            }
            if (alpha > 1.0e-4f && distanceMeters > 0.0f) {
                ++summary.activeTerrainTexelCount;
                summary.minimumHitDistanceMeters = std::min(summary.minimumHitDistanceMeters, distanceMeters);
                summary.maximumHitDistanceMeters = std::max(summary.maximumHitDistanceMeters, distanceMeters);
                activeLuminanceSum += 0.2126 * static_cast<double>(red) + 0.7152 * static_cast<double>(green) +
                                      0.0722 * static_cast<double>(blue);
                topHitRow = std::min(topHitRow, row);
            }
        }
        if (topHitRow < horizonPanoramaHeightTexels) {
            ++summary.columnsWithTerrainCount;
            summary.minimumSilhouetteRow = std::min(summary.minimumSilhouetteRow, topHitRow);
            summary.maximumSilhouetteRow = std::max(summary.maximumSilhouetteRow, topHitRow);
        }
    }
    if (summary.activeTerrainTexelCount > 0U) {
        summary.meanActiveLuminance = activeLuminanceSum / static_cast<double>(summary.activeTerrainTexelCount);
    }
    return summary;
}

[[nodiscard]] inline bool downloadFloatDepthTexture(SDL_GPUDevice* device, SDL_GPUTexture* depthTexture,
                                                    std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                    std::vector<float>& depthsOut) {
    if (device == nullptr || depthTexture == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return false;
    }
    const std::uint32_t byteSize = widthPixels * heightPixels * sizeof(float);
    const SDL_GPUTransferBufferCreateInfo transferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = byteSize,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(device, &transferInfo);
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
    const SDL_GPUTextureRegion sourceRegion{.texture = depthTexture, .w = widthPixels, .h = heightPixels, .d = 1U};
    const SDL_GPUTextureTransferInfo destinationInfo{
        .transfer_buffer = transferBuffer, .pixels_per_row = widthPixels, .rows_per_layer = heightPixels};
    SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationInfo);
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    const bool waited = fence != nullptr && SDL_WaitForGPUFences(device, true, &fence, 1U);
    if (fence != nullptr) {
        SDL_ReleaseGPUFence(device, fence);
    }
    bool succeeded = false;
    if (waited) {
        const void* mappedPointer = SDL_MapGPUTransferBuffer(device, transferBuffer, false);
        if (mappedPointer != nullptr) {
            depthsOut.resize(static_cast<std::size_t>(widthPixels) * heightPixels);
            std::memcpy(depthsOut.data(), mappedPointer, byteSize);
            SDL_UnmapGPUTransferBuffer(device, transferBuffer);
            succeeded = true;
        }
    }
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    return succeeded;
}

} // namespace derivean::application::test
