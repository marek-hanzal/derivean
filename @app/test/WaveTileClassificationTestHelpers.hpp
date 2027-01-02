// Cohesive GPU test helpers (416 lines): host packing, GPU buffer/HDR readback, synthetic mixed-boundary Visibility
// Buffer torture generator, and linear-HDR / sRGB parity comparators for WaveTileClassificationGpuTests.
#pragma once

#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::application::test {

struct ResolvedSurfaceSampleHost {
    std::uint32_t word0[4];
    std::uint32_t word1[4];
};

static_assert(sizeof(ResolvedSurfaceSampleHost) == 32U);

struct HdrParityComparisonMetrics {
    double normalizedSrgbMeanAbsoluteError = 0.0;
    double maximumLinearHdrDifference = 0.0;
    int maximumSrgbByteDifference = 0;
    std::uint64_t nonFiniteSampleCount = 0U;
    std::uint64_t differingPixelCount = 0U;
};

[[nodiscard]] inline double computeMedianDouble(std::vector<double> samples) noexcept {
    if (samples.empty()) {
        return 0.0;
    }
    std::sort(samples.begin(), samples.end());
    const std::size_t middleIndex = samples.size() / 2U;
    return (samples.size() % 2U == 1U) ? samples[middleIndex]
                                       : 0.5 * (samples[middleIndex - 1U] + samples[middleIndex]);
}

[[nodiscard]] inline float halfBitsToFloat(std::uint16_t halfBits) noexcept {
    const std::uint32_t sign = static_cast<std::uint32_t>(halfBits & 0x8000U) << 16U;
    const std::uint32_t exponent = (halfBits >> 10U) & 0x1FU;
    const std::uint32_t mantissa = halfBits & 0x03FFU;
    if (exponent == 0U) {
        if (mantissa == 0U) {
            return sign != 0U ? -0.0f : 0.0f;
        }
        const float subnormalValue = (static_cast<float>(mantissa) / 1024.0f) * (1.0f / 16384.0f);
        return sign != 0U ? -subnormalValue : subnormalValue;
    }
    const std::uint32_t floatBits = (exponent == 31U) ? (sign | 0x7F800000U | (mantissa << 13U))
                                                      : (sign | ((exponent + 112U) << 23U) | (mantissa << 13U));
    float output = 0.0f;
    std::memcpy(&output, &floatBits, sizeof(output));
    return output;
}

[[nodiscard]] inline std::uint16_t floatToHalfBits(float value) noexcept {
    std::uint32_t floatBits = 0U;
    std::memcpy(&floatBits, &value, sizeof(floatBits));
    const std::uint32_t sign = (floatBits >> 16U) & 0x8000U;
    const std::int32_t exponent = static_cast<std::int32_t>((floatBits >> 23U) & 0xFFU) - 127 + 15;
    const std::uint32_t mantissa = floatBits & 0x007FFFFFU;
    if (exponent <= 0) {
        return static_cast<std::uint16_t>(sign);
    }
    if (exponent >= 31) {
        return static_cast<std::uint16_t>(sign | 0x7BFFU);
    }
    return static_cast<std::uint16_t>(sign | (static_cast<std::uint32_t>(exponent) << 10U) | (mantissa >> 13U));
}

[[nodiscard]] inline std::uint32_t packHostOctahedralNormal(const glm::vec3& unitNormal) noexcept {
    const float componentSum = std::abs(unitNormal.x) + std::abs(unitNormal.y) + std::abs(unitNormal.z);
    const glm::vec3 projected = componentSum > 1.0e-7f ? (unitNormal / componentSum) : glm::vec3{0.0f, 1.0f, 0.0f};
    float octahedralX = projected.x;
    float octahedralZ = projected.z;
    if (projected.y < 0.0f) {
        const float foldedX = (1.0f - std::abs(octahedralZ)) * (octahedralX >= 0.0f ? 1.0f : -1.0f);
        const float foldedZ = (1.0f - std::abs(octahedralX)) * (octahedralZ >= 0.0f ? 1.0f : -1.0f);
        octahedralX = foldedX;
        octahedralZ = foldedZ;
    }
    const auto quantizedX = static_cast<std::int32_t>(std::lround(std::clamp(octahedralX, -1.0f, 1.0f) * 32767.0f));
    const auto quantizedZ = static_cast<std::int32_t>(std::lround(std::clamp(octahedralZ, -1.0f, 1.0f) * 32767.0f));
    return (static_cast<std::uint32_t>(quantizedX) & 0xFFFFU) |
           ((static_cast<std::uint32_t>(quantizedZ) & 0xFFFFU) << 16U);
}

[[nodiscard]] inline std::uint32_t packHostUnorm8x4(float channelX, float channelY, float channelZ,
                                                    float channelW) noexcept {
    const auto packByte = [](float value) noexcept -> std::uint32_t {
        return static_cast<std::uint32_t>(std::lround(std::clamp(value, 0.0f, 1.0f) * 255.0f)) & 0xFFU;
    };
    return packByte(channelX) | (packByte(channelY) << 8U) | (packByte(channelZ) << 16U) | (packByte(channelW) << 24U);
}

[[nodiscard]] inline ResolvedSurfaceSampleHost makeSyntheticResolvedSample(
    const glm::vec3& normalDirection, const glm::vec3& linearAlbedoRgb, float bakedOcclusion, float roughness,
    float wetness, float channelParameterZ, float waterContactProximity, float temperatureKelvin, bool moltenFlag,
    std::uint32_t channelIdentifier, float horizontalFootprintMeters, float verticalFootprintMeters,
    float analyticalScaledCurvature, std::uint32_t primaryMatterClass, std::uint32_t secondaryMatterClass,
    float secondaryMatterBlend, std::uint32_t coneShadowByte = 0U, std::uint32_t coneOcclusionByte = 0U) noexcept {
    const glm::vec3 unitNormal = glm::normalize(normalDirection);
    const auto encodeGamma2 = [](float linearValue) noexcept -> float {
        return std::sqrt(std::clamp(linearValue / 1.5f, 0.0f, 1.0f));
    };
    const std::uint32_t quantizedBlend =
        static_cast<std::uint32_t>(std::lround(std::clamp(secondaryMatterBlend, 0.0f, 1.0f) * 63.0f)) & 0x3FU;
    ResolvedSurfaceSampleHost sample{};
    sample.word0[0] = packHostOctahedralNormal(unitNormal);
    sample.word0[1] = packHostUnorm8x4(encodeGamma2(linearAlbedoRgb.r), encodeGamma2(linearAlbedoRgb.g),
                                       encodeGamma2(linearAlbedoRgb.b), bakedOcclusion);
    sample.word0[2] = packHostUnorm8x4(roughness, wetness, channelParameterZ, waterContactProximity);
    sample.word0[3] = static_cast<std::uint32_t>(floatToHalfBits(temperatureKelvin)) | (32U << 16U) |
                      (moltenFlag ? (1U << 24U) : 0U) | ((channelIdentifier & 0x7U) << 25U);
    sample.word1[0] = static_cast<std::uint32_t>(floatToHalfBits(horizontalFootprintMeters)) |
                      (static_cast<std::uint32_t>(floatToHalfBits(verticalFootprintMeters)) << 16U);
    sample.word1[1] = static_cast<std::uint32_t>(floatToHalfBits(0.0f)) |
                      (static_cast<std::uint32_t>(floatToHalfBits(analyticalScaledCurvature)) << 16U);
    sample.word1[2] = (primaryMatterClass & 0x1FU) | ((secondaryMatterClass & 0x1FU) << 5U) | (quantizedBlend << 10U) |
                      ((coneShadowByte & 0xFFU) << 16U) | ((coneOcclusionByte & 0xFFU) << 24U);
    sample.word1[3] = 0U;
    return sample;
}

[[nodiscard]] inline std::uint32_t encodeReversedZDepthBits(float linearDepthMeters, float nearPlaneMeters,
                                                            float farPlaneMeters) noexcept {
    const float denominator = std::max(linearDepthMeters * (farPlaneMeters - nearPlaneMeters), 1.0e-6f);
    const float deviceDepth =
        std::clamp((nearPlaneMeters * (farPlaneMeters - linearDepthMeters)) / denominator, 1.0e-6f, 0.99999f);
    std::uint32_t depthBits = 0U;
    std::memcpy(&depthBits, &deviceDepth, sizeof(depthBits));
    return depthBits;
}

inline void populateSyntheticMixedBoundaryTortureFrame(std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                       float nearPlaneMeters, float farPlaneMeters,
                                                       std::vector<std::uint32_t>& depthBufferOut,
                                                       std::vector<ResolvedSurfaceSampleHost>& sampleBufferOut) {
    const std::size_t pixelCount = static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels);
    depthBufferOut.assign(pixelCount, 0U);
    sampleBufferOut.assign(pixelCount, ResolvedSurfaceSampleHost{});
    const std::uint32_t farDepthBits = encodeReversedZDepthBits(140.0f, nearPlaneMeters, farPlaneMeters);
    const std::uint32_t nearDepthBits = encodeReversedZDepthBits(24.0f, nearPlaneMeters, farPlaneMeters);

    for (std::uint32_t pixelY = 0U; pixelY < heightPixels; ++pixelY) {
        const std::uint32_t tileY = pixelY / render::visibilityBuffer::deferredShadingTileSizePixels;
        for (std::uint32_t pixelX = 0U; pixelX < widthPixels; ++pixelX) {
            const std::uint32_t tileX = pixelX / render::visibilityBuffer::deferredShadingTileSizePixels;
            const std::size_t linearIndex = static_cast<std::size_t>(pixelY) * widthPixels + pixelX;
            if (tileY == 1U) {
                continue; // 100% empty-sky tile row verifying zero-fragment culling.
            }
            if (tileY == 0U && tileX == 0U) {
                depthBufferOut[linearIndex] = farDepthBits;
                sampleBufferOut[linearIndex] =
                    makeSyntheticResolvedSample({0.05f, 0.997f, 0.05f}, {0.26f, 0.25f, 0.24f}, 0.95f, 0.86f, 0.0f, 0.0f,
                                                0.0f, 290.0f, false, 1U, 0.18f, 0.18f, 0.0f, 0U, 0U, 0.0f);
            } else if (tileY == 0U && tileX == 1U) {
                depthBufferOut[linearIndex] = farDepthBits;
                const std::uint32_t primaryClass = ((pixelX & 15U) < 8U) ? 0U : 1U;
                const float blend = static_cast<float>(pixelX & 31U) / 31.0f;
                sampleBufferOut[linearIndex] =
                    makeSyntheticResolvedSample({0.10f, 0.99f, 0.08f}, {0.30f, 0.24f, 0.19f}, 0.90f, 0.85f, 0.0f, 0.0f,
                                                0.0f, 292.0f, false, 1U, 0.22f, 0.22f, 0.02f, primaryClass, 6U, blend);
            } else if (tileY == 0U && tileX == 2U) {
                depthBufferOut[linearIndex] = farDepthBits;
                sampleBufferOut[linearIndex] =
                    makeSyntheticResolvedSample({0.04f, 0.998f, 0.03f}, {0.20f, 0.19f, 0.18f}, 0.92f, 0.74f, 0.65f,
                                                0.0f, 0.45f, 286.0f, false, 1U, 0.16f, 0.16f, 0.0f, 2U, 2U, 0.0f);
            } else if (tileY == 0U && tileX == 3U) {
                depthBufferOut[linearIndex] = farDepthBits;
                const glm::vec3 steepNormal =
                    ((pixelY & 7U) < 4U) ? glm::vec3{0.78f, 0.56f, 0.28f} : glm::vec3{0.25f, 0.52f, 0.82f};
                sampleBufferOut[linearIndex] =
                    makeSyntheticResolvedSample(steepNormal, {0.34f, 0.26f, 0.20f}, 0.88f, 0.84f, 0.0f, 0.0f, 0.0f,
                                                291.0f, false, 1U, 0.14f, 0.14f, 0.35f, 1U, 4U, 0.45f);
            } else {
                const std::uint32_t lanePattern = (pixelX * 3U + pixelY * 7U) % 9U;
                if (lanePattern == 0U) {
                    continue; // Empty sky inside active wave/tile boundary.
                }
                depthBufferOut[linearIndex] = (lanePattern <= 3U) ? nearDepthBits : farDepthBits;
                if (lanePattern == 1U) {
                    // Cold near-surface cryosphere snow + ice (triggers micro-glint + cryosphere).
                    sampleBufferOut[linearIndex] = makeSyntheticResolvedSample(
                        {0.15f, 0.98f, 0.10f}, {0.82f, 0.86f, 0.92f}, 1.0f, 0.55f, 0.0f, 0.0f, 0.0f, 250.0f, false, 1U,
                        0.04f, 0.04f, 0.12f, 10U, 11U, 0.35f);
                } else if (lanePattern == 2U) {
                    // Incandescent molten thermal emission (> 1300 K).
                    sampleBufferOut[linearIndex] =
                        makeSyntheticResolvedSample({0.12f, 0.98f, 0.12f}, {0.06f, 0.05f, 0.05f}, 1.0f, 0.62f, 0.0f,
                                                    0.0f, 0.0f, 1480.0f, true, 1U, 0.08f, 0.08f, 0.0f, 2U, 2U, 0.0f);
                } else if (lanePattern == 3U) {
                    // Dynamic surface voxel channel.
                    sampleBufferOut[linearIndex] =
                        makeSyntheticResolvedSample({0.35f, 0.88f, 0.32f}, {0.32f, 0.30f, 0.27f}, 1.0f, 0.82f, 0.1f,
                                                    0.0f, 0.0f, 290.0f, false, 5U, 0.05f, 0.05f, 0.0f, 0U, 0U, 0.0f);
                } else if (lanePattern == 4U) {
                    // 3D Surfel vegetation tuft channel.
                    sampleBufferOut[linearIndex] = makeSyntheticResolvedSample(
                        {0.20f, 0.95f, 0.22f}, {0.10f, 0.18f, 0.06f}, 0.9f, 0.90f, 0.0f, 0.8f, 0.9f, 289.0f, false, 7U,
                        0.05f, 0.05f, 0.0f, 9U, 9U, 0.0f, 40U, 30U);
                } else if (lanePattern == 5U) {
                    // Sparse SDF terrain channel with packed cone shadow + occlusion.
                    sampleBufferOut[linearIndex] = makeSyntheticResolvedSample(
                        {0.55f, 0.72f, 0.42f}, {0.38f, 0.28f, 0.22f}, 0.85f, 0.86f, 0.0f, 0.0f, 0.0f, 288.0f, false, 6U,
                        0.08f, 0.08f, -0.25f, 3U, 0U, 0.40f, 80U, 64U);
                } else if (lanePattern == 6U) {
                    // Wet capillary shoreline near surface.
                    sampleBufferOut[linearIndex] =
                        makeSyntheticResolvedSample({0.08f, 0.99f, 0.08f}, {0.22f, 0.21f, 0.19f}, 0.94f, 0.72f, 0.75f,
                                                    0.0f, 0.85f, 288.0f, false, 1U, 0.06f, 0.06f, 0.0f, 2U, 7U, 0.50f);
                } else {
                    // Dry horizontal dual-material terrain crossing boundaries.
                    sampleBufferOut[linearIndex] =
                        makeSyntheticResolvedSample({0.06f, 0.995f, 0.06f}, {0.28f, 0.25f, 0.21f}, 0.92f, 0.88f, 0.0f,
                                                    0.0f, 0.0f, 291.0f, false, 1U, 0.12f, 0.12f, 0.0f, 0U, 6U, 0.30f);
                }
            }
        }
    }
}

[[nodiscard]] inline bool uploadHostBufferToGpu(SDL_GPUDevice* device, const void* sourceData, std::size_t byteCount,
                                                SDL_GPUBuffer* destinationBuffer) noexcept {
    if (device == nullptr || sourceData == nullptr || byteCount == 0U || destinationBuffer == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferCreateInfo transferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = static_cast<std::uint32_t>(byteCount),
        .props = 0U,
    };
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(device, &transferInfo);
    if (transferBuffer == nullptr) {
        return false;
    }
    void* mapped = SDL_MapGPUTransferBuffer(device, transferBuffer, false);
    if (mapped == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    std::memcpy(mapped, sourceData, byteCount);
    SDL_UnmapGPUTransferBuffer(device, transferBuffer);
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
    const SDL_GPUTransferBufferLocation sourceLocation{transferBuffer, 0U};
    const SDL_GPUBufferRegion destinationRegion{destinationBuffer, 0U, static_cast<std::uint32_t>(byteCount)};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    const bool waited = fence != nullptr && SDL_WaitForGPUFences(device, true, &fence, 1U);
    if (fence != nullptr) {
        SDL_ReleaseGPUFence(device, fence);
    }
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    return waited;
}

[[nodiscard]] inline bool downloadGpuBufferToHost(SDL_GPUDevice* device, SDL_GPUBuffer* sourceBuffer,
                                                  std::size_t byteCount, void* destinationData) noexcept {
    if (device == nullptr || sourceBuffer == nullptr || byteCount == 0U || destinationData == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferCreateInfo transferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = static_cast<std::uint32_t>(byteCount),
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
    const SDL_GPUBufferRegion sourceRegion{sourceBuffer, 0U, static_cast<std::uint32_t>(byteCount)};
    const SDL_GPUTransferBufferLocation destinationLocation{transferBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    const bool waited = fence != nullptr && SDL_WaitForGPUFences(device, true, &fence, 1U);
    if (fence != nullptr) {
        SDL_ReleaseGPUFence(device, fence);
    }
    if (!waited) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    const void* mapped = SDL_MapGPUTransferBuffer(device, transferBuffer, false);
    if (mapped == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    std::memcpy(destinationData, mapped, byteCount);
    SDL_UnmapGPUTransferBuffer(device, transferBuffer);
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    return true;
}

[[nodiscard]] inline bool downloadRgba16FloatTextureToHost(SDL_GPUDevice* device, SDL_GPUTexture* sourceTexture,
                                                           std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                           std::vector<std::uint16_t>& halfPixelsOut) {
    if (device == nullptr || sourceTexture == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return false;
    }
    const std::size_t byteCount = static_cast<std::size_t>(widthPixels) * heightPixels * 8U;
    const SDL_GPUTransferBufferCreateInfo transferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = static_cast<std::uint32_t>(byteCount),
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
    const SDL_GPUTextureRegion sourceRegion{.texture = sourceTexture, .w = widthPixels, .h = heightPixels, .d = 1U};
    const SDL_GPUTextureTransferInfo destinationInfo{
        .transfer_buffer = transferBuffer, .pixels_per_row = widthPixels, .rows_per_layer = heightPixels};
    SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationInfo);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    const bool waited = fence != nullptr && SDL_WaitForGPUFences(device, true, &fence, 1U);
    if (fence != nullptr) {
        SDL_ReleaseGPUFence(device, fence);
    }
    if (!waited) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    const void* mapped = SDL_MapGPUTransferBuffer(device, transferBuffer, false);
    if (mapped == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    halfPixelsOut.resize(static_cast<std::size_t>(widthPixels) * heightPixels * 4U);
    std::memcpy(halfPixelsOut.data(), mapped, byteCount);
    SDL_UnmapGPUTransferBuffer(device, transferBuffer);
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    return true;
}

[[nodiscard]] inline HdrParityComparisonMetrics compareLinearHdrTargets(
    const std::vector<std::uint16_t>& referenceHalfRgba, const std::vector<std::uint16_t>& candidateHalfRgba) noexcept {
    HdrParityComparisonMetrics metrics{};
    const std::size_t pixelCount = std::min(referenceHalfRgba.size(), candidateHalfRgba.size()) / 4U;
    double srgbAbsoluteErrorSum = 0.0;
    const auto linearToSrgbByte = [](float linearValue) noexcept -> int {
        const float toneMapped = std::max(linearValue, 0.0f) / (1.0f + std::max(linearValue, 0.0f));
        const float srgbValue = std::pow(std::clamp(toneMapped, 0.0f, 1.0f), 1.0f / 2.2f);
        return static_cast<int>(std::lround(srgbValue * 255.0f));
    };
    for (std::size_t pixelIndex = 0U; pixelIndex < pixelCount; ++pixelIndex) {
        bool pixelDiffers = false;
        for (std::size_t channel = 0U; channel < 3U; ++channel) {
            const float referenceValue = halfBitsToFloat(referenceHalfRgba[pixelIndex * 4U + channel]);
            const float candidateValue = halfBitsToFloat(candidateHalfRgba[pixelIndex * 4U + channel]);
            if (!std::isfinite(referenceValue) || !std::isfinite(candidateValue)) {
                ++metrics.nonFiniteSampleCount;
                continue;
            }
            const double linearDifference = std::abs(static_cast<double>(referenceValue) - candidateValue);
            metrics.maximumLinearHdrDifference = std::max(metrics.maximumLinearHdrDifference, linearDifference);
            const int byteDifference = std::abs(linearToSrgbByte(referenceValue) - linearToSrgbByte(candidateValue));
            metrics.maximumSrgbByteDifference = std::max(metrics.maximumSrgbByteDifference, byteDifference);
            srgbAbsoluteErrorSum += static_cast<double>(byteDifference);
            if (byteDifference > 0) {
                pixelDiffers = true;
            }
        }
        if (pixelDiffers) {
            ++metrics.differingPixelCount;
        }
    }
    const double totalChannels = static_cast<double>(std::max<std::size_t>(pixelCount * 3U, 1U));
    metrics.normalizedSrgbMeanAbsoluteError = (srgbAbsoluteErrorSum / totalChannels) / 255.0;
    return metrics;
}

} // namespace derivean::application::test
