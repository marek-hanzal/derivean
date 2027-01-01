// Cohesive readback & metric analysis helpers (304 lines) for TerrainPolishGpuTests: GPU ResolvedSurfaceSample and
// reversed-Z visibility depth download, single-brick R16_FLOAT visual-to-collision parity check, and normal/albedo
// unpack.
#pragma once

#include "GpuMeshletsHiZFluidTestHelpers.hpp"

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::application::test {

struct ResolvedSurfaceReadbackPixel {
    std::uint32_t word0[4]{};
    std::uint32_t word1[4]{};
};

static_assert(sizeof(ResolvedSurfaceReadbackPixel) == 32U);

struct UndercutTerraceLedgeMetrics {
    std::uint32_t undercutColumnCount = 0U;
    double maximumCavityHeightMeters = 0.0;
    double maximumSolidLedgeThicknessMeters = 0.0;
    double maximumCavitySignedDistanceMeters = 0.0;
    double minimumLedgeSignedDistanceMeters = 0.0;
    double maximumGradientMagnitude = 0.0;
};

struct BrickCollisionParityMetrics {
    std::uint32_t comparedNodeCount = 0U;
    double maximumAbsoluteDeltaMeters = 999.0;
    double meanAbsoluteDeltaMeters = 999.0;
};

struct HeightBlendAndRestAreaMetrics {
    std::uint32_t activeHeightBlendPixelCount = 0U;
    std::uint32_t convexCurvaturePixelCount = 0U;
    std::uint32_t concaveCurvaturePixelCount = 0U;
    double calmTileDetailP20 = 0.0;
    double roughTileDetailP80 = 0.0;
    double restAreaModulationRatio = 0.0;
};

struct SurfelRootContinuityMetrics {
    std::uint32_t rootAdjacentPixelCount = 0U;
    std::uint32_t tipAdjacentPixelCount = 0U;
    double rootMeanNormalDotTerrain = 0.0;
    double tipMeanNormalDotTerrain = 0.0;
    double rootMeanAlbedoDeltaTerrain = 1.0;
    double tipMeanAlbedoDeltaTerrain = 1.0;
    bool zeroBlackTilesInLowerHalf = false;
};

struct BandABHandoffSeamMetrics {
    std::uint32_t seamBoundaryPairCount = 0U;
    double meanNormalDotAcrossSeam = 0.0;
    double meanLinearAlbedoDeltaAcrossSeam = 1.0;
    double meanImageLuminanceDeltaAcrossSeam = 255.0;
    double meanInteriorImageLuminanceDelta = 0.0;
};

[[nodiscard]] inline std::uint32_t unpackResolvedChannelIdentifier(const ResolvedSurfaceReadbackPixel& pixel) noexcept {
    return (pixel.word0[3] >> 25U) & 0x7U;
}

[[nodiscard]] inline glm::vec3 unpackOctahedralNormalWord(std::uint32_t packedWord) noexcept {
    const auto signedX = static_cast<std::int16_t>(packedWord & 0xFFFFU);
    const auto signedY = static_cast<std::int16_t>((packedWord >> 16U) & 0xFFFFU);
    const float octahedralX = std::clamp(static_cast<float>(signedX) / 32767.0f, -1.0f, 1.0f);
    const float octahedralY = std::clamp(static_cast<float>(signedY) / 32767.0f, -1.0f, 1.0f);
    glm::vec3 normal{octahedralX, 1.0f - std::abs(octahedralX) - std::abs(octahedralY), octahedralY};
    if (normal.y < 0.0f) {
        const float foldedX = (1.0f - std::abs(normal.z)) * (normal.x >= 0.0f ? 1.0f : -1.0f);
        const float foldedZ = (1.0f - std::abs(normal.x)) * (normal.z >= 0.0f ? 1.0f : -1.0f);
        normal.x = foldedX;
        normal.z = foldedZ;
    }
    const float lengthValue = glm::length(normal);
    return lengthValue > 1.0e-5f ? (normal / lengthValue) : glm::vec3{0.0f, 1.0f, 0.0f};
}

[[nodiscard]] inline glm::vec3 unpackGamma2AlbedoWord(std::uint32_t packedWord) noexcept {
    const float encodedRed = static_cast<float>(packedWord & 0xFFU) / 255.0f;
    const float encodedGreen = static_cast<float>((packedWord >> 8U) & 0xFFU) / 255.0f;
    const float encodedBlue = static_cast<float>((packedWord >> 16U) & 0xFFU) / 255.0f;
    return glm::vec3{encodedRed * encodedRed, encodedGreen * encodedGreen, encodedBlue * encodedBlue} * 1.5f;
}

[[nodiscard]] inline bool downloadResolvedSurfaceSamples(render::device::GraphicsDevice& graphicsDevice,
                                                         const render::world::PlanetSurfaceRenderer& renderer,
                                                         std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                         std::vector<ResolvedSurfaceReadbackPixel>& samplesOut,
                                                         std::vector<float>* deviceDepthsOut = nullptr) {
    samplesOut.clear();
    if (deviceDepthsOut != nullptr) {
        deviceDepthsOut->clear();
    }
    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    SDL_GPUBuffer* resolvedBuffer = renderer.visibilityBufferRenderer().resources().resolvedSurfaceBuffer;
    SDL_GPUBuffer* depthBuffer = renderer.visibilityBufferRenderer().resources().visibilityDepthBuffer;
    if (device == nullptr || resolvedBuffer == nullptr || (deviceDepthsOut != nullptr && depthBuffer == nullptr)) {
        return false;
    }
    const std::uint32_t pixelCount = widthPixels * heightPixels;
    const std::uint32_t resolvedBytes = pixelCount * static_cast<std::uint32_t>(sizeof(ResolvedSurfaceReadbackPixel));
    const std::uint32_t depthBytes =
        deviceDepthsOut != nullptr ? (pixelCount * static_cast<std::uint32_t>(sizeof(std::uint32_t))) : 0U;
    const SDL_GPUTransferBufferCreateInfo transferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = resolvedBytes + depthBytes,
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
    const SDL_GPUBufferRegion sourceRegion{resolvedBuffer, 0U, resolvedBytes};
    const SDL_GPUTransferBufferLocation destinationLocation{transferBuffer, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
    if (deviceDepthsOut != nullptr) {
        const SDL_GPUBufferRegion depthRegion{depthBuffer, 0U, depthBytes};
        const SDL_GPUTransferBufferLocation depthDestination{transferBuffer, resolvedBytes};
        SDL_DownloadFromGPUBuffer(copyPass, &depthRegion, &depthDestination);
    }
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    SDL_WaitForGPUFences(device, true, &fence, 1U);
    SDL_ReleaseGPUFence(device, fence);

    bool copied = false;
    if (void* mapped = SDL_MapGPUTransferBuffer(device, transferBuffer, false); mapped != nullptr) {
        samplesOut.resize(static_cast<std::size_t>(pixelCount));
        std::memcpy(samplesOut.data(), mapped, resolvedBytes);
        if (deviceDepthsOut != nullptr) {
            deviceDepthsOut->resize(static_cast<std::size_t>(pixelCount));
            std::memcpy(deviceDepthsOut->data(), static_cast<const std::byte*>(mapped) + resolvedBytes, depthBytes);
        }
        SDL_UnmapGPUTransferBuffer(device, transferBuffer);
        copied = true;
    }
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    return copied;
}

[[nodiscard]] inline BrickCollisionParityMetrics measureVisualToCollisionBrickParity(
    render::device::GraphicsDevice& graphicsDevice,
    const render::sparseSdf::SparseSignedDistanceRenderer& signedDistanceRenderer,
    const engine::surfaceExplorer::LocalSignedDistanceCollisionField& collisionField) {
    using namespace terrain::sparseSdf;
    BrickCollisionParityMetrics metrics{};
    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    SDL_GPUTexture* brickAtlas = signedDistanceRenderer.brickAtlasTexture();
    if (device == nullptr || brickAtlas == nullptr || !collisionField.isReady()) {
        return metrics;
    }

    const auto& activeBricks = signedDistanceRenderer.brickPoolState().activeBricks;
    const ActiveSparseSdfBrickRecord* selectedBrick = nullptr;
    for (const auto& brick : activeBricks) {
        if (brick.ringIndex > 1U || brick.slotIndex >= sparseSdfTotalBrickSlotCapacity) {
            continue;
        }
        const glm::dvec3 originMeters = glm::dvec3(brick.brickCoordinate) * static_cast<double>(brick.brickEdgeMeters);
        const glm::dvec3 oppositeMeters = originMeters + glm::dvec3(static_cast<double>(brick.brickEdgeMeters));
        if (collisionField.containsChartPoint(originMeters, 1.0) &&
            collisionField.containsChartPoint(oppositeMeters, 1.0)) {
            selectedBrick = &brick;
            if (brick.ringIndex == 0U) {
                break;
            }
        }
    }
    if (selectedBrick == nullptr) {
        return metrics;
    }

    constexpr std::uint32_t stride = sparseSdfBrickAtlasStride;
    constexpr std::uint32_t brickTexelCount = stride * stride * stride;
    constexpr std::uint32_t brickByteSize = brickTexelCount * static_cast<std::uint32_t>(sizeof(std::uint16_t));
    const std::uint32_t slotX = selectedBrick->slotIndex % sparseSdfAtlasBricksX;
    const std::uint32_t slotY = (selectedBrick->slotIndex / sparseSdfAtlasBricksX) % sparseSdfAtlasBricksY;
    const std::uint32_t slotZ = selectedBrick->slotIndex / (sparseSdfAtlasBricksX * sparseSdfAtlasBricksY);

    const SDL_GPUTransferBufferCreateInfo transferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = brickByteSize,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(device, &transferInfo);
    if (transferBuffer == nullptr) {
        return metrics;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (commandBuffer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return metrics;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return metrics;
    }
    const SDL_GPUTextureRegion sourceRegion{
        .texture = brickAtlas,
        .mip_level = 0U,
        .layer = 0U,
        .x = slotX * stride,
        .y = slotY * stride,
        .z = slotZ * stride,
        .w = stride,
        .h = stride,
        .d = stride,
    };
    const SDL_GPUTextureTransferInfo destinationInfo{
        .transfer_buffer = transferBuffer,
        .offset = 0U,
        .pixels_per_row = stride,
        .rows_per_layer = stride,
    };
    SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationInfo);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return metrics;
    }
    SDL_WaitForGPUFences(device, true, &fence, 1U);
    SDL_ReleaseGPUFence(device, fence);

    if (void* mapped = SDL_MapGPUTransferBuffer(device, transferBuffer, false); mapped != nullptr) {
        const auto* brickHalfValues = static_cast<const std::uint16_t*>(mapped);
        const double voxelMeters = static_cast<double>(selectedBrick->brickEdgeMeters) * 0.125;
        const std::uint32_t alignmentStep = selectedBrick->ringIndex == 0U ? 4U : 2U;
        const glm::dvec3 brickOrigin =
            glm::dvec3(selectedBrick->brickCoordinate) * static_cast<double>(selectedBrick->brickEdgeMeters);
        double deltaSum = 0.0;
        double maximumDelta = 0.0;
        std::uint32_t comparedNodes = 0U;
        for (std::uint32_t localZ = 0U; localZ < stride; localZ += alignmentStep) {
            for (std::uint32_t localY = 0U; localY < stride; localY += alignmentStep) {
                for (std::uint32_t localX = 0U; localX < stride; localX += alignmentStep) {
                    const glm::dvec3 chartPoint =
                        brickOrigin + glm::dvec3(static_cast<double>(localX), static_cast<double>(localY),
                                                 static_cast<double>(localZ)) *
                                          voxelMeters;
                    const glm::dvec3 gridCoordinate =
                        (chartPoint - collisionField.originChartMeters) / collisionField.voxelSpacingMeters;
                    const auto gridX = static_cast<std::uint32_t>(std::llround(gridCoordinate.x));
                    const auto gridY = static_cast<std::uint32_t>(std::llround(gridCoordinate.y));
                    const auto gridZ = static_cast<std::uint32_t>(std::llround(gridCoordinate.z));
                    if (gridX >= collisionField.samplesX || gridY >= collisionField.samplesY ||
                        gridZ >= collisionField.samplesZ) {
                        continue;
                    }
                    const std::size_t brickIndex =
                        (static_cast<std::size_t>(localZ) * stride + static_cast<std::size_t>(localY)) * stride +
                        static_cast<std::size_t>(localX);
                    const double visualSignedDistanceMeters = static_cast<double>(
                        engine::surfaceExplorer::decodeBinary16ToFloat(brickHalfValues[brickIndex]));
                    const double collisionSignedDistanceMeters =
                        static_cast<double>(collisionField.sampleGridCornerMeters(gridX, gridY, gridZ));
                    const double absoluteDelta = std::abs(visualSignedDistanceMeters - collisionSignedDistanceMeters);
                    maximumDelta = std::max(maximumDelta, absoluteDelta);
                    deltaSum += absoluteDelta;
                    ++comparedNodes;
                }
            }
        }
        metrics.comparedNodeCount = comparedNodes;
        metrics.maximumAbsoluteDeltaMeters = comparedNodes > 0U ? maximumDelta : 999.0;
        metrics.meanAbsoluteDeltaMeters = comparedNodes > 0U ? (deltaSum / static_cast<double>(comparedNodes)) : 999.0;
        SDL_UnmapGPUTransferBuffer(device, transferBuffer);
    }
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    return metrics;
}

} // namespace derivean::application::test
