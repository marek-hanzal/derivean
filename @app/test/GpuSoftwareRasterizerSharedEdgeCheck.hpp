// Focused GPU watertightness contract check for Issue #826 (A-P1-2; 255 lines): dispatches the real
// SoftwareRasterizeGpuMeshlets pipeline on 64x64 px (int32) and 160x160 px (int64_t) shared-edge quads where every
// diagonal pixel center falls directly on the shared edge (rawEdge == 0), asserting zero cracks & zero duplicates.
#pragma once

#include "WaveTileClassificationTestHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/fn/AcquireGpuMeshletSoftwareRasterPipelines.hpp"
#include "gpu-meshlets/fn/QuantizeGpuTerrainMeshletVertex.hpp"
#include "gpu-meshlets/fn/RecordGpuMeshletSoftwareRasterPasses.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "unified-memory/fn/UploadUnifiedResourcesHelpers.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <cstdio>
#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::application::test {

enum class SharedEdgeQuadMode : std::uint8_t { TriangleZeroOnly = 0U, TriangleOneOnly = 1U, CombinedQuad = 2U };

[[nodiscard]] inline std::array<render::gpuMeshlets::GpuTerrainMeshletVertex,
                                render::gpuMeshlets::gpuTerrainMeshletSurfaceVertexCount>
buildSyntheticSharedEdgeQuadMeshletVertices(const render::gpuMeshlets::GpuTerrainMeshletQuantizationBounds& bounds,
                                            SharedEdgeQuadMode mode) noexcept {
    std::array<render::gpuMeshlets::GpuTerrainMeshletVertex, render::gpuMeshlets::gpuTerrainMeshletSurfaceVertexCount>
        vertices{};
    constexpr glm::vec3 upwardNormal{0.0f, 1.0f, 0.0f};
    for (std::uint32_t southIndex = 0U; southIndex < render::gpuMeshlets::gpuTerrainMeshletGridPointsPerSide;
         ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < render::gpuMeshlets::gpuTerrainMeshletGridPointsPerSide;
             ++eastIndex) {
            float normalizedEast = eastIndex == 0U ? 0.0f : 1.0f;
            float normalizedSouth = southIndex == 0U ? 0.0f : 1.0f;
            if (mode == SharedEdgeQuadMode::TriangleZeroOnly && eastIndex >= 1U && southIndex >= 1U) {
                normalizedEast = 0.0f;
                normalizedSouth = 1.0f;
            } else if (mode == SharedEdgeQuadMode::TriangleOneOnly && eastIndex == 0U && southIndex == 0U) {
                normalizedEast = 1.0f;
                normalizedSouth = 0.0f;
            }
            const std::uint32_t slot = southIndex * render::gpuMeshlets::gpuTerrainMeshletGridPointsPerSide + eastIndex;
            vertices[slot] = render::gpuMeshlets::packGpuTerrainMeshletVertexNormalized(normalizedEast, normalizedSouth,
                                                                                        0.0f, upwardNormal, bounds);
        }
    }
    return vertices;
}

[[nodiscard]] inline bool dispatchSyntheticSoftwareMeshletAndReadback(
    SDL_GPUDevice* device, SDL_GPUComputePipeline* clearPipeline, SDL_GPUComputePipeline* rasterizePipeline,
    const render::world::PlanetSurfaceUniforms& surfaceUniforms,
    const render::visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const std::array<render::gpuMeshlets::GpuTerrainMeshletVertex,
                     render::gpuMeshlets::gpuTerrainMeshletSurfaceVertexCount>& vertices,
    const render::gpuMeshlets::GpuTerrainMeshletQuantizationBounds& bounds, std::uint32_t targetDimensionPixels,
    std::vector<std::uint64_t>& softwareVisibilityHostOut) noexcept {
    const auto createBuffer = [device](SDL_GPUBufferUsageFlags usage, std::uint32_t byteSize) noexcept {
        const SDL_GPUBufferCreateInfo createInfo{usage, byteSize, 0U};
        return SDL_CreateGPUBuffer(device, &createInfo);
    };
    const std::uint32_t pixelCount = targetDimensionPixels * targetDimensionPixels;
    const std::uint32_t visibilityBytes = pixelCount * static_cast<std::uint32_t>(sizeof(std::uint64_t));
    constexpr std::uint32_t verticesBytes =
        static_cast<std::uint32_t>(sizeof(render::gpuMeshlets::GpuTerrainMeshletVertex) *
                                   render::gpuMeshlets::gpuTerrainMeshletSurfaceVertexCount);
    constexpr std::uint32_t boundsBytes =
        static_cast<std::uint32_t>(sizeof(render::gpuMeshlets::GpuTerrainMeshletQuantizationBounds));
    constexpr std::uint32_t indirectWordsCount = 20U;
    constexpr std::uint32_t indirectBytes = indirectWordsCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    std::array<SDL_GPUBuffer*, 5U> buffers{{
        createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
                     visibilityBytes),
        createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, sizeof(std::uint32_t)),
        createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, verticesBytes),
        createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, boundsBytes),
        createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_INDIRECT, indirectBytes),
    }};
    const auto releaseBuffers = [&]() noexcept {
        for (SDL_GPUBuffer* buffer : buffers) {
            if (buffer != nullptr) {
                SDL_ReleaseGPUBuffer(device, buffer);
            }
        }
    };
    for (SDL_GPUBuffer* buffer : buffers) {
        if (buffer == nullptr) {
            releaseBuffers();
            return false;
        }
    }
    constexpr std::uint32_t zeroMeshletIndex = 0U;
    std::array<std::uint32_t, indirectWordsCount> indirectWords{};
    indirectWords[4U] = indirectWords[5U] = indirectWords[6U] = 1U;
    indirectWords[12U] = render::gpuMeshlets::computeClearSoftwareVisibilityRowGroupsX(targetDimensionPixels);
    indirectWords[13U] = targetDimensionPixels;
    indirectWords[14U] = 1U;
    indirectWords[18U] = indirectWords[19U] = targetDimensionPixels - 1U;

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (commandBuffer == nullptr) {
        releaseBuffers();
        return false;
    }
    const bool uploaded =
        render::unifiedMemory::uploadBufferViaUnifiedRingOrStaged(device, commandBuffer, buffers[1U], 0U,
                                                                  &zeroMeshletIndex, sizeof(std::uint32_t), false) &&
        render::unifiedMemory::uploadBufferViaUnifiedRingOrStaged(device, commandBuffer, buffers[2U], 0U,
                                                                  vertices.data(), verticesBytes, false) &&
        render::unifiedMemory::uploadBufferViaUnifiedRingOrStaged(device, commandBuffer, buffers[3U], 0U, &bounds,
                                                                  boundsBytes, false) &&
        render::unifiedMemory::uploadBufferViaUnifiedRingOrStaged(device, commandBuffer, buffers[4U], 0U,
                                                                  indirectWords.data(), indirectBytes, false);
    const bool dispatched = uploaded && render::gpuMeshlets::recordGpuMeshletSoftwareRasterPasses(
                                            commandBuffer, surfaceUniforms, cameraFrameUniforms,
                                            render::gpuMeshlets::GpuMeshletSoftwareRasterDispatchInputs{
                                                .clearSoftwareVisibilityPipeline = clearPipeline,
                                                .softwareRasterizePipeline = rasterizePipeline,
                                                .softwareVisibilityBuffer = buffers[0U],
                                                .softwareVisibleMeshletIndicesBuffer = buffers[1U],
                                                .meshletVerticesBuffer = buffers[2U],
                                                .meshletQuantizationBoundsBuffer = buffers[3U],
                                                .indirectDispatchBuffer = buffers[4U],
                                                .softwareListBaseOffset = 0U,
                                                .softwareCountWordOffset = 4U,
                                                .softwareDispatchByteOffset = 4U * sizeof(std::uint32_t),
                                                .clearDispatchByteOffset = 12U * sizeof(std::uint32_t),
                                                .maximumMeshletCount = 1U,
                                                .recordClearPass = true,
                                            });
    if (!dispatched) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        releaseBuffers();
        return false;
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    const bool waited = fence != nullptr && SDL_WaitForGPUFences(device, true, &fence, 1U);
    if (fence != nullptr) {
        SDL_ReleaseGPUFence(device, fence);
    }
    softwareVisibilityHostOut.assign(pixelCount, 0ULL);
    const bool downloaded =
        waited && downloadGpuBufferToHost(device, buffers[0U], visibilityBytes, softwareVisibilityHostOut.data());
    releaseBuffers();
    return downloaded;
}

[[nodiscard]] inline bool verifySingleSharedEdgeQuadWatertightness(render::device::GraphicsDevice& graphicsDevice,
                                                                   std::uint32_t quadSizePixels,
                                                                   std::uint32_t targetDimensionPixels,
                                                                   const char* caseLabel) noexcept {
    SDL_GPUComputePipeline* clearPipeline = nullptr;
    SDL_GPUComputePipeline* rasterizePipeline = nullptr;
    render::gpuMeshlets::acquireGpuMeshletSoftwareRasterPipelines(graphicsDevice, clearPipeline, rasterizePipeline);
    if (clearPipeline == nullptr || rasterizePipeline == nullptr) {
        return false;
    }

    const float halfTarget = 0.5f * static_cast<float>(targetDimensionPixels);
    const float halfQuad = 0.5f * static_cast<float>(quadSizePixels);
    const float inverseHalfTarget = 1.0f / halfTarget;
    render::world::PlanetSurfaceUniforms surfaceUniforms{};
    surfaceUniforms.eyeMetersAndRadius = {0.0f, 0.0f, 0.0f, 6'371'000.0f};
    surfaceUniforms.viewProjection = glm::mat4{0.0f};
    surfaceUniforms.viewProjection[0][0] = inverseHalfTarget;
    surfaceUniforms.viewProjection[2][1] = -inverseHalfTarget;
    surfaceUniforms.viewProjection[3][2] = 0.5f;
    surfaceUniforms.viewProjection[3][3] = 1.0f;

    render::visibilityBuffer::VisibilityCameraFrameUniforms cameraFrameUniforms{};
    cameraFrameUniforms.targetAndViewportDimensions = {targetDimensionPixels, targetDimensionPixels, 0U, 0U};
    cameraFrameUniforms.viewportExtentAndReserved = {targetDimensionPixels, targetDimensionPixels, 1U, 4U};

    const auto bounds = render::gpuMeshlets::buildGpuTerrainMeshletQuantizationBounds(
        -halfQuad, -halfQuad, static_cast<float>(quadSizePixels), 0.0f, 0.0f, 0.0f, 0U);
    const auto verticesZero = buildSyntheticSharedEdgeQuadMeshletVertices(bounds, SharedEdgeQuadMode::TriangleZeroOnly);
    const auto verticesOne = buildSyntheticSharedEdgeQuadMeshletVertices(bounds, SharedEdgeQuadMode::TriangleOneOnly);
    const auto verticesCombined = buildSyntheticSharedEdgeQuadMeshletVertices(bounds, SharedEdgeQuadMode::CombinedQuad);

    std::vector<std::uint64_t> entriesZero;
    std::vector<std::uint64_t> entriesOne;
    std::vector<std::uint64_t> entriesCombined;
    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    if (!dispatchSyntheticSoftwareMeshletAndReadback(device, clearPipeline, rasterizePipeline, surfaceUniforms,
                                                     cameraFrameUniforms, verticesZero, bounds, targetDimensionPixels,
                                                     entriesZero) ||
        !dispatchSyntheticSoftwareMeshletAndReadback(device, clearPipeline, rasterizePipeline, surfaceUniforms,
                                                     cameraFrameUniforms, verticesOne, bounds, targetDimensionPixels,
                                                     entriesOne) ||
        !dispatchSyntheticSoftwareMeshletAndReadback(device, clearPipeline, rasterizePipeline, surfaceUniforms,
                                                     cameraFrameUniforms, verticesCombined, bounds,
                                                     targetDimensionPixels, entriesCombined)) {
        return false;
    }

    const std::uint32_t quadMinimumPixel = (targetDimensionPixels - quadSizePixels) / 2U;
    const std::uint32_t quadMaximumPixelExclusive = quadMinimumPixel + quadSizePixels;
    std::uint32_t triangleZeroPixelCount = 0U, triangleOnePixelCount = 0U, duplicateWritePixelCount = 0U;
    std::uint32_t interiorCrackPixelCount = 0U, combinedParityMismatchCount = 0U;
    std::uint32_t sharedDiagonalZeroCount = 0U, sharedDiagonalOneCount = 0U;
    std::uint32_t sharedDiagonalDuplicateCount = 0U, sharedDiagonalCrackCount = 0U;
    for (std::uint32_t pixelY = 0U; pixelY < targetDimensionPixels; ++pixelY) {
        for (std::uint32_t pixelX = 0U; pixelX < targetDimensionPixels; ++pixelX) {
            const std::size_t linearIndex =
                static_cast<std::size_t>(pixelY) * static_cast<std::size_t>(targetDimensionPixels) + pixelX;
            const bool hitZero = (entriesZero[linearIndex] >> 32U) != 0U;
            const bool hitOne = (entriesOne[linearIndex] >> 32U) != 0U;
            const bool hitCombined = (entriesCombined[linearIndex] >> 32U) != 0U;
            triangleZeroPixelCount += hitZero ? 1U : 0U;
            triangleOnePixelCount += hitOne ? 1U : 0U;
            duplicateWritePixelCount += (hitZero && hitOne) ? 1U : 0U;
            combinedParityMismatchCount += (hitCombined != (hitZero || hitOne)) ? 1U : 0U;
            const bool insideQuad = pixelX >= quadMinimumPixel && pixelX < quadMaximumPixelExclusive &&
                                    pixelY >= quadMinimumPixel && pixelY < quadMaximumPixelExclusive;
            interiorCrackPixelCount += (insideQuad && (!hitCombined || !(hitZero || hitOne))) ? 1U : 0U;
            if (insideQuad && (pixelX + pixelY == targetDimensionPixels - 1U)) {
                sharedDiagonalZeroCount += hitZero ? 1U : 0U;
                sharedDiagonalOneCount += hitOne ? 1U : 0U;
                sharedDiagonalDuplicateCount += (hitZero && hitOne) ? 1U : 0U;
                sharedDiagonalCrackCount += (!hitZero && !hitOne) ? 1U : 0U;
            }
        }
    }

    const std::uint32_t expectedQuadPixels = quadSizePixels * quadSizePixels;
    const bool passed = duplicateWritePixelCount == 0U && interiorCrackPixelCount == 0U &&
                        combinedParityMismatchCount == 0U && sharedDiagonalDuplicateCount == 0U &&
                        sharedDiagonalCrackCount == 0U &&
                        (sharedDiagonalZeroCount + sharedDiagonalOneCount == quadSizePixels) &&
                        (triangleZeroPixelCount + triangleOnePixelCount == expectedQuadPixels) &&
                        triangleZeroPixelCount > 0U && triangleOnePixelCount > 0U;
    std::printf("[software-raster] shared-edge-%s (%ux%u): tri0=%u tri1=%u expected=%u | "
                "cracks=%u duplicates=%u diag(t0=%u,t1=%u,dup=%u,crack=%u) parityMismatch=%u -> %s\n",
                caseLabel, quadSizePixels, quadSizePixels, triangleZeroPixelCount, triangleOnePixelCount,
                expectedQuadPixels, interiorCrackPixelCount, duplicateWritePixelCount, sharedDiagonalZeroCount,
                sharedDiagonalOneCount, sharedDiagonalDuplicateCount, sharedDiagonalCrackCount,
                combinedParityMismatchCount, passed ? "PASS" : "FAIL");
    return passed;
}

[[nodiscard]] inline bool verifyLargeSharedEdgeQuadWatertightness(
    render::device::GraphicsDevice& graphicsDevice) noexcept {
    bool passed = true;
    passed &= verifySingleSharedEdgeQuadWatertightness(graphicsDevice, 64U, 128U, "64x64-int32");
    passed &= verifySingleSharedEdgeQuadWatertightness(graphicsDevice, 160U, 256U, "160x160-int64");
    return passed;
}

} // namespace derivean::application::test
