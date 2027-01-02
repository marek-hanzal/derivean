// GPU readback helpers for Issue #867 (Zero-Growth Silhouette Stability & Extreme LOD regression suite).
#pragma once

#include "AdaptiveTerrainReadbackSnapshot.hpp"
#include "AdaptiveTerrainTriangleCollisionParityCheck.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/fn/BuildStaticMeshletIndexTable.hpp"
#include "gpu-meshlets/fn/QuantizeGpuTerrainMeshletVertex.hpp"
#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/schema/LiveMesoSurfaceTilePoolBindings.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::application::test {

struct RidgeApproachProbeMetrics {
    bool valid = false;
    bool highDynamicRangeZeroNotANumberAndInfinity = false;
    std::uint32_t activeLeafCount = 0U;
    double minimumCrestLeafEdgeMeters = 9999.0;
    double macroCrestMeanElevationMeters = 0.0;
    std::uint32_t coveredSampleCount = 0U;
};

[[nodiscard]] inline bool auditBakedLiveMesoZeroMeanLayer(
    SDL_GPUDevice* device, const terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings& bindings,
    double& meanDeltaMetersOut, double& maximumAbsoluteDeltaMetersOut, double& standardDeviationMetersOut,
    bool& allFiniteOut) noexcept {
    meanDeltaMetersOut = 999.0;
    maximumAbsoluteDeltaMetersOut = 999.0;
    standardDeviationMetersOut = 0.0;
    allFiniteOut = false;
    if (device == nullptr || !bindings.active || bindings.elevationDeltaMetersArray == nullptr) {
        return false;
    }
    const std::uint32_t validMask = bindings.uniforms.poolFlagsAndDimensions.x;
    std::uint32_t activeLayer = 0xFFFFFFFFU;
    for (std::uint32_t quadrantIndex = 0U; quadrantIndex < 4U; ++quadrantIndex) {
        if ((validMask & (1U << quadrantIndex)) != 0U) {
            activeLayer = bindings.uniforms.quadrantLayerIndices[static_cast<int>(quadrantIndex)];
            break;
        }
    }
    if (activeLayer >= terrain::meso_evolution::liveMesoTileSlotCount) {
        return false;
    }

    constexpr std::uint32_t dimension = terrain::meso_evolution::liveMesoElevationDimension;
    constexpr std::uint32_t layerBytes = dimension * dimension * static_cast<std::uint32_t>(sizeof(std::uint16_t));
    const SDL_GPUTransferBufferCreateInfo transferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = layerBytes,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* downloadBuffer = SDL_CreateGPUTransferBuffer(device, &transferInfo);
    if (downloadBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    SDL_GPUCopyPass* copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        SDL_ReleaseGPUTransferBuffer(device, downloadBuffer);
        return false;
    }
    const SDL_GPUTextureRegion sourceRegion{
        bindings.elevationDeltaMetersArray, 0U, activeLayer, 0U, 0U, 0U, dimension, dimension, 1U};
    const SDL_GPUTextureTransferInfo destinationInfo{downloadBuffer, 0U, dimension, dimension};
    SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationInfo);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    bool waited = false;
    if (fence != nullptr) {
        waited = SDL_WaitForGPUFences(device, true, &fence, 1U);
        SDL_ReleaseGPUFence(device, fence);
    }
    if (!waited) {
        SDL_ReleaseGPUTransferBuffer(device, downloadBuffer);
        return false;
    }

    const auto* halfWords = static_cast<const std::uint16_t*>(SDL_MapGPUTransferBuffer(device, downloadBuffer, false));
    if (halfWords == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, downloadBuffer);
        return false;
    }
    double sum = 0.0;
    double squaredSum = 0.0;
    double maximumAbsolute = 0.0;
    std::uint64_t sampleCount = 0U;
    bool finite = true;
    for (std::uint32_t row = 256U; row < dimension - 256U; row += 2U) {
        for (std::uint32_t column = 256U; column < dimension - 256U; column += 2U) {
            const float value = engine::surfaceExplorer::decodeBinary16ToFloat(
                halfWords[static_cast<std::size_t>(row) * dimension + column]);
            if (!std::isfinite(value)) {
                finite = false;
                continue;
            }
            const double delta = static_cast<double>(value);
            sum += delta;
            squaredSum += delta * delta;
            maximumAbsolute = std::max(maximumAbsolute, std::abs(delta));
            ++sampleCount;
        }
    }
    SDL_UnmapGPUTransferBuffer(device, downloadBuffer);
    SDL_ReleaseGPUTransferBuffer(device, downloadBuffer);
    if (sampleCount == 0U) {
        return false;
    }
    const double mean = sum / static_cast<double>(sampleCount);
    const double variance = std::max(0.0, squaredSum / static_cast<double>(sampleCount) - mean * mean);
    meanDeltaMetersOut = mean;
    maximumAbsoluteDeltaMetersOut = maximumAbsolute;
    standardDeviationMetersOut = std::sqrt(variance);
    allFiniteOut = finite;
    return true;
}

[[nodiscard]] inline RidgeApproachProbeMetrics measureRidgeCrestFromAdaptiveGpuTriangles(
    render::device::GraphicsDevice& graphicsDevice, const render::adaptiveTerrain::AdaptiveTerrainRenderer& adaptive,
    double crestCenterEastMeters, double crestCenterSouthMeters) {
    RidgeApproachProbeMetrics metrics{};
    const AdaptiveTerrainReadbackSnapshot snapshot = downloadAdaptiveTerrainQuadtreeSnapshot(graphicsDevice, adaptive);
    SDL_GPUBuffer* verticesBuffer = adaptive.activePatchVerticesBuffer();
    SDL_GPUBuffer* boundsBuffer = adaptive.activePatchQuantizationBoundsBuffer();
    if (!snapshot.valid || verticesBuffer == nullptr || boundsBuffer == nullptr) {
        return metrics;
    }
    metrics.activeLeafCount = snapshot.activeLeafCount;
    constexpr double footprintHalfSpanMeters = 24.0;
    std::vector<std::uint32_t> overlappingLeaves;
    for (std::uint32_t leafIndex = 0U; leafIndex < snapshot.activeLeafCount; ++leafIndex) {
        const glm::vec4 node = snapshot.leafPatchNodes[leafIndex];
        const double nodeWest = static_cast<double>(node.x);
        const double nodeNorth = static_cast<double>(node.y);
        const double nodeEdge = static_cast<double>(node.z);
        if (nodeWest + nodeEdge >= crestCenterEastMeters - footprintHalfSpanMeters - 1.0 &&
            nodeWest <= crestCenterEastMeters + footprintHalfSpanMeters + 1.0 &&
            nodeNorth + nodeEdge >= crestCenterSouthMeters - footprintHalfSpanMeters - 1.0 &&
            nodeNorth <= crestCenterSouthMeters + footprintHalfSpanMeters + 1.0) {
            overlappingLeaves.push_back(leafIndex);
            metrics.minimumCrestLeafEdgeMeters = std::min(metrics.minimumCrestLeafEdgeMeters, nodeEdge);
        }
    }
    if (overlappingLeaves.empty()) {
        return metrics;
    }
    constexpr std::uint32_t surfaceVerticesPerPatch = render::gpuMeshlets::gpuTerrainMeshletSurfaceVertexCount;
    constexpr std::uint32_t patchVertexBytes =
        surfaceVerticesPerPatch * static_cast<std::uint32_t>(sizeof(render::gpuMeshlets::GpuTerrainMeshletVertex));
    constexpr std::uint32_t boundsByteSize =
        static_cast<std::uint32_t>(sizeof(render::gpuMeshlets::GpuTerrainMeshletQuantizationBounds));
    std::vector<render::gpuMeshlets::GpuTerrainMeshletVertex> vertices(
        static_cast<std::size_t>(overlappingLeaves.size()) * surfaceVerticesPerPatch);
    std::vector<render::gpuMeshlets::GpuTerrainMeshletQuantizationBounds> bounds(overlappingLeaves.size());
    for (std::size_t slot = 0U; slot < overlappingLeaves.size(); ++slot) {
        const std::uint32_t leafIndex = overlappingLeaves[slot];
        if (!downloadAdaptiveTerrainBufferRange(graphicsDevice.deviceHandle(), verticesBuffer,
                                                leafIndex * patchVertexBytes, patchVertexBytes,
                                                vertices.data() + slot * surfaceVerticesPerPatch) ||
            !downloadAdaptiveTerrainBufferRange(graphicsDevice.deviceHandle(), boundsBuffer, leafIndex * boundsByteSize,
                                                boundsByteSize, &bounds[slot])) {
            return metrics;
        }
    }
    const auto indexTable = render::gpuMeshlets::buildStaticMeshletIndexTable();
    constexpr std::uint32_t surfaceIndexCount = render::gpuMeshlets::gpuTerrainMeshletSurfaceTriangleCount * 3U;
    double elevationSum = 0.0;
    for (int southStep = -2; southStep <= 2; ++southStep) {
        for (int eastStep = -2; eastStep <= 2; ++eastStep) {
            const double probeEast = crestCenterEastMeters + static_cast<double>(eastStep) * 10.0;
            const double probeSouth = crestCenterSouthMeters + static_cast<double>(southStep) * 10.0;
            double triangleElevation = 0.0;
            bool hit = false;
            for (std::size_t slot = 0U; slot < overlappingLeaves.size() && !hit; ++slot) {
                const auto* patchVertices = vertices.data() + slot * surfaceVerticesPerPatch;
                for (std::uint32_t indexOffset = 0U; indexOffset < surfaceIndexCount; indexOffset += 3U) {
                    const glm::vec3 position0 = render::gpuMeshlets::unpackGpuTerrainMeshletChartPosition(
                        patchVertices[indexTable[indexOffset]], bounds[slot], false);
                    const glm::vec3 position1 = render::gpuMeshlets::unpackGpuTerrainMeshletChartPosition(
                        patchVertices[indexTable[indexOffset + 1U]], bounds[slot], false);
                    const glm::vec3 position2 = render::gpuMeshlets::unpackGpuTerrainMeshletChartPosition(
                        patchVertices[indexTable[indexOffset + 2U]], bounds[slot], false);
                    if (interpolateAdaptiveTriangleElevationMeters(position0, position1, position2, probeEast,
                                                                   probeSouth, triangleElevation)) {
                        hit = true;
                        break;
                    }
                }
            }
            if (hit) {
                elevationSum += triangleElevation;
                ++metrics.coveredSampleCount;
            }
        }
    }
    if (metrics.coveredSampleCount > 0U) {
        metrics.macroCrestMeanElevationMeters = elevationSum / static_cast<double>(metrics.coveredSampleCount);
        metrics.valid = true;
    }
    return metrics;
}

} // namespace derivean::application::test
