#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBoundsKey.hpp"
#include "surface-volumetric-terrain/fn/PlanVisibleVolumetricChunks.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainBrickCulling.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBatchUniforms.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuArenaState.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuBrickSlot.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <span>
#include <unordered_set>
#include <vector>

namespace derivean::render::world::detail {

using CoveredChunkSet = std::unordered_set<SurfaceChunkBoundsKey, SurfaceChunkBoundsKeyHash>;

// Atomically marks a static chunk covered only when 100% of its planned vertical bricks are resident in the CPU cache
// and every non-empty brick is uploaded to the GPU arena, preventing holes or Pass-1 heightfield Z-fighting.
inline void collectAtomicCoveredVolumetricBricks(
    std::span<const PlannedVolumetricStaticChunk> plannedStaticChunks,
    const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickCache& brickCache,
    const VolumetricTerrainGpuArenaState& gpuArena, const PlanetSurfaceUniforms& surfaceUniforms,
    CoveredChunkSet& coveredChunksOut, std::vector<VolumetricTerrainGpuBrickSlot>& coveredSlotsOut,
    std::vector<VolumetricTerrainGpuBrickSlot>& cameraVisibleSlotsOut, std::size_t& visibleTriangleCountOut) {
    coveredChunksOut.clear();
    coveredSlotsOut.clear();
    cameraVisibleSlotsOut.clear();
    visibleTriangleCountOut = 0U;

    std::unordered_set<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey,
                       engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKeyHash>
        emittedBrickKeys;
    emittedBrickKeys.reserve(gpuArena.residentBricks.size());
    coveredSlotsOut.reserve(plannedStaticChunks.size() * 2U);

    for (const PlannedVolumetricStaticChunk& chunk : plannedStaticChunks) {
        if (chunk.brickKeys.empty()) {
            continue;
        }
        bool chunkCompletelyResident = true;
        for (const auto& brickKey : chunk.brickKeys) {
            const auto brickMesh = brickCache.findResidentBrick(brickKey);
            if (!brickMesh || !brickMesh->valid) {
                chunkCompletelyResident = false;
                break;
            }
            if (!brickMesh->empty && !gpuArena.residentBricks.contains(brickKey)) {
                chunkCompletelyResident = false;
                break;
            }
        }
        if (!chunkCompletelyResident) {
            continue;
        }
        coveredChunksOut.insert(chunk.chunkBoundsKey);
        for (const auto& brickKey : chunk.brickKeys) {
            if (!emittedBrickKeys.insert(brickKey).second) {
                continue;
            }
            if (const auto iterator = gpuArena.residentBricks.find(brickKey);
                iterator != gpuArena.residentBricks.end() && iterator->second.indexCount >= 3U) {
                coveredSlotsOut.push_back(iterator->second);
            }
        }
    }

    std::array<glm::vec4, 6U> cameraPlanes{};
    const std::size_t cameraPlaneCount =
        extractVolumetricClipFrustumPlanes(surfaceUniforms.viewProjection, true, cameraPlanes);
    const glm::vec3 eyeMeters(surfaceUniforms.eyeMetersAndRadius);
    cameraVisibleSlotsOut.reserve(coveredSlotsOut.size());
    for (const VolumetricTerrainGpuBrickSlot& slot : coveredSlotsOut) {
        if (isVolumetricCurvedBoxVisibleInFrustum(slot.minimumCurvedMeters, slot.maximumCurvedMeters, eyeMeters,
                                                  cameraPlanes, cameraPlaneCount)) {
            cameraVisibleSlotsOut.push_back(slot);
            visibleTriangleCountOut += static_cast<std::size_t>(slot.indexCount / 3U);
        }
    }
}

inline void issueIndexedVolumetricBrickDraws(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                             const VolumetricTerrainGpuArenaState& gpuArena,
                                             const PlanetSurfaceUniforms& passUniforms,
                                             std::span<const VolumetricTerrainGpuBrickSlot> candidateSlots,
                                             bool filterAgainstPassFrustum, bool includeLowerDepthPlane) noexcept {
    if (candidateSlots.empty() || gpuArena.vertexStorageBuffer == nullptr || gpuArena.indexBuffer == nullptr) {
        return;
    }
    std::array<glm::vec4, 6U> frustumPlanes{};
    std::size_t planeCount = 0U;
    if (filterAgainstPassFrustum) {
        planeCount =
            extractVolumetricClipFrustumPlanes(passUniforms.viewProjection, includeLowerDepthPlane, frustumPlanes);
    }
    const glm::vec3 eyeMeters(passUniforms.eyeMetersAndRadius);

    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &gpuArena.vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{gpuArena.indexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));

    for (const VolumetricTerrainGpuBrickSlot& slot : candidateSlots) {
        if (filterAgainstPassFrustum &&
            !isVolumetricCurvedBoxVisibleInFrustum(slot.minimumCurvedMeters, slot.maximumCurvedMeters, eyeMeters,
                                                   frustumPlanes, planeCount)) {
            continue;
        }
        const VolumetricTerrainBatchUniforms batchUniforms{.baseVertexOffset = slot.firstVertex};
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &batchUniforms, sizeof(batchUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, slot.indexCount, 1U, slot.firstIndex, 0, 0U);
    }
}

} // namespace derivean::render::world::detail
