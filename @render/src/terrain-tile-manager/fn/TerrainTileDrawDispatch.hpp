#pragma once

#include "archetype-fluid/schema/ArchetypeFluidPassUniforms.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainBrickCulling.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBatchUniforms.hpp"
#include "terrain-tile-manager/fn/AcquireCdlodTerrainPipelines.hpp"
#include "terrain-tile-manager/schema/CdlodTerrainBatchUniforms.hpp"
#include "terrain-tile-manager/schema/TerrainTileDrawBatches.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <span>

namespace derivean::render::terrainTileManager {
namespace detail {

[[nodiscard]] inline bool curvedBoxFitsInsideDistanceSquared(const glm::vec3& minimumCurvedMeters,
                                                             const glm::vec3& maximumCurvedMeters,
                                                             const glm::vec3& eyeMeters,
                                                             float maximumDistanceSquared) noexcept {
    const glm::vec3 farthestDelta =
        glm::max(glm::abs(minimumCurvedMeters - eyeMeters), glm::abs(maximumCurvedMeters - eyeMeters));
    return glm::dot(farthestDelta, farthestDelta) <= maximumDistanceSquared;
}

[[nodiscard]] inline bool allCameraTerrainBatchesFitInsideDistanceSquared(const TerrainTileDrawBatches& drawBatches,
                                                                          const glm::vec3& eyeMeters,
                                                                          float maximumDistanceSquared) noexcept {
    for (const TerrainTileDrawBatches::CdlodDrawBatch& batch : drawBatches.cameraCdlodBatches) {
        if (!batch.hasCurvedBounds ||
            !curvedBoxFitsInsideDistanceSquared(batch.minimumCurvedMeters, batch.maximumCurvedMeters, eyeMeters,
                                                maximumDistanceSquared)) {
            return false;
        }
    }
    for (const TerrainTileDrawBatches::VolumetricDrawBatch& batch : drawBatches.cameraVolumetricBatches) {
        if (!curvedBoxFitsInsideDistanceSquared(batch.minimumCurvedMeters, batch.maximumCurvedMeters, eyeMeters,
                                                maximumDistanceSquared)) {
            return false;
        }
    }
    return true;
}

inline void issueCdlodDepthIndexedDraws(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                        const TerrainTileGpuArenaState::CdlodSolidArena& cdlodArena,
                                        SDL_GPUBuffer* staticIndexBuffer,
                                        const world::PlanetSurfaceUniforms& passUniforms,
                                        const TerrainTileDrawBatches& drawBatches,
                                        std::span<const TerrainTileDrawBatches::CdlodDrawBatch> batches,
                                        bool filterAgainstPassFrustum, bool includeLowerDepthPlane) noexcept {
    if (batches.empty() || cdlodArena.vertexStorageBuffer == nullptr || staticIndexBuffer == nullptr) {
        return;
    }
    std::array<glm::vec4, 6U> frustumPlanes{};
    std::size_t planeCount = 0U;
    if (filterAgainstPassFrustum) {
        planeCount = world::extractVolumetricClipFrustumPlanes(passUniforms.viewProjection, includeLowerDepthPlane,
                                                               frustumPlanes);
    }
    const glm::vec3 eyeMeters(passUniforms.eyeMetersAndRadius);

    SDL_GPUBuffer* vertexStorageBuffer = cdlodArena.vertexStorageBuffer;
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{staticIndexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));

    for (const TerrainTileDrawBatches::CdlodDrawBatch& batch : batches) {
        if (filterAgainstPassFrustum && batch.hasCurvedBounds &&
            !world::isVolumetricCurvedBoxVisibleInFrustum(batch.minimumCurvedMeters, batch.maximumCurvedMeters,
                                                          eyeMeters, frustumPlanes, planeCount)) {
            continue;
        }
        const CdlodTerrainBatchUniforms batchUniforms{
            .baseVertexOffset = batch.firstVertex,
            .morphStartDistanceMeters = batch.morphStartDistanceMeters,
            .morphEndDistanceMeters = batch.morphEndDistanceMeters,
            .observerAltitudeMeters = drawBatches.observerAltitudeMeters,
            .observerChartEastMeters = drawBatches.observerChartMeters.x,
            .observerChartSouthMeters = drawBatches.observerChartMeters.y,
        };
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &batchUniforms, sizeof(batchUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
    }
}

inline void issueVolumetricDepthIndexedDraws(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                             const TerrainTileGpuArenaState::VolumetricSolidArena& volumetricArena,
                                             const world::PlanetSurfaceUniforms& passUniforms,
                                             std::span<const TerrainTileDrawBatches::VolumetricDrawBatch> batches,
                                             bool filterAgainstPassFrustum, bool includeLowerDepthPlane) noexcept {
    if (batches.empty() || volumetricArena.vertexStorageBuffer == nullptr || volumetricArena.indexBuffer == nullptr) {
        return;
    }
    std::array<glm::vec4, 6U> frustumPlanes{};
    std::size_t planeCount = 0U;
    if (filterAgainstPassFrustum) {
        planeCount = world::extractVolumetricClipFrustumPlanes(passUniforms.viewProjection, includeLowerDepthPlane,
                                                               frustumPlanes);
    }
    const glm::vec3 eyeMeters(passUniforms.eyeMetersAndRadius);

    SDL_GPUBuffer* vertexStorageBuffer = volumetricArena.vertexStorageBuffer;
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{volumetricArena.indexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));

    for (const TerrainTileDrawBatches::VolumetricDrawBatch& batch : batches) {
        if (filterAgainstPassFrustum &&
            !world::isVolumetricCurvedBoxVisibleInFrustum(batch.minimumCurvedMeters, batch.maximumCurvedMeters,
                                                          eyeMeters, frustumPlanes, planeCount)) {
            continue;
        }
        const world::VolumetricTerrainBatchUniforms batchUniforms{.baseVertexOffset = batch.firstVertex};
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &batchUniforms, sizeof(batchUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
    }
}

inline void issueOpaqueFluidDepthDraws(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                       SDL_GPUGraphicsPipeline* opaqueFluidDepthPipeline,
                                       const TerrainTileGpuArenaState& gpuArenas,
                                       const world::PlanetSurfaceUniforms& passUniforms,
                                       std::span<const archetypeFluid::TileFluidDrawBatch> batches) noexcept {
    if (opaqueFluidDepthPipeline == nullptr || batches.empty() ||
        gpuArenas.opaqueFluidArena.vertexStorageBuffer == nullptr ||
        gpuArenas.staticFluidIndexState.indexBuffer == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, opaqueFluidDepthPipeline);
    SDL_GPUBuffer* vertexStorageBuffer = gpuArenas.opaqueFluidArena.vertexStorageBuffer;
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{gpuArenas.staticFluidIndexState.indexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));
    for (const archetypeFluid::TileFluidDrawBatch& batch : batches) {
        const archetypeFluid::ArchetypeFluidBatchUniforms batchUniforms{batch.firstVertex, 0U, 0U, 0U};
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &batchUniforms, sizeof(batchUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
    }
}

inline void recordTerrainTileDepthDraws(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                        SDL_GPUGraphicsPipeline* cdlodDepthPipeline,
                                        SDL_GPUGraphicsPipeline* volumetricDepthPipeline,
                                        const TerrainTileGpuArenaState& gpuArenas,
                                        const TerrainTileDrawBatches& drawBatches,
                                        const world::PlanetSurfaceUniforms& passUniforms,
                                        world::SurfaceDepthPassMode depthPassMode) noexcept {
    const bool isShadowCascade = depthPassMode == world::SurfaceDepthPassMode::ShadowCascade;
    if (cdlodDepthPipeline != nullptr && gpuArenas.staticCdlodIndexState.indexBuffer != nullptr) {
        const auto cdlodSlots =
            isShadowCascade ? std::span<const TerrainTileDrawBatches::CdlodDrawBatch>{drawBatches.shadowCdlodBatches}
                            : std::span<const TerrainTileDrawBatches::CdlodDrawBatch>{drawBatches.cameraCdlodBatches};
        if (!cdlodSlots.empty()) {
            SDL_BindGPUGraphicsPipeline(renderPass, cdlodDepthPipeline);
            issueCdlodDepthIndexedDraws(renderPass, commandBuffer, gpuArenas.cdlodArena,
                                        gpuArenas.staticCdlodIndexState.indexBuffer, passUniforms, drawBatches,
                                        cdlodSlots, isShadowCascade, false);
        }
    }
    if (volumetricDepthPipeline != nullptr) {
        const auto volumetricSlots =
            isShadowCascade
                ? std::span<const TerrainTileDrawBatches::VolumetricDrawBatch>{drawBatches.shadowVolumetricBatches}
                : std::span<const TerrainTileDrawBatches::VolumetricDrawBatch>{drawBatches.cameraVolumetricBatches};
        if (!volumetricSlots.empty()) {
            SDL_BindGPUGraphicsPipeline(renderPass, volumetricDepthPipeline);
            issueVolumetricDepthIndexedDraws(renderPass, commandBuffer, gpuArenas.volumetricArena, passUniforms,
                                             volumetricSlots, isShadowCascade, false);
        }
    }
    if (!drawBatches.opaqueFluidBatches.empty()) {
        SDL_GPUGraphicsPipeline* opaqueFluidDepthPipeline = lookupOpaqueFluidDepthPipeline(cdlodDepthPipeline);
        issueOpaqueFluidDepthDraws(renderPass, commandBuffer, opaqueFluidDepthPipeline, gpuArenas, passUniforms,
                                   drawBatches.opaqueFluidBatches);
    }
}

} // namespace detail
} // namespace derivean::render::terrainTileManager
