#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "terrain-tile-manager/schema/TerrainTileDrawBatches.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"
#include "visibility-buffer/fn/AcquireVisibilityBufferPipelines.hpp"
#include "visibility-buffer/schema/VisibilityChannelBindings.hpp"
#include "visibility-buffer/schema/VisibilityDrawRecord.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <vector>

namespace derivean::render::terrainTileManager {

struct TerrainTileVisibilityDrawOffsets {
    std::uint32_t cdlodFirstDrawIdentifier = 0U;
    std::uint32_t volumetricFirstDrawIdentifier = 0U;
    std::uint32_t opaqueFluidFirstDrawIdentifier = 0U;
    std::uint32_t archetypeInstanceFirstDrawIdentifier = 0U;
};

namespace detail {

inline void collectTerrainTileVisibilityDraws(const TerrainTileGpuArenaState& gpuArenas,
                                              const TerrainTileDrawBatches& drawBatches,
                                              std::vector<visibilityBuffer::VisibilityDrawRecord>& drawRecordsInOut,
                                              visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut,
                                              TerrainTileVisibilityDrawOffsets& drawOffsetsOut) {
    drawOffsetsOut.cdlodFirstDrawIdentifier = static_cast<std::uint32_t>(drawRecordsInOut.size());
    if (!drawBatches.cameraCdlodBatches.empty() && gpuArenas.cdlodArena.vertexStorageBuffer != nullptr &&
        gpuArenas.staticCdlodIndexState.indexBuffer != nullptr) {
        for (const TerrainTileDrawBatches::CdlodDrawBatch& batch : drawBatches.cameraCdlodBatches) {
            drawRecordsInOut.push_back(visibilityBuffer::VisibilityDrawRecord{
                .firstVertexOrInstanceOffset = batch.firstVertex,
                .firstIndexOffset = batch.firstIndex,
                .channelAndCategoryCode =
                    static_cast<std::uint32_t>(visibilityBuffer::VisibilityChannelIdentifier::CdlodTerrain),
                .observerAltitudeMeters = drawBatches.observerAltitudeMeters,
                .morphStartDistanceMeters = batch.morphStartDistanceMeters,
                .morphEndDistanceMeters = batch.morphEndDistanceMeters,
                .observerChartEastMeters = drawBatches.observerChartMeters.x,
                .observerChartSouthMeters = drawBatches.observerChartMeters.y,
            });
        }
        channelBindingsInOut.activeChannelMask |=
            visibilityBuffer::visibilityChannelBitMask(visibilityBuffer::VisibilityChannelIdentifier::CdlodTerrain);
        channelBindingsInOut.cdlodVertexBuffer = gpuArenas.cdlodArena.vertexStorageBuffer;
        channelBindingsInOut.cdlodIndexBuffer = gpuArenas.staticCdlodIndexState.indexBuffer;
    }

    drawOffsetsOut.volumetricFirstDrawIdentifier = static_cast<std::uint32_t>(drawRecordsInOut.size());
    if (!drawBatches.cameraVolumetricBatches.empty() && gpuArenas.volumetricArena.vertexStorageBuffer != nullptr &&
        gpuArenas.volumetricArena.indexBuffer != nullptr) {
        for (const TerrainTileDrawBatches::VolumetricDrawBatch& batch : drawBatches.cameraVolumetricBatches) {
            drawRecordsInOut.push_back(visibilityBuffer::VisibilityDrawRecord{
                .firstVertexOrInstanceOffset = batch.firstVertex,
                .firstIndexOffset = batch.firstIndex,
                .channelAndCategoryCode =
                    static_cast<std::uint32_t>(visibilityBuffer::VisibilityChannelIdentifier::VolumetricTerrain),
            });
        }
        channelBindingsInOut.activeChannelMask |= visibilityBuffer::visibilityChannelBitMask(
            visibilityBuffer::VisibilityChannelIdentifier::VolumetricTerrain);
        channelBindingsInOut.volumetricVertexBuffer = gpuArenas.volumetricArena.vertexStorageBuffer;
        channelBindingsInOut.volumetricIndexBuffer = gpuArenas.volumetricArena.indexBuffer;
    }

    drawOffsetsOut.opaqueFluidFirstDrawIdentifier = static_cast<std::uint32_t>(drawRecordsInOut.size());
    if (!drawBatches.opaqueFluidBatches.empty() && gpuArenas.opaqueFluidArena.vertexStorageBuffer != nullptr &&
        gpuArenas.staticFluidIndexState.indexBuffer != nullptr) {
        for (const archetypeFluid::TileFluidDrawBatch& batch : drawBatches.opaqueFluidBatches) {
            drawRecordsInOut.push_back(visibilityBuffer::VisibilityDrawRecord{
                .firstVertexOrInstanceOffset = batch.firstVertex,
                .firstIndexOffset = batch.firstIndex,
                .channelAndCategoryCode =
                    static_cast<std::uint32_t>(visibilityBuffer::VisibilityChannelIdentifier::OpaqueFluid),
            });
        }
        channelBindingsInOut.activeChannelMask |=
            visibilityBuffer::visibilityChannelBitMask(visibilityBuffer::VisibilityChannelIdentifier::OpaqueFluid);
        channelBindingsInOut.opaqueFluidVertexBuffer = gpuArenas.opaqueFluidArena.vertexStorageBuffer;
        channelBindingsInOut.opaqueFluidIndexBuffer = gpuArenas.staticFluidIndexState.indexBuffer;
    }
}

inline void recordTerrainTileVisibilityDraws(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                             const visibilityBuffer::VisibilityBufferPipelineSet& visibilityPipelines,
                                             const TerrainTileGpuArenaState& gpuArenas,
                                             const TerrainTileDrawBatches& drawBatches,
                                             const world::PlanetSurfaceUniforms& surfaceUniforms,
                                             const TerrainTileVisibilityDrawOffsets& drawOffsets) noexcept {
    if (visibilityPipelines.cdlodVisibilityPipeline != nullptr && !drawBatches.cameraCdlodBatches.empty() &&
        gpuArenas.cdlodArena.vertexStorageBuffer != nullptr && gpuArenas.staticCdlodIndexState.indexBuffer != nullptr) {
        SDL_BindGPUGraphicsPipeline(renderPass, visibilityPipelines.cdlodVisibilityPipeline);
        SDL_GPUBuffer* vertexStorageBuffer = gpuArenas.cdlodArena.vertexStorageBuffer;
        SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
        const SDL_GPUBufferBinding indexBinding{gpuArenas.staticCdlodIndexState.indexBuffer, 0U};
        SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
        SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
        std::uint32_t drawIdentifier = drawOffsets.cdlodFirstDrawIdentifier;
        for (const TerrainTileDrawBatches::CdlodDrawBatch& batch : drawBatches.cameraCdlodBatches) {
            const visibilityBuffer::VisibilityDrawPushUniforms pushUniforms{
                .packedChannelAndDrawHeader = visibilityBuffer::packVisibilityChannelHeader(
                    visibilityBuffer::VisibilityChannelIdentifier::CdlodTerrain, drawIdentifier++),
                .firstVertexOrInstanceOffset = batch.firstVertex,
                .observerAltitudeMeters = drawBatches.observerAltitudeMeters,
                .morphStartDistanceMeters = batch.morphStartDistanceMeters,
                .morphEndDistanceMeters = batch.morphEndDistanceMeters,
                .observerChartEastMeters = drawBatches.observerChartMeters.x,
                .observerChartSouthMeters = drawBatches.observerChartMeters.y,
            };
            SDL_PushGPUVertexUniformData(commandBuffer, 1U, &pushUniforms, sizeof(pushUniforms));
            SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
        }
    }

    if (visibilityPipelines.volumetricVisibilityPipeline != nullptr && !drawBatches.cameraVolumetricBatches.empty() &&
        gpuArenas.volumetricArena.vertexStorageBuffer != nullptr && gpuArenas.volumetricArena.indexBuffer != nullptr) {
        SDL_BindGPUGraphicsPipeline(renderPass, visibilityPipelines.volumetricVisibilityPipeline);
        SDL_GPUBuffer* vertexStorageBuffer = gpuArenas.volumetricArena.vertexStorageBuffer;
        SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
        const SDL_GPUBufferBinding indexBinding{gpuArenas.volumetricArena.indexBuffer, 0U};
        SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
        SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
        std::uint32_t drawIdentifier = drawOffsets.volumetricFirstDrawIdentifier;
        for (const TerrainTileDrawBatches::VolumetricDrawBatch& batch : drawBatches.cameraVolumetricBatches) {
            const visibilityBuffer::VisibilityDrawPushUniforms pushUniforms{
                .packedChannelAndDrawHeader = visibilityBuffer::packVisibilityChannelHeader(
                    visibilityBuffer::VisibilityChannelIdentifier::VolumetricTerrain, drawIdentifier++),
                .firstVertexOrInstanceOffset = batch.firstVertex,
            };
            SDL_PushGPUVertexUniformData(commandBuffer, 1U, &pushUniforms, sizeof(pushUniforms));
            SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
        }
    }

    if (visibilityPipelines.opaqueFluidVisibilityPipeline != nullptr && !drawBatches.opaqueFluidBatches.empty() &&
        gpuArenas.opaqueFluidArena.vertexStorageBuffer != nullptr &&
        gpuArenas.staticFluidIndexState.indexBuffer != nullptr) {
        SDL_BindGPUGraphicsPipeline(renderPass, visibilityPipelines.opaqueFluidVisibilityPipeline);
        SDL_GPUBuffer* vertexStorageBuffer = gpuArenas.opaqueFluidArena.vertexStorageBuffer;
        SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
        const SDL_GPUBufferBinding indexBinding{gpuArenas.staticFluidIndexState.indexBuffer, 0U};
        SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
        SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
        std::uint32_t drawIdentifier = drawOffsets.opaqueFluidFirstDrawIdentifier;
        for (const archetypeFluid::TileFluidDrawBatch& batch : drawBatches.opaqueFluidBatches) {
            const visibilityBuffer::VisibilityDrawPushUniforms pushUniforms{
                .packedChannelAndDrawHeader = visibilityBuffer::packVisibilityChannelHeader(
                    visibilityBuffer::VisibilityChannelIdentifier::OpaqueFluid, drawIdentifier++),
                .firstVertexOrInstanceOffset = batch.firstVertex,
            };
            SDL_PushGPUVertexUniformData(commandBuffer, 1U, &pushUniforms, sizeof(pushUniforms));
            SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
        }
    }
}

} // namespace detail
} // namespace derivean::render::terrainTileManager
