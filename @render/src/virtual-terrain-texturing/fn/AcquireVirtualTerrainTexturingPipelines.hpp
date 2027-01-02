#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "virtual-terrain-texturing/constant/VirtualTerrainTexturingConstants.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingPipelineSet.hpp"

namespace derivean::render::virtualTerrainTexturing {

[[nodiscard]] inline VirtualTerrainTexturingPipelineSet acquireVirtualTerrainTexturingPipelineSet(
    const device::GraphicsDevice& graphicsDevice) {
    VirtualTerrainTexturingPipelineSet pipelines{};
    pipelines.preparePagesPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/virtual-terrain-texturing/PrepareVirtualTerrainPages.comp",
        .readOnlyStorageBufferCount = 0U,
        .readWriteStorageBufferCount = 4U,
        .uniformBufferCount = 2U,
        .threadCountX = virtualTerrainPrepareThreadGroupSize,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    pipelines.markPagesPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/virtual-terrain-texturing/MarkVirtualTerrainPages.comp",
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = virtualTerrainMarkThreadGroupSize,
        .threadCountY = virtualTerrainMarkThreadGroupSize,
        .threadCountZ = 1U,
    });
    pipelines.allocatePagesPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/virtual-terrain-texturing/AllocateVirtualTerrainPages.comp",
        .readOnlyStorageBufferCount = 0U,
        .readWriteStorageBufferCount = 5U,
        .uniformBufferCount = 1U,
        .threadCountX = virtualTerrainAllocateThreadGroupSize,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    pipelines.bakeDirtyPagesPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/virtual-terrain-texturing/BakeVirtualTerrainPages.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageTextureCount = 2U,
        .uniformBufferCount = 4U,
        .threadCountX = virtualTerrainBakeThreadGroupSize,
        .threadCountY = virtualTerrainBakeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 6U,
    });
    pipelines.compressDirtyPagesBc7Pipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/virtual-terrain-texturing/CompressVirtualTerrainPagesBc7.comp",
        .readOnlyStorageBufferCount = 0U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 2U,
        .readWriteStorageTextureCount = 0U,
        .uniformBufferCount = 0U,
        .threadCountX = virtualTerrainCompressThreadGroupSize,
        .threadCountY = virtualTerrainCompressThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 0U,
    });
    return pipelines;
}

} // namespace derivean::render::virtualTerrainTexturing
