#pragma once

#include "device/fn/GpuCommandCounters.hpp"
#include "horizon-panorama/constant/HorizonPanoramaConstants.hpp"
#include "horizon-panorama/fn/BuildHorizonPanoramaUniforms.hpp"
#include "horizon-panorama/schema/HorizonPanoramaCacheState.hpp"
#include "horizon-panorama/schema/HorizonPanoramaResources.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "terrain-bounce/service/TerrainBounceRadianceMap.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::horizonPanorama::detail {

[[nodiscard]] inline bool recordHorizonPanoramaSliceComputePass(
    SDL_GPUCommandBuffer* commandBuffer, const HorizonPanoramaPipelineSet& pipelines,
    const HorizonPanoramaResources& resources, SDL_GPUSampler* linearClampSampler,
    const HorizonPanoramaCacheState& activeCacheState, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms, SDL_GPUBuffer* columnContextClipmapBuffer,
    SDL_GPUTexture* atmosphereDirectTransmittanceTexture,
    const world::AtmosphereLookupSamplingUniforms& atmosphereLookupUniforms, std::uint32_t startColumnIndex,
    std::uint32_t endColumnIndex, const world::VolumetricCloudNoiseTextures* volumetricCloudNoise = nullptr,
    const terrainBounce::TerrainBounceRadianceMap* terrainBounceRadianceMap = nullptr) noexcept {
    const std::uint32_t columnCount = endColumnIndex > startColumnIndex ? (endColumnIndex - startColumnIndex) : 0U;
    if (columnCount == 0U) {
        return true;
    }

    const terrainBounce::TerrainBounceSamplingUniforms terrainBounceUniforms =
        (terrainBounceRadianceMap != nullptr && terrainBounceRadianceMap->isActiveForCurrentFrame())
            ? terrainBounceRadianceMap->samplingUniforms()
            : terrainBounce::TerrainBounceSamplingUniforms{};
    const HorizonPanoramaUpdateUniforms updateUniforms =
        buildHorizonPanoramaUpdateUniforms(activeCacheState, startColumnIndex, endColumnIndex, terrainBounceUniforms);

    // Pass 1: 1D front-to-back height sweep per azimuth column (tiny register footprint, writes radial distance +
    // counts).
    const SDL_GPUStorageTextureReadWriteBinding distanceWriteBinding{
        .texture = resources.radialDistanceTexture,
        .mip_level = 0U,
        .layer = 0U,
        .cycle = false,
        .padding1 = 0U,
        .padding2 = 0U,
        .padding3 = 0U,
    };
    const SDL_GPUStorageBufferReadWriteBinding countsWriteBinding{
        .buffer = resources.columnActivePixelCountsBuffer,
        .cycle = false,
        .padding1 = 0U,
        .padding2 = 0U,
        .padding3 = 0U,
    };
    SDL_GPUComputePass* sweepPass =
        SDL_BeginGPUComputePass(commandBuffer, &distanceWriteBinding, 1U, &countsWriteBinding, 1U);
    if (sweepPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(sweepPass, pipelines.sweepGeometryPipeline);
    SDL_BindGPUComputeStorageBuffers(sweepPass, 0U, &columnContextClipmapBuffer, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &updateUniforms, sizeof(updateUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &gridUniforms, sizeof(gridUniforms));
    const std::uint32_t sweepGroupsX =
        (columnCount + horizonPanoramaSweepThreadGroupSize - 1U) / horizonPanoramaSweepThreadGroupSize;
    SDL_DispatchGPUCompute(sweepPass, sweepGroupsX, 1U, 1U);
    SDL_EndGPUComputePass(sweepPass);

    // Pass 2: 2D full-GPU-occupancy shading of visible terrain texels (empty sky/near rows exit in 1 instruction).
    const SDL_GPUStorageTextureReadWriteBinding radianceWriteBinding{
        .texture = resources.radianceAndCoverageTexture,
        .mip_level = 0U,
        .layer = 0U,
        .cycle = false,
        .padding1 = 0U,
        .padding2 = 0U,
        .padding3 = 0U,
    };
    SDL_GPUComputePass* shadePass = SDL_BeginGPUComputePass(commandBuffer, &radianceWriteBinding, 1U, nullptr, 0U);
    if (shadePass == nullptr) {
        return false;
    }
    const bool hasCloudNoise =
        volumetricCloudNoise != nullptr && volumetricCloudNoise->shapeVolumeTexture() != nullptr &&
        volumetricCloudNoise->detailVolumeTexture() != nullptr && volumetricCloudNoise->volumeSampler() != nullptr;
    SDL_GPUTexture* const bounceTexture =
        (terrainBounceRadianceMap != nullptr && terrainBounceRadianceMap->radianceTexture() != nullptr)
            ? terrainBounceRadianceMap->radianceTexture()
            : resources.fallbackTransmittanceTexture;
    const std::array<SDL_GPUTextureSamplerBinding, 5U> shadeSamplers{{
        {atmosphereDirectTransmittanceTexture != nullptr ? atmosphereDirectTransmittanceTexture
                                                         : resources.fallbackTransmittanceTexture,
         linearClampSampler},
        {resources.radialDistanceTexture, resources.panoramaNearestRepeatClampSampler},
        {hasCloudNoise ? volumetricCloudNoise->shapeVolumeTexture() : resources.fallbackCloudNoiseTexture,
         hasCloudNoise ? volumetricCloudNoise->volumeSampler() : linearClampSampler},
        {hasCloudNoise ? volumetricCloudNoise->detailVolumeTexture() : resources.fallbackCloudNoiseTexture,
         hasCloudNoise ? volumetricCloudNoise->volumeSampler() : linearClampSampler},
        {bounceTexture, linearClampSampler},
    }};
    SDL_BindGPUComputePipeline(shadePass, pipelines.shadeSlicePipeline);
    SDL_BindGPUComputeSamplers(shadePass, 0U, shadeSamplers.data(), static_cast<std::uint32_t>(shadeSamplers.size()));
    SDL_BindGPUComputeStorageBuffers(shadePass, 0U, &columnContextClipmapBuffer, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &updateUniforms, sizeof(updateUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &gridUniforms, sizeof(gridUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 3U, &atmosphereLookupUniforms, sizeof(atmosphereLookupUniforms));
    const std::uint32_t shadeGroupsX =
        (columnCount + horizonPanoramaShadeThreadGroupWidth - 1U) / horizonPanoramaShadeThreadGroupWidth;
    const std::uint32_t shadeGroupsY = (horizonPanoramaHeightTexels + horizonPanoramaShadeThreadGroupHeight - 1U) /
                                       horizonPanoramaShadeThreadGroupHeight;
    SDL_DispatchGPUCompute(shadePass, shadeGroupsX, shadeGroupsY, 1U);
    SDL_EndGPUComputePass(shadePass);
    return true;
}

inline void recordHorizonPanoramaCompositeDraw(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer, SDL_GPUGraphicsPipeline* compositePipeline,
    const HorizonPanoramaResources& resources, const HorizonPanoramaCacheState& activeCacheState,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms, const glm::vec3& cameraLookUnit,
    SDL_GPUBuffer* visibilityDepthBuffer, bool hasLiveVisibilityDepth) noexcept {
    if (compositePipeline == nullptr) {
        return;
    }
    const bool validDepthBuffer = hasLiveVisibilityDepth && visibilityDepthBuffer != nullptr;
    SDL_GPUBuffer* boundDepthBuffer =
        validDepthBuffer ? visibilityDepthBuffer : resources.fallbackVisibilityDepthBuffer;
    const HorizonPanoramaCompositeUniforms compositeUniforms =
        buildHorizonPanoramaCompositeUniforms(activeCacheState, cameraLookUnit, validDepthBuffer);
    const std::array<SDL_GPUTextureSamplerBinding, 2U> samplerBindings{{
        {resources.radianceAndCoverageTexture, resources.panoramaLinearRepeatClampSampler},
        {resources.radialDistanceTexture, resources.panoramaNearestRepeatClampSampler},
    }};
    SDL_BindGPUGraphicsPipeline(renderPass, compositePipeline);
    SDL_BindGPUFragmentSamplers(renderPass, 0U, samplerBindings.data(),
                                static_cast<std::uint32_t>(samplerBindings.size()));
    SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, &boundDepthBuffer, 1U);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &compositeUniforms, sizeof(compositeUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
    device::drawGpuPrimitives(renderPass, 3U, 1U, 0U, 0U);
}

} // namespace derivean::render::horizonPanorama::detail
