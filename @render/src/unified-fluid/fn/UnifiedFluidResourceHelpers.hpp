// Cohesion note (346 lines): single owner for allocation, resizing, clearing, and teardown of all GPU textures and
// buffers used by UnifiedFluidPipelineRenderer (#789 Layer A/B/C, #724 wavelets, #730 caustics & underwater optics).
#pragma once

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "gpu-meshlets/fn/GpuTerrainMeshletBufferResources.hpp"
#include "unified-fluid/constant/UnifiedFluidConstants.hpp"
#include "unified-fluid/schema/UnifiedFluidParticle.hpp"
#include "unified-fluid/schema/UnifiedFluidParticleGridNode.hpp"
#include "unified-fluid/schema/UnifiedFluidResources.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <glm/vec4.hpp>

namespace derivean::render::unifiedFluid {

inline void releaseUnifiedFluidNarrowRangeResources(SDL_GPUDevice* device,
                                                    UnifiedFluidResources& resourcesInOut) noexcept {
    if (device != nullptr) {
        device::releaseTextureIfValid(device, resourcesInOut.narrowRangeRawLinearDepthTexture);
        device::releaseTextureIfValid(device, resourcesInOut.narrowRangeHorizontalDepthTexture);
        device::releaseTextureIfValid(device, resourcesInOut.narrowRangeFilteredDepthTexture);
        device::releaseTextureIfValid(device, resourcesInOut.narrowRangeParticleMaterialTexture);
        device::releaseTextureIfValid(device, resourcesInOut.narrowRangeParticleThicknessTexture);
        device::releaseTextureIfValid(device, resourcesInOut.narrowRangeDepthStencilTexture);
    }
    resourcesInOut.narrowRangeBackingWidthPixels = 0U;
    resourcesInOut.narrowRangeBackingHeightPixels = 0U;
    resourcesInOut.allocatedNarrowRangeGpuBytes = 0U;
}

inline void releaseUnifiedFluidResources(SDL_GPUDevice* device, UnifiedFluidResources& resourcesInOut) noexcept {
    releaseUnifiedFluidNarrowRangeResources(device, resourcesInOut);
    if (device != nullptr) {
        device::releaseTextureIfValid(device, resourcesInOut.shallowWaterStateTextureA);
        device::releaseTextureIfValid(device, resourcesInOut.shallowWaterStateTextureB);
        device::releaseTextureIfValid(device, resourcesInOut.shallowWaterBedAndTurbidityTexture);
        device::releaseTextureIfValid(device, resourcesInOut.shallowWaterRheologyTexture);
        device::releaseTextureIfValid(device, resourcesInOut.shallowWaterFluxTexture);
        device::releaseTextureIfValid(device, resourcesInOut.shallowWaterFlowPatchTextureA);
        device::releaseTextureIfValid(device, resourcesInOut.shallowWaterFlowPatchTextureB);
        gpuMeshlets::releaseGpuBufferIfValid(device, resourcesInOut.shallowWaterMassExchangeBuffer);

        device::releaseTextureIfValid(device, resourcesInOut.waveletSpectrumBins03TextureA);
        device::releaseTextureIfValid(device, resourcesInOut.waveletSpectrumBins03TextureB);
        device::releaseTextureIfValid(device, resourcesInOut.waveletSpectrumBins47TextureA);
        device::releaseTextureIfValid(device, resourcesInOut.waveletSpectrumBins47TextureB);
        device::releaseTextureIfValid(device, resourcesInOut.waveletBathymetryTexture);
        device::releaseTextureIfValid(device, resourcesInOut.waveletResolvedFieldTexture);

        gpuMeshlets::releaseGpuBufferIfValid(device, resourcesInOut.particlePoolBuffer);
        gpuMeshlets::releaseGpuBufferIfValid(device, resourcesInOut.activeParticleIndicesBuffer);
        gpuMeshlets::releaseGpuBufferIfValid(device, resourcesInOut.particleGridFixedPointBuffer);
        gpuMeshlets::releaseGpuBufferIfValid(device, resourcesInOut.particleGridVelocityVorticityBuffer);
        gpuMeshlets::releaseGpuBufferIfValid(device, resourcesInOut.simulationCountersAndIndirectDrawBuffer);

        device::releaseTextureIfValid(device, resourcesInOut.fallbackFloatFourTexture2d);
        device::releaseTextureIfValid(device, resourcesInOut.fallbackHalfFourTexture2d);
        device::releaseTextureIfValid(device, resourcesInOut.fallbackHalfSingleTexture2d);
        device::releaseTextureIfValid(device, resourcesInOut.fallbackThreeDimensionalTexture);
        device::releaseTextureIfValid(device, resourcesInOut.fallbackThreeDimensionalUintTexture);
        device::releaseTextureIfValid(device, resourcesInOut.fallbackTwoDimensionalArrayTexture);
    }
    resourcesInOut = {};
}

[[nodiscard]] inline bool createUnifiedFluidSimulationResources(SDL_GPUDevice* device,
                                                                UnifiedFluidResources& resourcesOut) noexcept {
    if (device == nullptr) {
        return false;
    }

    const auto createComputeTexture2d = [&](std::uint32_t width, std::uint32_t height,
                                            SDL_GPUTextureFormat format) noexcept {
        constexpr SDL_GPUTextureUsageFlags usage = SDL_GPU_TEXTUREUSAGE_SAMPLER |
                                                   SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ |
                                                   SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
        return device::createTexture2d(device, width, height, format, usage);
    };
    const auto createBuffer = [&](SDL_GPUBufferUsageFlags usage, std::uint32_t byteSize) noexcept {
        const SDL_GPUBufferCreateInfo createInformation{usage, byteSize, 0U};
        return SDL_CreateGPUBuffer(device, &createInformation);
    };

    // Layer A: 3-ring 768x256 shallow-water clipmap.
    resourcesOut.shallowWaterStateTextureA =
        createComputeTexture2d(unifiedFluidShallowWaterAtlasWidthCells, unifiedFluidShallowWaterAtlasHeightCells,
                               unifiedFluidShallowWaterStateFormat);
    resourcesOut.shallowWaterStateTextureB =
        createComputeTexture2d(unifiedFluidShallowWaterAtlasWidthCells, unifiedFluidShallowWaterAtlasHeightCells,
                               unifiedFluidShallowWaterStateFormat);
    resourcesOut.shallowWaterBedAndTurbidityTexture =
        createComputeTexture2d(unifiedFluidShallowWaterAtlasWidthCells, unifiedFluidShallowWaterAtlasHeightCells,
                               unifiedFluidShallowWaterStateFormat);
    resourcesOut.shallowWaterRheologyTexture = createComputeTexture2d(
        unifiedFluidShallowWaterAtlasWidthCells, unifiedFluidShallowWaterAtlasHeightCells, unifiedFluidHalfFourFormat);
    resourcesOut.shallowWaterFluxTexture =
        createComputeTexture2d(unifiedFluidShallowWaterAtlasWidthCells, unifiedFluidShallowWaterAtlasHeightCells,
                               unifiedFluidShallowWaterStateFormat);
    resourcesOut.shallowWaterFlowPatchTextureA = createComputeTexture2d(
        unifiedFluidShallowWaterAtlasWidthCells, unifiedFluidShallowWaterAtlasHeightCells, unifiedFluidHalfFourFormat);
    resourcesOut.shallowWaterFlowPatchTextureB = createComputeTexture2d(
        unifiedFluidShallowWaterAtlasWidthCells, unifiedFluidShallowWaterAtlasHeightCells, unifiedFluidHalfFourFormat);

    constexpr std::uint32_t massExchangeBytes = unifiedFluidShallowWaterRingCellsPerSide *
                                                unifiedFluidShallowWaterRingCellsPerSide *
                                                static_cast<std::uint32_t>(sizeof(std::int32_t));
    resourcesOut.shallowWaterMassExchangeBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, massExchangeBytes);

    // #724 Shoreline Water Surface Wavelets.
    resourcesOut.waveletSpectrumBins03TextureA = createComputeTexture2d(
        unifiedFluidWaveletSpectrumCellsPerSide, unifiedFluidWaveletSpectrumCellsPerSide, unifiedFluidHalfFourFormat);
    resourcesOut.waveletSpectrumBins03TextureB = createComputeTexture2d(
        unifiedFluidWaveletSpectrumCellsPerSide, unifiedFluidWaveletSpectrumCellsPerSide, unifiedFluidHalfFourFormat);
    resourcesOut.waveletSpectrumBins47TextureA = createComputeTexture2d(
        unifiedFluidWaveletSpectrumCellsPerSide, unifiedFluidWaveletSpectrumCellsPerSide, unifiedFluidHalfFourFormat);
    resourcesOut.waveletSpectrumBins47TextureB = createComputeTexture2d(
        unifiedFluidWaveletSpectrumCellsPerSide, unifiedFluidWaveletSpectrumCellsPerSide, unifiedFluidHalfFourFormat);
    resourcesOut.waveletBathymetryTexture = createComputeTexture2d(
        unifiedFluidWaveletSpectrumCellsPerSide, unifiedFluidWaveletSpectrumCellsPerSide, unifiedFluidHalfFourFormat);
    resourcesOut.waveletResolvedFieldTexture = createComputeTexture2d(
        unifiedFluidWaveletFieldCellsPerSide, unifiedFluidWaveletFieldCellsPerSide, unifiedFluidHalfFourFormat);

    // Layer B: 131,072 particles + 64x32x64 Eulerian MLS-MPM grid + counters/indirect draw args.
    constexpr std::uint32_t particlePoolBytes =
        unifiedFluidParticleCapacity * static_cast<std::uint32_t>(sizeof(GpuFluidParticle));
    constexpr std::uint32_t activeIndicesBytes =
        unifiedFluidParticleCapacity * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    constexpr std::uint32_t fixedPointGridBytes =
        unifiedFluidGridTotalNodeCount * static_cast<std::uint32_t>(sizeof(GpuFluidParticleGridNode));
    constexpr std::uint32_t gridVelocityBytes =
        unifiedFluidGridTotalNodeCount * static_cast<std::uint32_t>(sizeof(glm::vec4));

    constexpr SDL_GPUBufferUsageFlags computeAndGraphicsReadWriteUsage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                                                                         SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                                                                         SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
    resourcesOut.particlePoolBuffer = createBuffer(computeAndGraphicsReadWriteUsage, particlePoolBytes);
    resourcesOut.activeParticleIndicesBuffer = createBuffer(computeAndGraphicsReadWriteUsage, activeIndicesBytes);
    resourcesOut.particleGridFixedPointBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, fixedPointGridBytes);
    resourcesOut.particleGridVelocityVorticityBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, gridVelocityBytes);
    resourcesOut.simulationCountersAndIndirectDrawBuffer =
        createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                         SDL_GPU_BUFFERUSAGE_INDIRECT,
                     unifiedFluidCounterBufferByteSize);

    // 1x1 fallback textures (zeroed before first use).
    constexpr SDL_GPUTextureUsageFlags fallbackUsage2d =
        SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    resourcesOut.fallbackFloatFourTexture2d =
        device::createTexture2d(device, 1U, 1U, unifiedFluidShallowWaterStateFormat, fallbackUsage2d);
    resourcesOut.fallbackHalfFourTexture2d =
        device::createTexture2d(device, 1U, 1U, unifiedFluidHalfFourFormat, fallbackUsage2d);
    resourcesOut.fallbackHalfSingleTexture2d =
        device::createTexture2d(device, 1U, 1U, unifiedFluidHalfSingleFormat, fallbackUsage2d);

    const SDL_GPUTextureCreateInfo fallbackThreeDimensionalInformation{
        .type = SDL_GPU_TEXTURETYPE_3D,
        .format = SDL_GPU_TEXTUREFORMAT_R16_FLOAT,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = 1U,
        .height = 1U,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    resourcesOut.fallbackThreeDimensionalTexture = SDL_CreateGPUTexture(device, &fallbackThreeDimensionalInformation);

    const SDL_GPUTextureCreateInfo fallbackThreeDimensionalUintInformation{
        .type = SDL_GPU_TEXTURETYPE_3D,
        .format = SDL_GPU_TEXTUREFORMAT_R32_UINT,
        .usage = SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ,
        .width = 1U,
        .height = 1U,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    resourcesOut.fallbackThreeDimensionalUintTexture =
        SDL_CreateGPUTexture(device, &fallbackThreeDimensionalUintInformation);

    const SDL_GPUTextureCreateInfo fallbackArrayInformation{
        .type = SDL_GPU_TEXTURETYPE_2D_ARRAY,
        .format = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = 1U,
        .height = 1U,
        .layer_count_or_depth = 4U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    resourcesOut.fallbackTwoDimensionalArrayTexture = SDL_CreateGPUTexture(device, &fallbackArrayInformation);

    if (!resourcesOut.hasSimulationResourcesComplete()) {
        releaseUnifiedFluidResources(device, resourcesOut);
        return false;
    }

    const std::size_t shallowWaterCells =
        static_cast<std::size_t>(unifiedFluidShallowWaterAtlasWidthCells) * unifiedFluidShallowWaterAtlasHeightCells;
    const std::size_t waveletSpectrumCells =
        static_cast<std::size_t>(unifiedFluidWaveletSpectrumCellsPerSide) * unifiedFluidWaveletSpectrumCellsPerSide;
    const std::size_t waveletFieldCells =
        static_cast<std::size_t>(unifiedFluidWaveletFieldCellsPerSide) * unifiedFluidWaveletFieldCellsPerSide;
    resourcesOut.allocatedSimulationGpuBytes =
        shallowWaterCells * (4ULL * 16ULL + 3ULL * 8ULL) + static_cast<std::size_t>(massExchangeBytes) +
        waveletSpectrumCells * (5ULL * 8ULL) + waveletFieldCells * 8ULL + static_cast<std::size_t>(particlePoolBytes) +
        static_cast<std::size_t>(activeIndicesBytes) + static_cast<std::size_t>(fixedPointGridBytes) +
        static_cast<std::size_t>(gridVelocityBytes) + static_cast<std::size_t>(unifiedFluidCounterBufferByteSize);
    return true;
}

[[nodiscard]] inline bool ensureUnifiedFluidNarrowRangeResources(SDL_GPUDevice* device,
                                                                 std::uint32_t backingWidthPixels,
                                                                 std::uint32_t backingHeightPixels,
                                                                 UnifiedFluidResources& resourcesInOut) noexcept {
    if (device == nullptr || backingWidthPixels == 0U || backingHeightPixels == 0U) {
        return false;
    }
    if (resourcesInOut.hasNarrowRangeResourcesComplete(backingWidthPixels, backingHeightPixels)) {
        return true;
    }
    releaseUnifiedFluidNarrowRangeResources(device, resourcesInOut);

    constexpr SDL_GPUTextureUsageFlags splatRenderAndComputeReadUsage =
        SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ;
    constexpr SDL_GPUTextureUsageFlags filterComputeUsage = SDL_GPU_TEXTUREUSAGE_SAMPLER |
                                                            SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_READ |
                                                            SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    constexpr SDL_GPUTextureUsageFlags splatColorOnlyUsage =
        SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    constexpr SDL_GPUTextureUsageFlags depthStencilUsage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;

    resourcesInOut.narrowRangeRawLinearDepthTexture = device::createTexture2d(
        device, backingWidthPixels, backingHeightPixels, unifiedFluidSingleFloatFormat, splatRenderAndComputeReadUsage);
    resourcesInOut.narrowRangeHorizontalDepthTexture = device::createTexture2d(
        device, backingWidthPixels, backingHeightPixels, unifiedFluidSingleFloatFormat, filterComputeUsage);
    resourcesInOut.narrowRangeFilteredDepthTexture = device::createTexture2d(
        device, backingWidthPixels, backingHeightPixels, unifiedFluidSingleFloatFormat, filterComputeUsage);
    resourcesInOut.narrowRangeParticleMaterialTexture = device::createTexture2d(
        device, backingWidthPixels, backingHeightPixels, unifiedFluidHalfFourFormat, splatColorOnlyUsage);
    resourcesInOut.narrowRangeParticleThicknessTexture = device::createTexture2d(
        device, backingWidthPixels, backingHeightPixels, unifiedFluidHalfSingleFormat, splatColorOnlyUsage);
    resourcesInOut.narrowRangeDepthStencilTexture = device::createTexture2d(
        device, backingWidthPixels, backingHeightPixels, unifiedFluidDepthFormat, depthStencilUsage);

    resourcesInOut.narrowRangeBackingWidthPixels = backingWidthPixels;
    resourcesInOut.narrowRangeBackingHeightPixels = backingHeightPixels;
    if (!resourcesInOut.hasNarrowRangeResourcesComplete(backingWidthPixels, backingHeightPixels)) {
        releaseUnifiedFluidNarrowRangeResources(device, resourcesInOut);
        return false;
    }
    const std::size_t pixelCount =
        static_cast<std::size_t>(backingWidthPixels) * static_cast<std::size_t>(backingHeightPixels);
    resourcesInOut.allocatedNarrowRangeGpuBytes = pixelCount * (4ULL + 4ULL + 4ULL + 8ULL + 2ULL + 4ULL);
    return true;
}

[[nodiscard]] inline bool clearUnifiedFluidFallbackTextures(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                                                            const UnifiedFluidResources& resources) noexcept {
    if (device == nullptr || commandBuffer == nullptr) {
        return false;
    }
    const bool clearedTwoDimensional =
        device::clearSinglePixelFallbackTexture(commandBuffer, resources.fallbackFloatFourTexture2d, 0.0f) &&
        device::clearSinglePixelFallbackTexture(commandBuffer, resources.fallbackHalfFourTexture2d, 0.0f) &&
        device::clearSinglePixelFallbackTexture(commandBuffer, resources.fallbackHalfSingleTexture2d, 0.0f);
    if (!clearedTwoDimensional) {
        return false;
    }
    // Upload deterministic zero texels to the 1x1x1 3D and 1x1x4 2D-array fallback textures (preventing undefined VRAM
    // reads on D3D12/Vulkan when Band A Sparse SDF or Live Meso Tile Pool is inactive).
    constexpr std::uint32_t zeroBufferBytes = 32U;
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, zeroBufferBytes, 0U};
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(device, &transferInformation);
    if (transferBuffer == nullptr) {
        return false;
    }
    void* mappedPointer = SDL_MapGPUTransferBuffer(device, transferBuffer, false);
    if (mappedPointer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    std::memset(mappedPointer, 0, zeroBufferBytes);
    SDL_UnmapGPUTransferBuffer(device, transferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    const SDL_GPUTextureTransferInfo zeroSource{
        .transfer_buffer = transferBuffer,
        .offset = 0U,
        .pixels_per_row = 1U,
        .rows_per_layer = 1U,
    };
    const SDL_GPUTextureRegion threeDimensionalRegion{
        .texture = resources.fallbackThreeDimensionalTexture,
        .mip_level = 0U,
        .layer = 0U,
        .x = 0U,
        .y = 0U,
        .z = 0U,
        .w = 1U,
        .h = 1U,
        .d = 1U,
    };
    SDL_UploadToGPUTexture(copyPass, &zeroSource, &threeDimensionalRegion, false);
    const SDL_GPUTextureRegion threeDimensionalUintRegion{
        .texture = resources.fallbackThreeDimensionalUintTexture,
        .mip_level = 0U,
        .layer = 0U,
        .x = 0U,
        .y = 0U,
        .z = 0U,
        .w = 1U,
        .h = 1U,
        .d = 1U,
    };
    SDL_UploadToGPUTexture(copyPass, &zeroSource, &threeDimensionalUintRegion, false);
    for (std::uint32_t layerIndex = 0U; layerIndex < 4U; ++layerIndex) {
        const SDL_GPUTextureRegion arraySliceRegion{
            .texture = resources.fallbackTwoDimensionalArrayTexture,
            .mip_level = 0U,
            .layer = layerIndex,
            .x = 0U,
            .y = 0U,
            .z = 0U,
            .w = 1U,
            .h = 1U,
            .d = 1U,
        };
        SDL_UploadToGPUTexture(copyPass, &zeroSource, &arraySliceRegion, false);
    }
    SDL_EndGPUCopyPass(copyPass);
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    return true;
}

} // namespace derivean::render::unifiedFluid
