// Cohesion note (337 lines): encodes Layer A 2D shallow-water clipmap passes, #724 Jeschke & Wojtan shoreline
// wavelet passes, and Layer B 3D PBF/MLS-MPM particle-grid passes over Band A Sparse 3D SDF.
#pragma once

#include "unified-fluid/constant/UnifiedFluidConstants.hpp"
#include "unified-fluid/fn/AcquireUnifiedFluidPipelines.hpp"
#include "unified-fluid/schema/UnifiedFluidPassInputs.hpp"
#include "unified-fluid/schema/UnifiedFluidResources.hpp"
#include "unified-fluid/schema/UnifiedFluidSimulationUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>

namespace derivean::render::unifiedFluid::detail {

[[nodiscard]] inline bool recordShallowWaterClipmapStepPasses(
    SDL_GPUCommandBuffer* commandBuffer, const UnifiedFluidPipelineSet& pipelines,
    const UnifiedFluidResources& resources, SDL_GPUSampler* linearClampSampler,
    const terrain::sparseSdf::SparseSdfGridUniforms& sparseSdfGridUniforms, SDL_GPUBuffer* columnContextClipmapBuffer,
    const terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings& mesoBindings,
    const UnifiedFluidSimulationUniforms& simulationUniforms, bool readFromBufferA,
    bool& wroteFinalStateToBufferAOut) noexcept {
    SDL_GPUTexture* const previousState =
        readFromBufferA ? resources.shallowWaterStateTextureA : resources.shallowWaterStateTextureB;
    SDL_GPUTexture* const stagedState =
        readFromBufferA ? resources.shallowWaterStateTextureB : resources.shallowWaterStateTextureA;
    SDL_GPUTexture* const previousFlowPatch =
        readFromBufferA ? resources.shallowWaterFlowPatchTextureA : resources.shallowWaterFlowPatchTextureB;
    SDL_GPUTexture* const stagedFlowPatch =
        readFromBufferA ? resources.shallowWaterFlowPatchTextureB : resources.shallowWaterFlowPatchTextureA;

    SDL_GPUTexture* const mesoWater = mesoBindings.waterSurfaceElevationArray != nullptr
                                          ? mesoBindings.waterSurfaceElevationArray
                                          : resources.fallbackTwoDimensionalArrayTexture;
    SDL_GPUSampler* const mesoSampler =
        mesoBindings.linearClampSampler != nullptr ? mesoBindings.linearClampSampler : linearClampSampler;

    const std::uint32_t groupsX = (unifiedFluidShallowWaterAtlasWidthCells + 7U) / 8U;
    const std::uint32_t groupsY = (unifiedFluidShallowWaterAtlasHeightCells + 7U) / 8U;

    // Pass A1: Initialize / re-anchor shallow-water clipmap cells + apply explicit physical depth injections.
    {
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 4U> writeTextures{{
            {.texture = stagedState, .cycle = false},
            {.texture = resources.shallowWaterBedAndTurbidityTexture, .cycle = false},
            {.texture = resources.shallowWaterRheologyTexture, .cycle = false},
            {.texture = stagedFlowPatch, .cycle = false},
        }};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(
            commandBuffer, writeTextures.data(), static_cast<std::uint32_t>(writeTextures.size()), nullptr, 0U);
        if (pass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(pass, pipelines.shallowWaterInitializePipeline);
        const std::array<SDL_GPUTextureSamplerBinding, 3U> samplers{{
            {previousState, linearClampSampler},
            {previousFlowPatch, linearClampSampler},
            {mesoWater, mesoSampler},
        }};
        SDL_BindGPUComputeSamplers(pass, 0U, samplers.data(), static_cast<std::uint32_t>(samplers.size()));
        SDL_BindGPUComputeStorageBuffers(pass, 0U, &columnContextClipmapBuffer, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &sparseSdfGridUniforms, sizeof(sparseSdfGridUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &mesoBindings.uniforms, sizeof(mesoBindings.uniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 2U, &simulationUniforms, sizeof(simulationUniforms));
        SDL_DispatchGPUCompute(pass, groupsX, groupsY, 1U);
        SDL_EndGPUComputePass(pass);
    }

    // Pass A2: Conservative pipe-model directional outflow fluxes with Bingham-Papanastasiou rheology.
    {
        const SDL_GPUStorageTextureReadWriteBinding writeFlux{.texture = resources.shallowWaterFluxTexture,
                                                              .cycle = false};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, &writeFlux, 1U, nullptr, 0U);
        if (pass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(pass, pipelines.shallowWaterPipeFluxPipeline);
        const std::array<SDL_GPUTexture*, 3U> readTextures{
            stagedState,
            resources.shallowWaterBedAndTurbidityTexture,
            resources.shallowWaterRheologyTexture,
        };
        SDL_BindGPUComputeStorageTextures(pass, 0U, readTextures.data(),
                                          static_cast<std::uint32_t>(readTextures.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &simulationUniforms, sizeof(simulationUniforms));
        SDL_DispatchGPUCompute(pass, groupsX, groupsY, 1U);
        SDL_EndGPUComputePass(pass);
    }

    // Pass A3: Integrate conserved depth/velocity/temperature + 2D<->3D mass exchange + Lagrangian flow patches.
    {
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> writeTextures{{
            {.texture = previousState, .cycle = false},
            {.texture = previousFlowPatch, .cycle = false},
        }};
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> writeBuffers{{
            {.buffer = resources.shallowWaterMassExchangeBuffer, .cycle = false},
            {.buffer = resources.simulationCountersAndIndirectDrawBuffer, .cycle = false},
        }};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(
            commandBuffer, writeTextures.data(), static_cast<std::uint32_t>(writeTextures.size()), writeBuffers.data(),
            static_cast<std::uint32_t>(writeBuffers.size()));
        if (pass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(pass, pipelines.shallowWaterIntegratePipeline);
        const std::array<SDL_GPUTexture*, 4U> readTextures{
            stagedState,
            resources.shallowWaterBedAndTurbidityTexture,
            resources.shallowWaterFluxTexture,
            stagedFlowPatch,
        };
        SDL_BindGPUComputeStorageTextures(pass, 0U, readTextures.data(),
                                          static_cast<std::uint32_t>(readTextures.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &simulationUniforms, sizeof(simulationUniforms));
        SDL_DispatchGPUCompute(pass, groupsX, groupsY, 1U);
        SDL_EndGPUComputePass(pass);
    }

    wroteFinalStateToBufferAOut = readFromBufferA;
    return true;
}

[[nodiscard]] inline bool recordShorelineWaveletPasses(
    SDL_GPUCommandBuffer* commandBuffer, const UnifiedFluidPipelineSet& pipelines,
    const UnifiedFluidResources& resources, SDL_GPUSampler* linearClampSampler,
    const terrain::sparseSdf::SparseSdfGridUniforms& sparseSdfGridUniforms, SDL_GPUBuffer* columnContextClipmapBuffer,
    const terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings& mesoBindings,
    const UnifiedFluidSimulationUniforms& simulationUniforms, bool readFromBufferA,
    bool& wroteFinalWaveletToBufferAOut) noexcept {
    SDL_GPUTexture* const sourceBins03 =
        readFromBufferA ? resources.waveletSpectrumBins03TextureA : resources.waveletSpectrumBins03TextureB;
    SDL_GPUTexture* const destinationBins03 =
        readFromBufferA ? resources.waveletSpectrumBins03TextureB : resources.waveletSpectrumBins03TextureA;
    SDL_GPUTexture* const sourceBins47 =
        readFromBufferA ? resources.waveletSpectrumBins47TextureA : resources.waveletSpectrumBins47TextureB;
    SDL_GPUTexture* const destinationBins47 =
        readFromBufferA ? resources.waveletSpectrumBins47TextureB : resources.waveletSpectrumBins47TextureA;

    SDL_GPUTexture* const mesoWater = mesoBindings.waterSurfaceElevationArray != nullptr
                                          ? mesoBindings.waterSurfaceElevationArray
                                          : resources.fallbackTwoDimensionalArrayTexture;
    SDL_GPUSampler* const mesoSampler =
        mesoBindings.linearClampSampler != nullptr ? mesoBindings.linearClampSampler : linearClampSampler;

    // Pass W1: Update 128x128 8-direction shoreline wavelet amplitude spectrum (Jeschke & Wojtan 2018/2020).
    {
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 3U> writeTextures{{
            {.texture = destinationBins03, .cycle = false},
            {.texture = destinationBins47, .cycle = false},
            {.texture = resources.waveletBathymetryTexture, .cycle = false},
        }};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(
            commandBuffer, writeTextures.data(), static_cast<std::uint32_t>(writeTextures.size()), nullptr, 0U);
        if (pass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(pass, pipelines.waveletSpectrumUpdatePipeline);
        const std::array<SDL_GPUTextureSamplerBinding, 3U> samplers{{
            {sourceBins03, linearClampSampler},
            {sourceBins47, linearClampSampler},
            {mesoWater, mesoSampler},
        }};
        SDL_BindGPUComputeSamplers(pass, 0U, samplers.data(), static_cast<std::uint32_t>(samplers.size()));
        SDL_BindGPUComputeStorageBuffers(pass, 0U, &columnContextClipmapBuffer, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &sparseSdfGridUniforms, sizeof(sparseSdfGridUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &mesoBindings.uniforms, sizeof(mesoBindings.uniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 2U, &simulationUniforms, sizeof(simulationUniforms));
        SDL_DispatchGPUCompute(pass, (unifiedFluidWaveletSpectrumCellsPerSide + 7U) / 8U,
                               (unifiedFluidWaveletSpectrumCellsPerSide + 7U) / 8U, 1U);
        SDL_EndGPUComputePass(pass);
    }

    // Pass W2: Reconstruct 256x256 shoreline wavelet elevation, analytical slopes, and depth-limited surf breaking.
    {
        const SDL_GPUStorageTextureReadWriteBinding writeField{.texture = resources.waveletResolvedFieldTexture,
                                                               .cycle = false};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, &writeField, 1U, nullptr, 0U);
        if (pass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(pass, pipelines.waveletFieldReconstructPipeline);
        const std::array<SDL_GPUTextureSamplerBinding, 3U> samplers{{
            {destinationBins03, linearClampSampler},
            {destinationBins47, linearClampSampler},
            {resources.waveletBathymetryTexture, linearClampSampler},
        }};
        SDL_BindGPUComputeSamplers(pass, 0U, samplers.data(), static_cast<std::uint32_t>(samplers.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &simulationUniforms, sizeof(simulationUniforms));
        SDL_DispatchGPUCompute(pass, (unifiedFluidWaveletFieldCellsPerSide + 7U) / 8U,
                               (unifiedFluidWaveletFieldCellsPerSide + 7U) / 8U, 1U);
        SDL_EndGPUComputePass(pass);
    }

    wroteFinalWaveletToBufferAOut = !readFromBufferA;
    return true;
}

[[nodiscard]] inline bool recordClearFluidParticleGridAndCountersPass(
    SDL_GPUCommandBuffer* commandBuffer, const UnifiedFluidPipelineSet& pipelines,
    const UnifiedFluidResources& resources, const UnifiedFluidSimulationUniforms& simulationUniforms) noexcept {
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 5U> writeBuffers{{
        {.buffer = resources.particleGridFixedPointBuffer, .cycle = false},
        {.buffer = resources.particleGridVelocityVorticityBuffer, .cycle = false},
        {.buffer = resources.simulationCountersAndIndirectDrawBuffer, .cycle = false},
        {.buffer = resources.particlePoolBuffer, .cycle = false},
        {.buffer = resources.shallowWaterMassExchangeBuffer, .cycle = false},
    }};
    SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBuffers.data(),
                                                       static_cast<std::uint32_t>(writeBuffers.size()));
    if (pass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(pass, pipelines.clearParticleGridPipeline);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &simulationUniforms, sizeof(simulationUniforms));
    SDL_DispatchGPUCompute(pass, (unifiedFluidGridTotalNodeCount + 63U) / 64U, 1U, 1U);
    SDL_EndGPUComputePass(pass);
    return true;
}

[[nodiscard]] inline bool recordThreeDimensionalParticleGridStepPasses(
    SDL_GPUCommandBuffer* commandBuffer, const UnifiedFluidPipelineSet& pipelines,
    const UnifiedFluidResources& resources, SDL_GPUSampler* linearClampSampler,
    const terrain::sparseSdf::SparseSdfGridUniforms& sparseSdfGridUniforms, SDL_GPUBuffer* columnContextClipmapBuffer,
    SDL_GPUTexture* sparseSdfBrickAtlasTexture, SDL_GPUTexture* sparseSdfIndirectionClipmapTexture,
    SDL_GPUTexture* activeShallowWaterStateTexture, const UnifiedFluidSimulationUniforms& simulationUniforms) noexcept {
    SDL_GPUTexture* const brickAtlas =
        sparseSdfBrickAtlasTexture != nullptr ? sparseSdfBrickAtlasTexture : resources.fallbackThreeDimensionalTexture;
    SDL_GPUTexture* const indirection = sparseSdfIndirectionClipmapTexture != nullptr
                                            ? sparseSdfIndirectionClipmapTexture
                                            : resources.fallbackThreeDimensionalUintTexture;

    // Pass B1: Emit 3D particles conservatively from Ring 0 supercritical/brink cells + explicit impulse injections.
    {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> writeBuffers{{
            {.buffer = resources.particlePoolBuffer, .cycle = false},
            {.buffer = resources.shallowWaterMassExchangeBuffer, .cycle = false},
            {.buffer = resources.simulationCountersAndIndirectDrawBuffer, .cycle = false},
        }};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBuffers.data(),
                                                           static_cast<std::uint32_t>(writeBuffers.size()));
        if (pass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(pass, pipelines.emitParticlesPipeline);
        const std::array<SDL_GPUTexture*, 3U> readTextures{
            activeShallowWaterStateTexture,
            resources.shallowWaterBedAndTurbidityTexture,
            resources.shallowWaterRheologyTexture,
        };
        SDL_BindGPUComputeStorageTextures(pass, 0U, readTextures.data(),
                                          static_cast<std::uint32_t>(readTextures.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &simulationUniforms, sizeof(simulationUniforms));
        SDL_DispatchGPUCompute(pass, (unifiedFluidShallowWaterRingCellsPerSide + 7U) / 8U,
                               (unifiedFluidShallowWaterRingCellsPerSide + 7U) / 8U, 1U);
        SDL_EndGPUComputePass(pass);
    }

    // Pass B2: MLS-MPM P2G quadratic B-spline momentum & stress scatter.
    {
        const SDL_GPUStorageBufferReadWriteBinding writeGrid{.buffer = resources.particleGridFixedPointBuffer,
                                                             .cycle = false};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &writeGrid, 1U);
        if (pass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(pass, pipelines.particleToGridPipeline);
        SDL_BindGPUComputeStorageBuffers(pass, 0U, &resources.particlePoolBuffer, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &simulationUniforms, sizeof(simulationUniforms));
        SDL_DispatchGPUCompute(pass, (unifiedFluidParticleCapacity + 63U) / 64U, 1U, 1U);
        SDL_EndGPUComputePass(pass);
    }

    // Pass B3: Eulerian grid velocity normalization + gravity + 1-step Sparse 3D SDF boundary enforcement.
    {
        const SDL_GPUStorageBufferReadWriteBinding writeVelocity{
            .buffer = resources.particleGridVelocityVorticityBuffer, .cycle = false};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &writeVelocity, 1U);
        if (pass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(pass, pipelines.updateParticleGridPipeline);
        const SDL_GPUTextureSamplerBinding atlasSampler{brickAtlas, linearClampSampler};
        SDL_BindGPUComputeSamplers(pass, 0U, &atlasSampler, 1U);
        SDL_BindGPUComputeStorageTextures(pass, 0U, &indirection, 1U);
        const std::array<SDL_GPUBuffer*, 2U> readBuffers{
            columnContextClipmapBuffer,
            resources.particleGridFixedPointBuffer,
        };
        SDL_BindGPUComputeStorageBuffers(pass, 0U, readBuffers.data(), static_cast<std::uint32_t>(readBuffers.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &sparseSdfGridUniforms, sizeof(sparseSdfGridUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &simulationUniforms, sizeof(simulationUniforms));
        SDL_DispatchGPUCompute(pass, unifiedFluidGridDimensionEast / 4U, unifiedFluidGridDimensionUp / 4U,
                               unifiedFluidGridDimensionSouth / 4U);
        SDL_EndGPUComputePass(pass);
    }

    // Pass B4: G2P gather + XSPH/Bingham rheology + vorticity confinement + 1-step Sparse SDF collision + 3D->2D
    // absorb.
    {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 4U> writeBuffers{{
            {.buffer = resources.particlePoolBuffer, .cycle = false},
            {.buffer = resources.activeParticleIndicesBuffer, .cycle = false},
            {.buffer = resources.shallowWaterMassExchangeBuffer, .cycle = false},
            {.buffer = resources.simulationCountersAndIndirectDrawBuffer, .cycle = false},
        }};
        SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBuffers.data(),
                                                           static_cast<std::uint32_t>(writeBuffers.size()));
        if (pass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(pass, pipelines.gridToParticleCollidePipeline);
        const SDL_GPUTextureSamplerBinding atlasSampler{brickAtlas, linearClampSampler};
        SDL_BindGPUComputeSamplers(pass, 0U, &atlasSampler, 1U);
        const std::array<SDL_GPUTexture*, 3U> readTextures{
            indirection,
            activeShallowWaterStateTexture,
            resources.shallowWaterBedAndTurbidityTexture,
        };
        SDL_BindGPUComputeStorageTextures(pass, 0U, readTextures.data(),
                                          static_cast<std::uint32_t>(readTextures.size()));
        const std::array<SDL_GPUBuffer*, 2U> readBuffers{
            columnContextClipmapBuffer,
            resources.particleGridVelocityVorticityBuffer,
        };
        SDL_BindGPUComputeStorageBuffers(pass, 0U, readBuffers.data(), static_cast<std::uint32_t>(readBuffers.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &sparseSdfGridUniforms, sizeof(sparseSdfGridUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &simulationUniforms, sizeof(simulationUniforms));
        SDL_DispatchGPUCompute(pass, (unifiedFluidParticleCapacity + 63U) / 64U, 1U, 1U);
        SDL_EndGPUComputePass(pass);
    }

    return true;
}

} // namespace derivean::render::unifiedFluid::detail
