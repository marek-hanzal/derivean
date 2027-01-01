// Cohesive GPU compute pass & async 64x64 readback recording (371 lines; single owner for LiveMesoSurfaceTilePool
// GPU command encoding and generation-checked SDL_GPUFence harvest): 128x128 seed upload, GPU Catmull-Rom upsample,
// 11-operator MesoSurfaceEvolutionPipeline bake, 2048x2048 / 1024x1024 / 64x64 slot finalization, and clipmap apply.
#include "meso-evolution/service/LiveMesoSurfaceTilePool.hpp"

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"

#include <algorithm>
#include <array>
#include <cstring>

namespace derivean::terrain::meso_evolution {

bool LiveMesoSurfaceTilePool::uploadAndBakeTileIntoSlot(SDL_GPUCommandBuffer* commandBuffer, std::uint32_t slotIndex,
                                                        const PlanetaryMesoSeedGrid& seedGrid,
                                                        const MesoEvolutionRecipe& recipe) {
    if (commandBuffer == nullptr || slotIndex >= liveMesoTileSlotCount || !planetaryResourcesAllocated_) {
        return false;
    }

    // 1. Upload 128x128 CPU planetary seed elevation & seed material hints into GPU staging textures.
    void* mapped = SDL_MapGPUTransferBuffer(gpuDevice_, seedUploadTransferBuffer_, true);
    if (mapped == nullptr) {
        return false;
    }
    auto* mappedBytes = static_cast<std::byte*>(mapped);
    std::memcpy(mappedBytes, seedGrid.biasedElevationMeters.data(), liveMesoSeedElevationUploadBytes);
    std::memcpy(mappedBytes + liveMesoSeedElevationUploadBytes, seedGrid.packedSeedMasksRgba8.data(),
                liveMesoSeedMasksUploadBytes);
    SDL_UnmapGPUTransferBuffer(gpuDevice_, seedUploadTransferBuffer_);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTextureTransferInfo elevationSource{
        .transfer_buffer = seedUploadTransferBuffer_,
        .offset = 0U,
        .pixels_per_row = liveMesoSeedGridDimension,
        .rows_per_layer = liveMesoSeedGridDimension,
    };
    const SDL_GPUTextureTransferInfo masksSource{
        .transfer_buffer = seedUploadTransferBuffer_,
        .offset = liveMesoSeedElevationUploadBytes,
        .pixels_per_row = liveMesoSeedGridDimension,
        .rows_per_layer = liveMesoSeedGridDimension,
    };
    const SDL_GPUTextureRegion elevationDestination{
        .texture = seedElevation128Texture_,
        .mip_level = 0U,
        .layer = 0U,
        .x = 0U,
        .y = 0U,
        .z = 0U,
        .w = liveMesoSeedGridDimension,
        .h = liveMesoSeedGridDimension,
        .d = 1U,
    };
    const SDL_GPUTextureRegion masksDestination{
        .texture = seedMasks128Texture_,
        .mip_level = 0U,
        .layer = 0U,
        .x = 0U,
        .y = 0U,
        .z = 0U,
        .w = liveMesoSeedGridDimension,
        .h = liveMesoSeedGridDimension,
        .d = 1U,
    };
    SDL_UploadToGPUTexture(copyPass, &elevationSource, &elevationDestination, true);
    SDL_UploadToGPUTexture(copyPass, &masksSource, &masksDestination, true);
    SDL_EndGPUCopyPass(copyPass);

    // 2. Bicubic Catmull-Rom upsample 128x128 -> 2048x2048 external seed textures on GPU.
    {
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> upsampleTargets{{
            {.texture = upsampledSeedElevationTexture_, .mip_level = 0U, .layer = 0U, .cycle = true},
            {.texture = upsampledSeedMasksTexture_, .mip_level = 0U, .layer = 0U, .cycle = true},
        }};
        SDL_GPUComputePass* upsamplePass = SDL_BeginGPUComputePass(
            commandBuffer, upsampleTargets.data(), static_cast<Uint32>(upsampleTargets.size()), nullptr, 0U);
        if (upsamplePass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(upsamplePass, upsampleSeedPipeline_);
        const std::array<SDL_GPUTextureSamplerBinding, 2U> upsampleSamplers{{
            {.texture = seedElevation128Texture_, .sampler = nearestClampSampler_},
            {.texture = seedMasks128Texture_, .sampler = nearestClampSampler_},
        }};
        SDL_BindGPUComputeSamplers(upsamplePass, 0U, upsampleSamplers.data(),
                                   static_cast<Uint32>(upsampleSamplers.size()));
        const MesoSeedUpsampleUniforms upsampleUniforms{
            .dimensionsAndFlags = {liveMesoElevationDimension, liveMesoSeedGridDimension, 0U, 0U},
            .domainAndSeedSpans = {liveMesoTileTotalSpanMeters, liveMesoSeedGridSpanMeters,
                                   liveMesoSeedGridSpacingMeters, 0.0F},
        };
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &upsampleUniforms, sizeof(upsampleUniforms));
        constexpr std::uint32_t groups2048 = liveMesoElevationDimension / 8U;
        SDL_DispatchGPUCompute(upsamplePass, groups2048, groups2048, 1U);
        SDL_EndGPUComputePass(upsamplePass);
    }

    // 3. Execute the 11-operator MesoSurfaceEvolutionPipeline with world-locked planetary external seed.
    if (!evolutionPipeline_.recordEvolutionBake(commandBuffer, recipe, upsampledSeedElevationTexture_,
                                                upsampledSeedMasksTexture_)) {
        return false;
    }
    const MesoEvolutionOutputs evolved = evolutionPipeline_.outputs();

    // 4. Finalize slot layer: remove +12,000 m bias into 2048x2048 elevationMetersArray[slot], write pure Meso delta
    //    (evolved - upsampledSeed) into elevationDeltaMetersArray[slot], 2x2 box-filter water & 3 physical masks into
    //    1024x1024 arrays[slot], and write 64x64 delta/height envelope for async CPU readback.
    const std::array<SDL_GPUTextureSamplerBinding, 6U> finalizeSamplers{{
        {.texture = evolved.elevationMetersTexture, .sampler = nearestClampSampler_},
        {.texture = evolved.waterSurfaceElevationTexture, .sampler = nearestClampSampler_},
        {.texture = evolved.primaryPhysicalMasksTexture, .sampler = nearestClampSampler_},
        {.texture = evolved.secondaryPhysicalMasksTexture, .sampler = nearestClampSampler_},
        {.texture = evolved.tertiaryPhysicalMasksTexture, .sampler = nearestClampSampler_},
        {.texture = upsampledSeedElevationTexture_, .sampler = nearestClampSampler_},
    }};
    const std::array<SDL_GPUStorageTextureReadWriteBinding, 6U> finalizeTextureTargets{{
        {.texture = elevationMetersArray_, .mip_level = 0U, .layer = slotIndex, .cycle = false},
        {.texture = elevationDeltaMetersArray_, .mip_level = 0U, .layer = slotIndex, .cycle = false},
        {.texture = waterSurfaceElevationArray_, .mip_level = 0U, .layer = slotIndex, .cycle = false},
        {.texture = primaryPhysicalMasksArray_, .mip_level = 0U, .layer = slotIndex, .cycle = false},
        {.texture = secondaryPhysicalMasksArray_, .mip_level = 0U, .layer = slotIndex, .cycle = false},
        {.texture = tertiaryPhysicalMasksArray_, .mip_level = 0U, .layer = slotIndex, .cycle = false},
    }};
    const SDL_GPUStorageBufferReadWriteBinding finalizeBufferTarget{
        .buffer = slots_[slotIndex].readbackGpuBuffer,
        .cycle = true,
    };

    const float standingWaterFlag = (recipe.standingWaterDatumMeters > 1.0F) ? 1.0F : 0.0F;
    const auto dispatchFinalizeMode = [&](std::uint32_t passMode, std::uint32_t destinationDimension) noexcept -> bool {
        SDL_GPUComputePass* finalizePass =
            SDL_BeginGPUComputePass(commandBuffer, finalizeTextureTargets.data(),
                                    static_cast<Uint32>(finalizeTextureTargets.size()), &finalizeBufferTarget, 1U);
        if (finalizePass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(finalizePass, finalizeSlotPipeline_);
        SDL_BindGPUComputeSamplers(finalizePass, 0U, finalizeSamplers.data(),
                                   static_cast<Uint32>(finalizeSamplers.size()));
        const MesoTileSlotFinalizeUniforms uniforms{
            .modeAndDimensions = {passMode, destinationDimension, liveMesoElevationDimension, slotIndex},
            .elevationBiasAndFlags = {planetaryMesoElevationBiasMeters, standingWaterFlag, 0.0F, 0.0F},
        };
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
        const std::uint32_t groupCount = (destinationDimension + 7U) / 8U;
        SDL_DispatchGPUCompute(finalizePass, groupCount, groupCount, 1U);
        SDL_EndGPUComputePass(finalizePass);
        return true;
    };

    return dispatchFinalizeMode(0U, liveMesoElevationDimension) && dispatchFinalizeMode(1U, liveMesoMaskDimension) &&
           dispatchFinalizeMode(2U, liveMesoReadbackDimension);
}

bool LiveMesoSurfaceTilePool::recordApplyToClipmap(SDL_GPUCommandBuffer* commandBuffer,
                                                   const sparseSdf::SparseSdfGridUniforms& gridUniforms,
                                                   SDL_GPUBuffer* columnContextClipmapBuffer,
                                                   std::span<const std::uint32_t> dirtyCellBitmaskWords) {
    if (commandBuffer == nullptr || columnContextClipmapBuffer == nullptr || !active_ ||
        !planetaryResourcesAllocated_ || cachedUniforms_.poolFlagsAndDimensions.x == 0U ||
        dirtyCellBitmaskWords.size() < liveMesoClipmapDirtyBitmaskWordCount) {
        return false;
    }

    const bool anyBitSet =
        std::any_of(dirtyCellBitmaskWords.begin(), dirtyCellBitmaskWords.begin() + liveMesoClipmapDirtyBitmaskWordCount,
                    [](std::uint32_t word) noexcept {
                        return word != 0U;
                    });
    if (!anyBitSet) {
        return true;
    }

    void* mapped = SDL_MapGPUTransferBuffer(gpuDevice_, dirtyClipmapBitmaskTransferBuffer_, true);
    if (mapped == nullptr) {
        return false;
    }
    std::memcpy(mapped, dirtyCellBitmaskWords.data(), liveMesoDirtyBitmaskBufferBytes);
    SDL_UnmapGPUTransferBuffer(gpuDevice_, dirtyClipmapBitmaskTransferBuffer_);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation sourceLocation{
        .transfer_buffer = dirtyClipmapBitmaskTransferBuffer_,
        .offset = 0U,
    };
    const SDL_GPUBufferRegion destinationRegion{
        .buffer = dirtyClipmapBitmaskGpuBuffer_,
        .offset = 0U,
        .size = liveMesoDirtyBitmaskBufferBytes,
    };
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, true);
    SDL_EndGPUCopyPass(copyPass);

    const SDL_GPUStorageBufferReadWriteBinding clipmapTarget{
        .buffer = columnContextClipmapBuffer,
        .cycle = false,
    };
    SDL_GPUComputePass* applyPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &clipmapTarget, 1U);
    if (applyPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(applyPass, applyToClipmapPipeline_);
    const std::array<SDL_GPUTextureSamplerBinding, 5U> samplers{{
        {.texture = elevationDeltaMetersArray_, .sampler = linearClampSampler_},
        {.texture = waterSurfaceElevationArray_, .sampler = linearClampSampler_},
        {.texture = primaryPhysicalMasksArray_, .sampler = linearClampSampler_},
        {.texture = secondaryPhysicalMasksArray_, .sampler = linearClampSampler_},
        {.texture = tertiaryPhysicalMasksArray_, .sampler = linearClampSampler_},
    }};
    SDL_BindGPUComputeSamplers(applyPass, 0U, samplers.data(), static_cast<Uint32>(samplers.size()));
    SDL_BindGPUComputeStorageBuffers(applyPass, 0U, &dirtyClipmapBitmaskGpuBuffer_, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &gridUniforms, sizeof(gridUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &cachedUniforms_, sizeof(cachedUniforms_));

    constexpr std::uint32_t totalCells = liveMesoClipmapAffectedRingCount * sparseSdf::sparseSdfClipmapCellsPerRing;
    constexpr std::uint32_t groupCount = (totalCells + 63U) / 64U;
    SDL_DispatchGPUCompute(applyPass, groupCount, 1U, 1U);
    SDL_EndGPUComputePass(applyPass);
    return true;
}

void LiveMesoSurfaceTilePool::finishSubmission(bool wasSubmitted) noexcept {
    if (!planetaryResourcesAllocated_ || gpuDevice_ == nullptr) {
        queuedBlockingReadbackSync_ = false;
        return;
    }
    if (!wasSubmitted) {
        for (CachedTileSlot& slot : slots_) {
            slot.pendingDownload = false;
        }
        queuedBlockingReadbackSync_ = false;
        return;
    }

    bool anyPendingDownload = false;
    for (const CachedTileSlot& slot : slots_) {
        if (slot.pendingDownload) {
            anyPendingDownload = true;
            break;
        }
    }
    if (!anyPendingDownload) {
        queuedBlockingReadbackSync_ = false;
        return;
    }

    // Harvest or wait for any previous in-flight fence on slots we are about to overwrite.
    for (CachedTileSlot& slot : slots_) {
        if (slot.pendingDownload && slot.downloadInFlight && slot.readbackFence != nullptr) {
            SDL_WaitForGPUFences(gpuDevice_, true, &slot.readbackFence, 1U);
            harvestReadbackSlot(slot);
        }
    }

    SDL_GPUCommandBuffer* downloadCommandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice_);
    if (downloadCommandBuffer == nullptr) {
        for (CachedTileSlot& slot : slots_) {
            slot.pendingDownload = false;
        }
        queuedBlockingReadbackSync_ = false;
        return;
    }

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(downloadCommandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(downloadCommandBuffer);
        for (CachedTileSlot& slot : slots_) {
            slot.pendingDownload = false;
        }
        queuedBlockingReadbackSync_ = false;
        return;
    }

    std::array<std::uint32_t, liveMesoTileSlotCount> downloadedSlots{};
    std::uint32_t downloadedCount = 0U;
    for (std::uint32_t slotIndex = 0U; slotIndex < liveMesoTileSlotCount; ++slotIndex) {
        CachedTileSlot& slot = slots_[slotIndex];
        if (!slot.pendingDownload) {
            continue;
        }
        const SDL_GPUBufferRegion sourceRegion{
            .buffer = slot.readbackGpuBuffer,
            .offset = 0U,
            .size = liveMesoReadbackBufferBytes,
        };
        const SDL_GPUTransferBufferLocation destinationLocation{
            .transfer_buffer = slot.readbackDownloadBuffer,
            .offset = 0U,
        };
        SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
        slot.pendingDownload = false;
        downloadedSlots[downloadedCount++] = slotIndex;
    }
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(downloadCommandBuffer);
    if (fence == nullptr) {
        queuedBlockingReadbackSync_ = false;
        return;
    }

    if (!queuedBlockingReadbackSync_ && downloadedCount == 1U) {
        // Progressive mode only downloads 1 slot per frame, so attach the fence and active generation to that slot.
        CachedTileSlot& slot = slots_[downloadedSlots[0U]];
        slot.readbackFence = fence;
        slot.inFlightReadbackGeneration = slot.activeGeneration;
        slot.downloadInFlight = true;
    } else {
        SDL_WaitForGPUFences(gpuDevice_, true, &fence, 1U);
        for (std::uint32_t itemIndex = 0U; itemIndex < downloadedCount; ++itemIndex) {
            CachedTileSlot& slot = slots_[downloadedSlots[itemIndex]];
            if (!slot.valid || !slot.hasSubaerialEvolution) {
                continue;
            }
            void* mapped = SDL_MapGPUTransferBuffer(gpuDevice_, slot.readbackDownloadBuffer, false);
            if (mapped != nullptr) {
                std::memcpy(slot.cpuElevationEnvelope64x64.data(), mapped, liveMesoReadbackBufferBytes);
                slot.hasCpuElevation = true;
                slot.hasGpuReadback = true;
                SDL_UnmapGPUTransferBuffer(gpuDevice_, slot.readbackDownloadBuffer);
            }
        }
        SDL_ReleaseGPUFence(gpuDevice_, fence);
    }
    queuedBlockingReadbackSync_ = false;
}

void LiveMesoSurfaceTilePool::pollCompletedReadbacks() noexcept {
    if (!planetaryResourcesAllocated_ || gpuDevice_ == nullptr) {
        return;
    }
    for (CachedTileSlot& slot : slots_) {
        if (slot.downloadInFlight && slot.readbackFence != nullptr &&
            SDL_QueryGPUFence(gpuDevice_, slot.readbackFence)) {
            harvestReadbackSlot(slot);
        }
    }
}

void LiveMesoSurfaceTilePool::harvestReadbackSlot(CachedTileSlot& slot) noexcept {
    if (!slot.downloadInFlight || slot.readbackFence == nullptr) {
        return;
    }
    // Only commit downloaded 64x64 envelopes when the fence still belongs to the slot's current active subaerial tile.
    const bool generationMatchesActiveTile =
        slot.valid && slot.hasSubaerialEvolution && (slot.inFlightReadbackGeneration == slot.activeGeneration);
    if (generationMatchesActiveTile) {
        void* mapped = SDL_MapGPUTransferBuffer(gpuDevice_, slot.readbackDownloadBuffer, false);
        if (mapped != nullptr) {
            std::memcpy(slot.cpuElevationEnvelope64x64.data(), mapped, liveMesoReadbackBufferBytes);
            slot.hasCpuElevation = true;
            slot.hasGpuReadback = true;
            SDL_UnmapGPUTransferBuffer(gpuDevice_, slot.readbackDownloadBuffer);
        }
    }
    SDL_ReleaseGPUFence(gpuDevice_, slot.readbackFence);
    slot.readbackFence = nullptr;
    slot.downloadInFlight = false;
    slot.inFlightReadbackGeneration = 0U;
}

} // namespace derivean::terrain::meso_evolution
