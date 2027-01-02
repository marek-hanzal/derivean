// Cohesive GPU compute pass & triple-buffered fence-free async 64x64 readback recording (446 lines; single owner for
// LiveMesoSurfaceTilePool GPU command encoding and generation-checked SDL_QueryGPUFence harvest): 128x128 seed upload,
// GPU Catmull-Rom upsample, 11-operator MesoSurfaceEvolutionPipeline bake, zero-mean high-pass 2048x2048 / 1024x1024 /
// 64x64 slot finalization, clipmap apply, and 3-slot non-blocking DMA ring harvest (0.00 ms main-thread fence wait).
#include "meso-evolution/service/LiveMesoSurfaceTilePool.hpp"

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "spatial-layout/fn/SpatialGridOperations.hpp"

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
    if (!ensureBakeScratchTexturesAllocated()) {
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

    // 4. Finalize slot layer: run 2048x2048 -> 128x128 box downsample (Mode 3) + 2-pass separable Gaussian blur
    //    (Modes 4 & 5, R_macro ~ 202 m) in-place in the 64 KiB readback buffer, write strictly zero-mean high-pass
    //    Meso delta into 2048x2048 elevationDeltaMetersArray[slot] (Mode 0), 2x2 box-filter water & 3 physical masks
    //    into 1024x1024 arrays[slot] (Mode 1), and finalize 64x64 zero-mean delta/height envelope for async readback
    //    (Mode 2).
    const std::array<SDL_GPUTextureSamplerBinding, 6U> finalizeSamplers{{
        {.texture = evolved.elevationMetersTexture, .sampler = nearestClampSampler_},
        {.texture = evolved.waterSurfaceElevationTexture, .sampler = nearestClampSampler_},
        {.texture = evolved.primaryPhysicalMasksTexture, .sampler = nearestClampSampler_},
        {.texture = evolved.secondaryPhysicalMasksTexture, .sampler = nearestClampSampler_},
        {.texture = evolved.tertiaryPhysicalMasksTexture, .sampler = nearestClampSampler_},
        {.texture = upsampledSeedElevationTexture_, .sampler = nearestClampSampler_},
    }};
    const std::array<SDL_GPUStorageTextureReadWriteBinding, 5U> finalizeTextureTargets{{
        {.texture = elevationDeltaMetersArray_, .mip_level = 0U, .layer = slotIndex, .cycle = false},
        {.texture = waterSurfaceElevationArray_, .mip_level = 0U, .layer = slotIndex, .cycle = false},
        {.texture = primaryPhysicalMasksArray_, .mip_level = 0U, .layer = slotIndex, .cycle = false},
        {.texture = secondaryPhysicalMasksArray_, .mip_level = 0U, .layer = slotIndex, .cycle = false},
        {.texture = tertiaryPhysicalMasksArray_, .mip_level = 0U, .layer = slotIndex, .cycle = false},
    }};

    const float standingWaterFlag = (recipe.standingWaterDatumMeters > 1.0F) ? 1.0F : 0.0F;
    const auto dispatchFinalizeMode = [&](std::uint32_t passMode, std::uint32_t destinationDimension,
                                          std::uint32_t groupCountX, std::uint32_t groupCountY,
                                          bool cycleReadbackBuffer) noexcept -> bool {
        const SDL_GPUStorageBufferReadWriteBinding finalizeBufferTarget{
            .buffer = coldSlots_[slotIndex].readbackGpuBuffer,
            .cycle = cycleReadbackBuffer,
        };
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
        SDL_DispatchGPUCompute(finalizePass, groupCountX, groupCountY, 1U);
        SDL_EndGPUComputePass(finalizePass);
        return true;
    };

    constexpr std::uint32_t macroPackedSide = liveMesoReadbackDimension;
    constexpr std::uint32_t elevationGroups = (liveMesoElevationDimension + 7U) / 8U;
    constexpr std::uint32_t maskGroups = (liveMesoMaskDimension + 7U) / 8U;
    return dispatchFinalizeMode(3U, macroPackedSide, macroPackedSide, macroPackedSide, true) &&
           dispatchFinalizeMode(4U, macroPackedSide, macroPackedSide, 1U, false) &&
           dispatchFinalizeMode(5U, macroPackedSide, macroPackedSide, 1U, false) &&
           dispatchFinalizeMode(0U, liveMesoElevationDimension, elevationGroups, elevationGroups, false) &&
           dispatchFinalizeMode(1U, liveMesoMaskDimension, maskGroups, maskGroups, false) &&
           dispatchFinalizeMode(2U, liveMesoReadbackDimension, liveMesoReadbackDimension, liveMesoReadbackDimension,
                                false);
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
        {.texture = waterSurfaceElevationArray_, .sampler = nearestClampSampler_},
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

void LiveMesoSurfaceTilePool::refreshReadbackInFlightTelemetry() noexcept {
    std::uint32_t inFlightCount = 0U;
    for (const AsyncReadbackRingSlotHot& ringHotSlot : readbackRingHotSlots_) {
        if (ringHotSlot.inFlight) {
            ++inFlightCount;
        }
    }
    readbackTelemetry_.asyncReadbackRingSlotsInFlight = inFlightCount;
    readbackTelemetry_.peakAsyncReadbackRingSlotsInFlight =
        std::max(readbackTelemetry_.peakAsyncReadbackRingSlotsInFlight, inFlightCount);
}

void LiveMesoSurfaceTilePool::finishSubmission(bool wasSubmitted) noexcept {
    if (!planetaryResourcesAllocated_ || gpuDevice_ == nullptr) {
        return;
    }
    pollCompletedReadbacks();
    if (!wasSubmitted) {
        bool anyRolledBack = false;
        for (LiveMesoCachedTileSlotHot& hotSlot : hotSlots_) {
            if (!hotSlot.bakedInCurrentUnsubmittedFrame) {
                continue;
            }
            hotSlot.valid = false;
            hotSlot.hasCompiledRecipe = false;
            hotSlot.hasSubaerialEvolution = false;
            hotSlot.hasCpuElevation = false;
            hotSlot.hasGpuReadback = false;
            hotSlot.bakedInCurrentUnsubmittedFrame = false;
            hotSlot.pendingDownload = false;
            ++hotSlot.activeGeneration;
            anyRolledBack = true;
        }
        if (anyRolledBack) {
            refreshUniforms();
        }
        if (bakeScratchTexturesAllocated_ && pendingTileCount_ == 0U) {
            releaseIdleBakeScratchTextures();
        }
        return;
    }

    // All compute passes using the transient 2048x2048/512x512 bake scratch textures have already been submitted (and
    // finalized into persistent tile pool arrays + 64x64 readback buffers); release transient scratch immediately once
    // no progressive burst tiles remain so SDL_GPU frees the 292 MiB heap upon GPU completion with 0.00 ms CPU stall.
    if (bakeScratchTexturesAllocated_ && pendingTileCount_ == 0U) {
        releaseIdleBakeScratchTextures();
    }

    std::uint32_t pendingCount = 0U;
    for (LiveMesoCachedTileSlotHot& hotSlot : hotSlots_) {
        if (hotSlot.bakedInCurrentUnsubmittedFrame) {
            hotSlot.bakedInCurrentUnsubmittedFrame = false;
            if (hotSlot.valid && hotSlot.hasSubaerialEvolution) {
                hotSlot.pendingDownload = true;
            }
        }
        if (hotSlot.pendingDownload && hotSlot.valid && hotSlot.hasSubaerialEvolution) {
            ++pendingCount;
        } else {
            hotSlot.pendingDownload = false;
        }
    }
    if (pendingCount == 0U) {
        return;
    }

    // Select any free slot in the 3-slot DMA ring without ever blocking or overwriting an in-flight transfer buffer.
    std::uint32_t freeRingIndex = liveMesoAsyncReadbackRingSlotCount;
    for (std::uint32_t offset = 0U; offset < liveMesoAsyncReadbackRingSlotCount; ++offset) {
        const std::uint32_t candidateIndex = (nextReadbackRingSlotIndex_ + offset) % liveMesoAsyncReadbackRingSlotCount;
        if (!readbackRingHotSlots_[candidateIndex].inFlight) {
            freeRingIndex = candidateIndex;
            break;
        }
    }
    if (freeRingIndex >= liveMesoAsyncReadbackRingSlotCount) {
        // All 3 ring slots are actively in flight on GPU; keep pendingDownload latched so the latest tile generation
        // dispatches cleanly on the next frame once a fence completes via SDL_QueryGPUFence (0.00 ms stall).
        ++readbackTelemetry_.coalescedRingBusyRequestCount;
        return;
    }

    AsyncReadbackRingSlotHot& ringHotSlot = readbackRingHotSlots_[freeRingIndex];
    AsyncReadbackRingSlotCold& ringColdSlot = readbackRingColdSlots_[freeRingIndex];
    SDL_GPUCommandBuffer* downloadCommandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice_);
    if (downloadCommandBuffer == nullptr) {
        return;
    }

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(downloadCommandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(downloadCommandBuffer);
        return;
    }

    std::array<PendingTileReadbackEntry, liveMesoTileSlotCount> stagedEntries{};
    std::uint32_t stagedCount = 0U;
    for (std::uint32_t slotIndex = 0U; slotIndex < liveMesoTileSlotCount; ++slotIndex) {
        const LiveMesoCachedTileSlotHot& hotSlot = hotSlots_[slotIndex];
        if (!hotSlot.pendingDownload || !hotSlot.valid || !hotSlot.hasSubaerialEvolution) {
            continue;
        }
        const SDL_GPUBufferRegion sourceRegion{
            .buffer = coldSlots_[slotIndex].readbackGpuBuffer,
            .offset = 0U,
            .size = liveMesoReadbackBufferBytes,
        };
        const SDL_GPUTransferBufferLocation destinationLocation{
            .transfer_buffer = ringColdSlot.downloadTransferBuffer,
            .offset = stagedCount * liveMesoReadbackBufferBytes,
        };
        SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
        stagedEntries[stagedCount++] = PendingTileReadbackEntry{
            .tileSlotIndex = slotIndex,
            .expectedGeneration = hotSlot.activeGeneration,
        };
    }
    SDL_EndGPUCopyPass(copyPass);

    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(downloadCommandBuffer);
    if (fence == nullptr) {
        return;
    }

    for (std::uint32_t entryIndex = 0U; entryIndex < stagedCount; ++entryIndex) {
        hotSlots_[stagedEntries[entryIndex].tileSlotIndex].pendingDownload = false;
    }
    ringColdSlot.entries = stagedEntries;
    ringColdSlot.entryCount = stagedCount;
    ringHotSlot.pendingFence = fence;
    ringHotSlot.inFlight = true;
    nextReadbackRingSlotIndex_ = (freeRingIndex + 1U) % liveMesoAsyncReadbackRingSlotCount;
    ++readbackTelemetry_.submittedAsyncReadbackCount;
    refreshReadbackInFlightTelemetry();
}

void LiveMesoSurfaceTilePool::pollCompletedReadbacks() noexcept {
    if (!planetaryResourcesAllocated_ || gpuDevice_ == nullptr) {
        return;
    }
    for (std::uint32_t ringSlotIndex = 0U; ringSlotIndex < liveMesoAsyncReadbackRingSlotCount; ++ringSlotIndex) {
        const AsyncReadbackRingSlotHot& ringHotSlot = readbackRingHotSlots_[ringSlotIndex];
        if (ringHotSlot.inFlight && ringHotSlot.pendingFence != nullptr &&
            SDL_QueryGPUFence(gpuDevice_, ringHotSlot.pendingFence)) {
            harvestReadbackRingSlot(ringSlotIndex);
        }
    }
}

void LiveMesoSurfaceTilePool::harvestReadbackRingSlot(std::uint32_t ringSlotIndex) noexcept {
    AsyncReadbackRingSlotHot& ringHotSlot = readbackRingHotSlots_[ringSlotIndex];
    AsyncReadbackRingSlotCold& ringColdSlot = readbackRingColdSlots_[ringSlotIndex];
    if (!ringHotSlot.inFlight || ringHotSlot.pendingFence == nullptr) {
        return;
    }
    bool anyMatchingActiveEntry = false;
    for (std::uint32_t entryIndex = 0U; entryIndex < ringColdSlot.entryCount; ++entryIndex) {
        const PendingTileReadbackEntry& entry = ringColdSlot.entries[entryIndex];
        const LiveMesoCachedTileSlotHot& hotSlot = hotSlots_[entry.tileSlotIndex];
        if (hotSlot.valid && hotSlot.hasSubaerialEvolution && hotSlot.activeGeneration == entry.expectedGeneration) {
            anyMatchingActiveEntry = true;
            break;
        }
    }

    if (anyMatchingActiveEntry) {
        const void* mapped = SDL_MapGPUTransferBuffer(gpuDevice_, ringColdSlot.downloadTransferBuffer, false);
        if (mapped != nullptr) {
            const auto* mappedBytes = static_cast<const std::byte*>(mapped);
            for (std::uint32_t entryIndex = 0U; entryIndex < ringColdSlot.entryCount; ++entryIndex) {
                const PendingTileReadbackEntry& entry = ringColdSlot.entries[entryIndex];
                LiveMesoCachedTileSlotHot& hotSlot = hotSlots_[entry.tileSlotIndex];
                const bool generationMatchesActiveTile = hotSlot.valid && hotSlot.hasSubaerialEvolution &&
                                                         (hotSlot.activeGeneration == entry.expectedGeneration);
                if (generationMatchesActiveTile) {
                    spatialLayout::swizzleRowMajorBytesToMortonTiled2D<glm::vec4, liveMesoReadbackDimension>(
                        mappedBytes + static_cast<std::size_t>(entryIndex) * liveMesoReadbackBufferBytes,
                        coldSlots_[entry.tileSlotIndex].cpuElevationEnvelope64x64);
                    hotSlot.hasCpuElevation = true;
                    hotSlot.hasGpuReadback = true;
                    harvestedReadbackSlotMaskSinceUpdate_ |= (1U << entry.tileSlotIndex);
                } else {
                    ++readbackTelemetry_.discardedStaleReadbackCount;
                }
            }
            SDL_UnmapGPUTransferBuffer(gpuDevice_, ringColdSlot.downloadTransferBuffer);
        }
    } else {
        readbackTelemetry_.discardedStaleReadbackCount += ringColdSlot.entryCount;
    }

    SDL_ReleaseGPUFence(gpuDevice_, ringHotSlot.pendingFence);
    ringHotSlot.pendingFence = nullptr;
    ringColdSlot.entryCount = 0U;
    ringHotSlot.inFlight = false;
    ++readbackTelemetry_.completedAsyncReadbackCount;
    refreshReadbackInFlightTelemetry();
}

} // namespace derivean::terrain::meso_evolution
