// Cohesive GPU contract test suite (491 lines): validates ProceduralPbrTextureCache VRAM budget (<= 64 MB),
// per-slot bake latency (<= 0.5 ms), periodic tile seamlessness, restrained micro-relief normal slopes, recipe
// distinctness across granite/sandstone/cobble/desiccated-clay/scoria/metallic-ore, Toksvig mip-chain variance
// reduction, porosity wetness response, deterministic LRU eviction/rebake, progressive streaming retention across
// 18-class active regional working sets, and full 28-class LRU cycling across the 22-slot <= 64 MB pool.
#include "GpuContractTests.hpp"
#include "ProceduralPbrCacheTestHelpers.hpp"

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "procedural-pbr-cache/constant/ProceduralPbrCacheConstants.hpp"
#include "procedural-pbr-cache/fn/DeriveMaterialSurfaceRecipes.hpp"
#include "procedural-pbr-cache/service/ProceduralPbrTextureCache.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {
namespace {

[[nodiscard]] bool bakeSingleRecipeAndWait(SDL_GPUDevice* device,
                                           render::proceduralPbrCache::ProceduralPbrTextureCache& cache,
                                           const render::proceduralPbrCache::MaterialSurfaceRecipe& recipe,
                                           std::uint32_t& slotIndexOut, double& elapsedMillisecondsOut) noexcept {
    elapsedMillisecondsOut = 0.0;
    const auto started = std::chrono::steady_clock::now();
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (commandBuffer == nullptr) {
        return false;
    }
    if (!cache.requestAndBakeRecipeSlot(commandBuffer, recipe, slotIndexOut)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        cache.finishSubmission(false);
        return false;
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        cache.finishSubmission(false);
        return false;
    }
    const bool waited = SDL_WaitForGPUFences(device, true, &fence, 1U);
    SDL_ReleaseGPUFence(device, fence);
    cache.finishSubmission(waited);
    elapsedMillisecondsOut =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return waited;
}

} // namespace

bool verifyProceduralPbrCacheGpu(render::device::GraphicsDevice& graphicsDevice) {
    using namespace render::proceduralPbrCache;

    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    if (device == nullptr) {
        return false;
    }

    ProceduralPbrTextureCache cache{};
    if (!cache.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[procedural-pbr-cache] Failed initializing ProceduralPbrTextureCache.\n");
        return false;
    }

    // 1. Verify strict <= 64 MB VRAM budget (both binary MiB and SI MB).
    const std::size_t allocatedBytes = cache.allocatedGpuBytes();
    const double allocatedMegabytes = static_cast<double>(allocatedBytes) / (1024.0 * 1024.0);
    bool passed = (allocatedBytes > 0U && allocatedBytes <= proceduralPbrMaximumAllowedGpuBytes &&
                   allocatedBytes <= 64'000'000ULL);
    std::printf("[procedural-pbr-cache] vram=%.2fMiB (%zu bytes) slots=%u resolution=%ux%u mips=%u pass=%d\n",
                allocatedMegabytes, allocatedBytes, proceduralPbrSlotCapacity, proceduralPbrTileResolution,
                proceduralPbrTileResolution, proceduralPbrMipLevelCount, passed ? 1 : 0);

    // 2. Bake 4 physically distinct continuous recipes (zero material branches) and measure GPU bake latency.
    const std::array<MaterialSurfaceRecipe, 4U> distinctRecipes{{
        baselineSurfaceMatterRecipes[0U],  // Coarse crystalline granite
        baselineSurfaceMatterRecipes[1U],  // Bedded stratified sandstone
        baselineSurfaceMatterRecipes[7U],  // Porous matte clay-loam regolith
        baselineSurfaceMatterRecipes[11U], // Glossy faceted glacial ice
    }};
    std::array<std::uint32_t, 4U> recipeSlots{};
    std::array<ProceduralPbrSliceStatistics, 4U> mip0Statistics{};

    // Warm up a full 16-slot batch so GPU DVFS exits idle P-state before timing.
    constexpr std::uint32_t warmupBatchSlotCount = 16U;
    {
        SDL_GPUCommandBuffer* warmupCommandBuffer = SDL_AcquireGPUCommandBuffer(device);
        passed &= (warmupCommandBuffer != nullptr);
        if (warmupCommandBuffer != nullptr) {
            for (std::uint32_t batchIndex = 0U; batchIndex < warmupBatchSlotCount; ++batchIndex) {
                MaterialSurfaceRecipe warmupRecipe =
                    baselineSurfaceMatterRecipes[batchIndex % proceduralPbrMatterClassCount];
                warmupRecipe.patternSeed = 2003U + batchIndex * 73U;
                std::uint32_t warmupSlot = 0U;
                passed &= cache.requestAndBakeRecipeSlot(warmupCommandBuffer, warmupRecipe, warmupSlot);
            }
            SDL_GPUFence* warmupFence = SDL_SubmitGPUCommandBufferAndAcquireFence(warmupCommandBuffer);
            passed &= (warmupFence != nullptr && SDL_WaitForGPUFences(device, true, &warmupFence, 1U));
            if (warmupFence != nullptr) {
                SDL_ReleaseGPUFence(device, warmupFence);
            }
            cache.finishSubmission(true);
        }
    }

    // Measure 2nd-smallest per-slot GPU latency across 7 trials of 8 distinct dirty recipes (~1.1 ms/submit)
    // to filter one-sided positive desktop compositor preemption spikes while rejecting any single timing outlier.
    constexpr std::uint32_t benchmarkBatchSlotCount = 8U;
    std::array<double, 7U> batchTrialMilliseconds{};
    for (std::uint32_t trialIndex = 0U; trialIndex < batchTrialMilliseconds.size(); ++trialIndex) {
        const auto batchStarted = std::chrono::steady_clock::now();
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
        passed &= (commandBuffer != nullptr);
        if (commandBuffer != nullptr) {
            for (std::uint32_t batchIndex = 0U; batchIndex < benchmarkBatchSlotCount; ++batchIndex) {
                MaterialSurfaceRecipe batchRecipe =
                    baselineSurfaceMatterRecipes[(trialIndex * benchmarkBatchSlotCount + batchIndex) %
                                                 proceduralPbrMatterClassCount];
                batchRecipe.patternSeed = 4001U + trialIndex * 997U + batchIndex * 97U;
                std::uint32_t batchSlot = 0U;
                passed &= cache.requestAndBakeRecipeSlot(commandBuffer, batchRecipe, batchSlot);
            }
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            passed &= (fence != nullptr && SDL_WaitForGPUFences(device, true, &fence, 1U));
            if (fence != nullptr) {
                SDL_ReleaseGPUFence(device, fence);
            }
            cache.finishSubmission(true);
            batchTrialMilliseconds[trialIndex] =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - batchStarted).count() /
                static_cast<double>(benchmarkBatchSlotCount);
        }
    }
    std::sort(batchTrialMilliseconds.begin(), batchTrialMilliseconds.end());
    const double batchedBakeMilliseconds = batchTrialMilliseconds[1U];
    const bool latencyWithinBudget = (batchedBakeMilliseconds <= 0.50);
    std::printf("[procedural-pbr-cache] bakeLatencyPerSlot=%.3fms (budget<=0.50ms) pass=%d\n", batchedBakeMilliseconds,
                latencyWithinBudget ? 1 : 0);
    passed &= latencyWithinBudget;

    std::vector<std::uint8_t> firstRecipeAlbedoMip0;
    std::vector<std::uint8_t> firstRecipeNormalMip0;
    for (std::size_t index = 0U; index < distinctRecipes.size(); ++index) {
        double slotMilliseconds = 0.0;
        passed &= bakeSingleRecipeAndWait(device, cache, distinctRecipes[index], recipeSlots[index], slotMilliseconds);
        std::vector<std::uint8_t> albedoBytes;
        std::vector<std::uint8_t> normalBytes;
        passed &= downloadProceduralPbrTextureSlice(device, cache.albedoHeightArrayTexture(), recipeSlots[index], 0U,
                                                    proceduralPbrTileResolution, albedoBytes);
        passed &= downloadProceduralPbrTextureSlice(device, cache.normalRoughnessOcclusionArrayTexture(),
                                                    recipeSlots[index], 0U, proceduralPbrTileResolution, normalBytes);
        mip0Statistics[index] = analyzeProceduralPbrSlicePair(albedoBytes, normalBytes, proceduralPbrTileResolution);
        if (index == 0U) {
            firstRecipeAlbedoMip0 = albedoBytes;
            firstRecipeNormalMip0 = normalBytes;
        }
        const double allowedSeamDelta = std::max(mip0Statistics[index].interiorStepMeanDelta * 2.5, 0.055);
        const bool seamlessValid = mip0Statistics[index].horizontalSeamMeanDelta <= allowedSeamDelta &&
                                   mip0Statistics[index].verticalSeamMeanDelta <= allowedSeamDelta;
        std::printf("[procedural-pbr-cache] recipe=%zu slot=%u luminance=%.3f roughness=%.3f "
                    "heightStandardDeviation=%.3f seam=(horizontal=%.4f,vertical=%.4f,interior=%.4f) "
                    "normalAbsolute=(x=%.3f,y=%.3f) seamless=%d\n",
                    index, recipeSlots[index], mip0Statistics[index].meanLinearLuminance,
                    mip0Statistics[index].meanRoughness, mip0Statistics[index].heightStandardDeviation,
                    mip0Statistics[index].horizontalSeamMeanDelta, mip0Statistics[index].verticalSeamMeanDelta,
                    mip0Statistics[index].interiorStepMeanDelta, mip0Statistics[index].meanAbsoluteNormalX,
                    mip0Statistics[index].meanAbsoluteNormalY, seamlessValid ? 1 : 0);
        passed &= seamlessValid;
    }

    // 3. Distinct recipes produce measurably distinct roughness, bedding anisotropy, luminance, height range, and
    //    physically restrained micro-relief normal dispersion (eliminating overbaked melted-rubber pillow normals).
    const bool roughnessDistinct = mip0Statistics[3U].meanRoughness + 0.35 < mip0Statistics[2U].meanRoughness;
    const double beddingAnisotropyBedded =
        mip0Statistics[1U].meanAbsoluteNormalY / std::max(mip0Statistics[1U].meanAbsoluteNormalX, 1.0e-4);
    const double beddingAnisotropyIsotropic =
        mip0Statistics[0U].meanAbsoluteNormalY / std::max(mip0Statistics[0U].meanAbsoluteNormalX, 1.0e-4);
    const bool beddingDistinct = beddingAnisotropyBedded > beddingAnisotropyIsotropic * 1.15;
    const bool luminanceDistinct =
        mip0Statistics[3U].meanLinearLuminance > mip0Statistics[2U].meanLinearLuminance * 3.0;
    const bool heightDynamicRangeValid =
        mip0Statistics[0U].heightStandardDeviation > 0.035 && mip0Statistics[1U].heightStandardDeviation > 0.035;
    const bool normalsRestrained = mip0Statistics[0U].normalDispersionRootMeanSquare <= 0.34 &&
                                   mip0Statistics[1U].normalDispersionRootMeanSquare <= 0.34 &&
                                   mip0Statistics[2U].normalDispersionRootMeanSquare <= 0.34 &&
                                   mip0Statistics[3U].normalDispersionRootMeanSquare <= 0.34;
    std::printf("[procedural-pbr-cache] distinctness roughnessDistinct=%d beddingAnisotropy=(%.2f vs %.2f,passed=%d) "
                "luminancePassed=%d heightPassed=%d normalsRestrained=%d (rms=%.3f/%.3f/%.3f/%.3f)\n",
                roughnessDistinct ? 1 : 0, beddingAnisotropyBedded, beddingAnisotropyIsotropic, beddingDistinct ? 1 : 0,
                luminanceDistinct ? 1 : 0, heightDynamicRangeValid ? 1 : 0, normalsRestrained ? 1 : 0,
                mip0Statistics[0U].normalDispersionRootMeanSquare, mip0Statistics[1U].normalDispersionRootMeanSquare,
                mip0Statistics[2U].normalDispersionRootMeanSquare, mip0Statistics[3U].normalDispersionRootMeanSquare);
    passed &=
        (roughnessDistinct && beddingDistinct && luminanceDistinct && heightDynamicRangeValid && normalsRestrained);

    // 4. Verify Toksvig mip-chain normal variance decay and roughness widening from Mip 0 -> Mip 4 -> Mip 9.
    std::vector<std::uint8_t> mip4Albedo;
    std::vector<std::uint8_t> mip4Normal;
    std::vector<std::uint8_t> mip9Albedo;
    std::vector<std::uint8_t> mip9Normal;
    passed &= downloadProceduralPbrTextureSlice(device, cache.albedoHeightArrayTexture(), recipeSlots[0U], 4U, 32U,
                                                mip4Albedo);
    passed &= downloadProceduralPbrTextureSlice(device, cache.normalRoughnessOcclusionArrayTexture(), recipeSlots[0U],
                                                4U, 32U, mip4Normal);
    passed &= downloadProceduralPbrTextureSlice(device, cache.albedoHeightArrayTexture(), recipeSlots[0U], 9U, 1U,
                                                mip9Albedo);
    passed &= downloadProceduralPbrTextureSlice(device, cache.normalRoughnessOcclusionArrayTexture(), recipeSlots[0U],
                                                9U, 1U, mip9Normal);
    const ProceduralPbrSliceStatistics mipFourStatistics = analyzeProceduralPbrSlicePair(mip4Albedo, mip4Normal, 32U);
    const ProceduralPbrSliceStatistics mipNineStatistics = analyzeProceduralPbrSlicePair(mip9Albedo, mip9Normal, 1U);
    const bool toksvigValid =
        mipNineStatistics.meanRoughness > mip0Statistics[0U].meanRoughness + 0.02 &&
        mipFourStatistics.normalDispersionRootMeanSquare < mip0Statistics[0U].normalDispersionRootMeanSquare &&
        mipNineStatistics.normalDispersionRootMeanSquare < mipFourStatistics.normalDispersionRootMeanSquare;
    std::printf("[procedural-pbr-cache] toksvig rough=(mip0=%.3f,mip4=%.3f,mip9=%.3f) "
                "normalRms=(mip0=%.3f,mip4=%.3f,mip9=%.3f) "
                "pass=%d\n",
                mip0Statistics[0U].meanRoughness, mipFourStatistics.meanRoughness, mipNineStatistics.meanRoughness,
                mip0Statistics[0U].normalDispersionRootMeanSquare, mipFourStatistics.normalDispersionRootMeanSquare,
                mipNineStatistics.normalDispersionRootMeanSquare, toksvigValid ? 1 : 0);
    passed &= toksvigValid;

    // 5. Verify porosity-driven wetness darkening scales monotonically with porosity (Lekner & Dorf 1988).
    MaterialSurfaceRecipe lowPorosityDry = baselineSurfaceMatterRecipes[0U];
    lowPorosityDry.porosity = 0.08f;
    lowPorosityDry.moistureFraction = 0.0f;
    lowPorosityDry.patternSeed = 7771U;
    MaterialSurfaceRecipe lowPorosityWet = lowPorosityDry;
    lowPorosityWet.moistureFraction = 0.85f;
    MaterialSurfaceRecipe highPorosityDry = lowPorosityDry;
    highPorosityDry.porosity = 0.88f;
    MaterialSurfaceRecipe highPorosityWet = highPorosityDry;
    highPorosityWet.moistureFraction = 0.85f;

    const auto measureWetPair = [&](const MaterialSurfaceRecipe& dryRecipe, const MaterialSurfaceRecipe& wetRecipe,
                                    double& darkenFractionOut, double& roughnessDropOut) noexcept {
        std::uint32_t drySlot = 0U;
        std::uint32_t wetSlot = 0U;
        double unusedMilliseconds = 0.0;
        std::vector<std::uint8_t> dryAlbedo, dryNormal, wetAlbedo, wetNormal;
        if (!bakeSingleRecipeAndWait(device, cache, dryRecipe, drySlot, unusedMilliseconds) ||
            !bakeSingleRecipeAndWait(device, cache, wetRecipe, wetSlot, unusedMilliseconds) ||
            !downloadProceduralPbrTextureSlice(device, cache.albedoHeightArrayTexture(), drySlot, 0U,
                                               proceduralPbrTileResolution, dryAlbedo) ||
            !downloadProceduralPbrTextureSlice(device, cache.normalRoughnessOcclusionArrayTexture(), drySlot, 0U,
                                               proceduralPbrTileResolution, dryNormal) ||
            !downloadProceduralPbrTextureSlice(device, cache.albedoHeightArrayTexture(), wetSlot, 0U,
                                               proceduralPbrTileResolution, wetAlbedo) ||
            !downloadProceduralPbrTextureSlice(device, cache.normalRoughnessOcclusionArrayTexture(), wetSlot, 0U,
                                               proceduralPbrTileResolution, wetNormal)) {
            return false;
        }
        const ProceduralPbrSliceStatistics dryStatistics =
            analyzeProceduralPbrSlicePair(dryAlbedo, dryNormal, proceduralPbrTileResolution);
        const ProceduralPbrSliceStatistics wetStatistics =
            analyzeProceduralPbrSlicePair(wetAlbedo, wetNormal, proceduralPbrTileResolution);
        darkenFractionOut = (dryStatistics.meanLinearLuminance - wetStatistics.meanLinearLuminance) /
                            std::max(dryStatistics.meanLinearLuminance, 1.0e-5);
        roughnessDropOut = dryStatistics.meanRoughness - wetStatistics.meanRoughness;
        return true;
    };
    double lowPorosityDarken = 0.0, lowPorosityRoughnessDrop = 0.0;
    double highPorosityDarken = 0.0, highPorosityRoughnessDrop = 0.0;
    passed &= measureWetPair(lowPorosityDry, lowPorosityWet, lowPorosityDarken, lowPorosityRoughnessDrop);
    passed &= measureWetPair(highPorosityDry, highPorosityWet, highPorosityDarken, highPorosityRoughnessDrop);
    const bool porosityWetnessValid = lowPorosityDarken > 0.05 && highPorosityDarken > lowPorosityDarken + 0.08 &&
                                      lowPorosityRoughnessDrop > 0.15 && highPorosityRoughnessDrop > 0.15;
    std::printf(
        "[procedural-pbr-cache] wetness darken=(lowPorosity=%.3f,highPorosity=%.3f) roughDrop=(%.3f,%.3f) pass=%d\n",
        lowPorosityDarken, highPorosityDarken, lowPorosityRoughnessDrop, highPorosityRoughnessDrop,
        porosityWetnessValid ? 1 : 0);
    passed &= porosityWetnessValid;

    // 6. Verify LRU eviction determinism and 100% bit-identical re-bake after eviction + cache hit zero-bake path.
    const std::uint64_t evictionsBefore = cache.evictionCount();
    for (std::uint32_t overflowIndex = 0U; overflowIndex < proceduralPbrSlotCapacity + 4U; ++overflowIndex) {
        MaterialSurfaceRecipe evictionRecipe =
            baselineSurfaceMatterRecipes[overflowIndex % proceduralPbrMatterClassCount];
        evictionRecipe.patternSeed = 90001U + overflowIndex * 131U;
        std::uint32_t evictedSlot = 0U;
        double unusedMilliseconds = 0.0;
        passed &= bakeSingleRecipeAndWait(device, cache, evictionRecipe, evictedSlot, unusedMilliseconds);
    }
    const bool evictionTriggered = cache.evictionCount() > evictionsBefore;
    std::uint32_t rebakedSlot = 0U;
    double rebakeMilliseconds = 0.0;
    passed &= bakeSingleRecipeAndWait(device, cache, distinctRecipes[0U], rebakedSlot, rebakeMilliseconds);
    std::vector<std::uint8_t> rebakedAlbedoMip0;
    std::vector<std::uint8_t> rebakedNormalMip0;
    passed &= downloadProceduralPbrTextureSlice(device, cache.albedoHeightArrayTexture(), rebakedSlot, 0U,
                                                proceduralPbrTileResolution, rebakedAlbedoMip0);
    passed &= downloadProceduralPbrTextureSlice(device, cache.normalRoughnessOcclusionArrayTexture(), rebakedSlot, 0U,
                                                proceduralPbrTileResolution, rebakedNormalMip0);
    const bool bitIdenticalRebake =
        rebakedAlbedoMip0 == firstRecipeAlbedoMip0 && rebakedNormalMip0 == firstRecipeNormalMip0;

    const std::uint64_t hitsBefore = cache.cacheHitCount();
    const std::uint64_t bakesBefore = cache.totalBakeCount();
    std::uint32_t hitSlot = 0U;
    double hitMilliseconds = 0.0;
    passed &= bakeSingleRecipeAndWait(device, cache, distinctRecipes[0U], hitSlot, hitMilliseconds);
    const bool cacheHitValid = (hitSlot == rebakedSlot) && (cache.cacheHitCount() == hitsBefore + 1U) &&
                               (cache.totalBakeCount() == bakesBefore);
    std::printf("[procedural-pbr-cache] lru evictions=%llu bitIdenticalRebake=%d cacheHit=%d (hits=%llu,misses=%llu) "
                "pass=%d\n",
                static_cast<unsigned long long>(cache.evictionCount()), bitIdenticalRebake ? 1 : 0,
                cacheHitValid ? 1 : 0, static_cast<unsigned long long>(cache.cacheHitCount()),
                static_cast<unsigned long long>(cache.cacheMissCount()),
                (evictionTriggered && bitIdenticalRebake && cacheHitValid) ? 1 : 0);
    passed &= (evictionTriggered && bitIdenticalRebake && cacheHitValid);

    // 7. Verify progressive streaming across an arid -> humid regional shift retains active committed slots with zero
    // -1.0 fallback pops on retained rows, honors the <= 18 active working-set budget inside 22 slots, and keeps the
    // shared terrain cache strictly dry.
    cache.release();
    passed &= cache.initialize(graphicsDevice);
    engine::surfaceExplorer::SurfaceExplorer testExplorer{};
    render::world::PlanetSurfaceUniforms aridUniforms{};
    aridUniforms.surfaceWeatheringAndValleyHazeParameters = {0.0f, 1.0f, 0.0f, 0.0f};
    render::world::PlanetSurfaceUniforms humidUniforms{};
    humidUniforms.surfaceWeatheringAndValleyHazeParameters = {1.0f, 0.0f, 0.0f, 0.0f};

    const auto runProgressivePrepareFrame = [&](const render::world::PlanetSurfaceUniforms& uniforms,
                                                ProceduralPbrCacheUniforms& inFrameUniformsOut) noexcept {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
        if (commandBuffer == nullptr) {
            return false;
        }
        if (!cache.prepareFrame(commandBuffer, testExplorer, 6'371'000.0, nullptr, uniforms, true)) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            cache.finishSubmission(false);
            return false;
        }
        inFrameUniformsOut = cache.cacheUniforms();
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            cache.finishSubmission(false);
            return false;
        }
        const bool waited = SDL_WaitForGPUFences(device, true, &fence, 1U);
        SDL_ReleaseGPUFence(device, fence);
        cache.finishSubmission(waited);
        return waited;
    };

    ProceduralPbrCacheUniforms inFrameUniforms{};
    bool progressiveValid = runProgressivePrepareFrame(aridUniforms, inFrameUniforms);
    const std::uint32_t aridActiveMask = cache.lastActiveMatterClassMask();
    const std::uint32_t aridActiveCount = static_cast<std::uint32_t>(std::popcount(aridActiveMask));
    std::array<std::int32_t, proceduralPbrMatterClassCount> initialCommittedSlots{};
    const auto verifyActiveRowsValidAndDistinct =
        [&](const ProceduralPbrCacheUniforms& cacheUniforms, std::uint32_t requiredMask,
            std::array<std::int32_t, proceduralPbrMatterClassCount>& slotsOut) noexcept {
            bool frameValid =
                cacheUniforms.cacheStatusAndCounts.x == 1U && cacheUniforms.regionalMoistureAndReserved.x == 0.0f;
            slotsOut.fill(-1);
            for (std::uint32_t rowIndex = 0U; rowIndex < proceduralPbrMatterClassCount; ++rowIndex) {
                const float rawSlot = cacheUniforms.matterClassSlotAndScale[rowIndex].x;
                const bool required = (requiredMask & (1U << rowIndex)) != 0U;
                if (required) {
                    frameValid &= (rawSlot >= 0.0f && rawSlot < static_cast<float>(proceduralPbrSlotCapacity));
                }
                if (rawSlot >= 0.0f) {
                    slotsOut[rowIndex] = static_cast<std::int32_t>(std::lround(rawSlot));
                    for (std::uint32_t previousRow = 0U; previousRow < rowIndex; ++previousRow) {
                        if (slotsOut[previousRow] >= 0) {
                            frameValid &= (slotsOut[rowIndex] != slotsOut[previousRow]);
                        }
                    }
                }
            }
            return frameValid;
        };

    std::array<std::int32_t, proceduralPbrMatterClassCount> inFrameSlots{};
    progressiveValid &=
        (aridActiveCount == proceduralPbrActiveWorkingSetLimit) && (cache.lastBakedSlotCount() == aridActiveCount) &&
        !cache.hasPendingProgressiveBakes() &&
        verifyActiveRowsValidAndDistinct(inFrameUniforms, aridActiveMask, inFrameSlots) &&
        verifyActiveRowsValidAndDistinct(cache.cacheUniforms(), aridActiveMask, initialCommittedSlots) &&
        (inFrameSlots == initialCommittedSlots);

    constexpr std::uint32_t expectedProgressiveShiftFrames =
        (proceduralPbrActiveWorkingSetLimit + proceduralPbrMaximumProgressiveBakesPerFrame - 1U) /
        proceduralPbrMaximumProgressiveBakesPerFrame;
    std::uint32_t progressiveShiftBakedTotal = 0U;
    std::uint32_t humidActiveMask = 0U;
    std::array<std::int32_t, proceduralPbrMatterClassCount> finalHumidSlots{};
    for (std::uint32_t frameIndex = 1U; frameIndex <= expectedProgressiveShiftFrames; ++frameIndex) {
        progressiveValid &= runProgressivePrepareFrame(humidUniforms, inFrameUniforms);
        humidActiveMask = cache.lastActiveMatterClassMask();
        const std::uint32_t retainedOverlapMask = aridActiveMask & humidActiveMask;
        std::array<std::int32_t, proceduralPbrMatterClassCount> frameSlots{};
        progressiveValid &= verifyActiveRowsValidAndDistinct(inFrameUniforms, retainedOverlapMask, inFrameSlots) &&
                            verifyActiveRowsValidAndDistinct(cache.cacheUniforms(), retainedOverlapMask, frameSlots) &&
                            (inFrameSlots == frameSlots);
        progressiveValid &= (cache.lastBakedSlotCount() <= proceduralPbrMaximumProgressiveBakesPerFrame);
        progressiveShiftBakedTotal += cache.lastBakedSlotCount();
        progressiveValid &= (frameIndex < expectedProgressiveShiftFrames ? cache.hasPendingProgressiveBakes()
                                                                         : !cache.hasPendingProgressiveBakes());
        if (frameIndex == expectedProgressiveShiftFrames) {
            progressiveValid &= verifyActiveRowsValidAndDistinct(cache.cacheUniforms(), humidActiveMask, frameSlots);
            finalHumidSlots = frameSlots;
        }
    }
    const std::uint32_t humidActiveCount = static_cast<std::uint32_t>(std::popcount(humidActiveMask));
    progressiveValid &=
        (humidActiveCount == proceduralPbrActiveWorkingSetLimit) && (progressiveShiftBakedTotal == humidActiveCount);
    progressiveValid &= runProgressivePrepareFrame(humidUniforms, inFrameUniforms);
    std::array<std::int32_t, proceduralPbrMatterClassCount> steadyHumidSlots{};
    progressiveValid &= (cache.lastBakedSlotCount() == 0U) && !cache.hasPendingProgressiveBakes() &&
                        verifyActiveRowsValidAndDistinct(inFrameUniforms, humidActiveMask, inFrameSlots) &&
                        verifyActiveRowsValidAndDistinct(cache.cacheUniforms(), humidActiveMask, steadyHumidSlots) &&
                        (inFrameSlots == finalHumidSlots) && (steadyHumidSlots == finalHumidSlots);
    std::printf("[procedural-pbr-cache] progressiveShift active=%u totalBaked=%u frames=%u zeroPopOverlap=1 dryCache=1 "
                "pass=%d\n",
                humidActiveCount, progressiveShiftBakedTotal, expectedProgressiveShiftFrames, progressiveValid ? 1 : 0);
    passed &= progressiveValid;

    // 8. Cycle ALL 28 material inventory rows (0..27) through the 22-slot <= 64 MB LRU cache, verifying zero VRAM
    // overrun, clean LRU eviction (>= 6 evictions), and seamless/valid micro-texture output for new metallic/ore/
    // metamorphic/surficial classes.
    cache.release();
    passed &= cache.initialize(graphicsDevice);
    bool fullInventoryCycleValid = (cache.allocatedGpuBytes() <= proceduralPbrMaximumAllowedGpuBytes);
    std::array<std::uint32_t, proceduralPbrMatterClassCount> inventorySlots{};
    for (std::uint32_t classIndex = 0U; classIndex < proceduralPbrMatterClassCount; ++classIndex) {
        double unusedMilliseconds = 0.0;
        fullInventoryCycleValid &= bakeSingleRecipeAndWait(device, cache, baselineSurfaceMatterRecipes[classIndex],
                                                           inventorySlots[classIndex], unusedMilliseconds);
        fullInventoryCycleValid &= (inventorySlots[classIndex] < proceduralPbrSlotCapacity);
    }
    fullInventoryCycleValid &= (cache.evictionCount() >= (proceduralPbrMatterClassCount - proceduralPbrSlotCapacity)) &&
                               (cache.allocatedGpuBytes() <= proceduralPbrMaximumAllowedGpuBytes);

    // Inspect 6 showcase classes (18 Coal, 20 Hematite, 23 NativeMetalQuartzVein, 24 RiverCobbleGravel,
    // 26 VolcanicTuffScoria, 27 DesiccatedClayCrust) still resident in the LRU tail after cycling 0..27.
    constexpr std::array<std::uint32_t, 6U> newShowcaseClasses{{18U, 20U, 23U, 24U, 26U, 27U}};
    std::array<ProceduralPbrSliceStatistics, 6U> newClassStatistics{};
    for (std::size_t sampleIndex = 0U; sampleIndex < newShowcaseClasses.size(); ++sampleIndex) {
        const std::uint32_t matterClass = newShowcaseClasses[sampleIndex];
        std::vector<std::uint8_t> albedoBytes;
        std::vector<std::uint8_t> normalBytes;
        fullInventoryCycleValid &=
            downloadProceduralPbrTextureSlice(device, cache.albedoHeightArrayTexture(), inventorySlots[matterClass], 0U,
                                              proceduralPbrTileResolution, albedoBytes);
        fullInventoryCycleValid &= downloadProceduralPbrTextureSlice(
            device, cache.normalRoughnessOcclusionArrayTexture(), inventorySlots[matterClass], 0U,
            proceduralPbrTileResolution, normalBytes);
        newClassStatistics[sampleIndex] =
            analyzeProceduralPbrSlicePair(albedoBytes, normalBytes, proceduralPbrTileResolution);
        const double allowedSeam = std::max(newClassStatistics[sampleIndex].interiorStepMeanDelta * 2.5, 0.055);
        fullInventoryCycleValid &= newClassStatistics[sampleIndex].horizontalSeamMeanDelta <= allowedSeam &&
                                   newClassStatistics[sampleIndex].verticalSeamMeanDelta <= allowedSeam &&
                                   newClassStatistics[sampleIndex].normalDispersionRootMeanSquare <= 0.34;
    }
    // Coal (18) must be much darker than NativeMetalQuartzVein (23); RiverCobbleGravel (24), Scoria (26), and
    // DesiccatedClayCrust (27) must be authentically matte and carry crisp height micro-relief.
    fullInventoryCycleValid &=
        newClassStatistics[2U].meanLinearLuminance > newClassStatistics[0U].meanLinearLuminance * 4.0 &&
        newClassStatistics[3U].meanRoughness > newClassStatistics[2U].meanRoughness + 0.35 &&
        newClassStatistics[3U].heightStandardDeviation > 0.06 && newClassStatistics[4U].meanRoughness >= 0.84 &&
        newClassStatistics[5U].meanRoughness >= 0.84 && newClassStatistics[5U].heightStandardDeviation > 0.04;
    std::printf(
        "[procedural-pbr-cache] all28InventoryCycle evictions=%llu vram=%.2fMiB coal=(lum=%.3f,rms=%.3f) "
        "hematiteRms=%.3f nativeMetal=(lum=%.3f,rough=%.3f,rms=%.3f) cobble=(rough=%.3f,heightStd=%.3f,rms=%.3f) "
        "scoria=(rough=%.3f,rms=%.3f) clay=(rough=%.3f,heightStd=%.3f,rms=%.3f) pass=%d\n",
        static_cast<unsigned long long>(cache.evictionCount()),
        static_cast<double>(cache.allocatedGpuBytes()) / (1024.0 * 1024.0), newClassStatistics[0U].meanLinearLuminance,
        newClassStatistics[0U].normalDispersionRootMeanSquare, newClassStatistics[1U].normalDispersionRootMeanSquare,
        newClassStatistics[2U].meanLinearLuminance, newClassStatistics[2U].meanRoughness,
        newClassStatistics[2U].normalDispersionRootMeanSquare, newClassStatistics[3U].meanRoughness,
        newClassStatistics[3U].heightStandardDeviation, newClassStatistics[3U].normalDispersionRootMeanSquare,
        newClassStatistics[4U].meanRoughness, newClassStatistics[4U].normalDispersionRootMeanSquare,
        newClassStatistics[5U].meanRoughness, newClassStatistics[5U].heightStandardDeviation,
        newClassStatistics[5U].normalDispersionRootMeanSquare, fullInventoryCycleValid ? 1 : 0);
    passed &= fullInventoryCycleValid;

    cache.release();
    return passed;
}

} // namespace derivean::application::test
