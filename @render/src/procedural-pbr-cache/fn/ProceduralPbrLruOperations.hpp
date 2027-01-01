// Cohesive ProceduralPbrTextureCache LRU allocation and uniform packing helpers (274 lines): manages 22-slot
// tiered-protection eviction across 28 matter classes with zero-pop progressive streaming promotion.
#pragma once

#include "procedural-pbr-cache/constant/ProceduralPbrCacheConstants.hpp"
#include "procedural-pbr-cache/fn/QuantizeMaterialSurfaceRecipeKey.hpp"
#include "procedural-pbr-cache/schema/ProceduralPbrCacheState.hpp"
#include "procedural-pbr-cache/schema/ProceduralPbrCacheUniforms.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::render::proceduralPbrCache {

struct ProceduralPbrSlotAllocationResult {
    std::uint32_t slotIndex = proceduralPbrInvalidSlotIndex;
    bool cacheHit = false;
    bool needsBake = false;
    bool evictedExisting = false;
};

inline void resetProceduralPbrCacheState(ProceduralPbrCacheState& state) noexcept {
    state = {};
    state.committedMatterClassSlots.fill(proceduralPbrInvalidSlotIndex);
    state.pendingPromotionSlots.fill(proceduralPbrInvalidSlotIndex);
}

[[nodiscard]] inline bool hasAllCommittedProceduralPbrMatterClasses(
    const ProceduralPbrCacheState& state,
    std::uint32_t activeMatterClassMask = (1U << proceduralPbrMatterClassCount) - 1U) noexcept {
    for (std::uint32_t rowIndex = 0U; rowIndex < proceduralPbrMatterClassCount; ++rowIndex) {
        if ((activeMatterClassMask & (1U << rowIndex)) == 0U) {
            continue;
        }
        const std::uint32_t slotIndex = state.committedMatterClassSlots[rowIndex];
        if (slotIndex >= proceduralPbrSlotCapacity || !state.slots[slotIndex].occupied ||
            !state.slots[slotIndex].bakedOnGpu) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline std::uint32_t findOccupiedProceduralPbrSlot(const ProceduralPbrCacheState& state,
                                                                 const MaterialSurfaceRecipeKey& key) noexcept {
    for (std::uint32_t slotIndex = 0U; slotIndex < proceduralPbrSlotCapacity; ++slotIndex) {
        const ProceduralPbrSlotEntry& entry = state.slots[slotIndex];
        if (entry.occupied && entry.key == key) {
            return slotIndex;
        }
    }
    return proceduralPbrInvalidSlotIndex;
}

// Protection tiers prevent LRU eviction from overwriting any in-flight bake or actively retained matter-class slot:
//   2 = hard protected (in-flight pendingSubmission, pendingPromotionSlots, or retained committed slot with no pending
//       replacement);
//   1 = soft protected (previously committed slot that already has a pending replacement in the current frame);
//   0 = freely evictable LRU candidate.
[[nodiscard]] inline std::uint32_t evaluateProceduralPbrSlotEvictionProtectionTier(
    const ProceduralPbrCacheState& state, std::uint32_t slotIndex,
    std::uint32_t activeMatterClassMask = (1U << proceduralPbrMatterClassCount) - 1U) noexcept {
    if (slotIndex >= proceduralPbrSlotCapacity) {
        return 2U;
    }
    if (state.slots[slotIndex].pendingSubmission) {
        return 2U;
    }
    std::uint32_t protectionTier = 0U;
    for (std::uint32_t rowIndex = 0U; rowIndex < proceduralPbrMatterClassCount; ++rowIndex) {
        if (state.pendingPromotionSlots[rowIndex] == slotIndex) {
            return 2U;
        }
        if ((activeMatterClassMask & (1U << rowIndex)) == 0U) {
            continue;
        }
        if (state.committedMatterClassSlots[rowIndex] == slotIndex) {
            const bool hasPendingReplacement = state.pendingPromotionSlots[rowIndex] < proceduralPbrSlotCapacity;
            protectionTier = std::max(protectionTier, hasPendingReplacement ? 1U : 2U);
        }
    }
    return protectionTier;
}

inline void enqueueProceduralPbrDirtySlot(ProceduralPbrCacheState& state, std::uint32_t slotIndex) noexcept {
    if (slotIndex >= proceduralPbrSlotCapacity) {
        return;
    }
    for (std::uint32_t queueIndex = 0U; queueIndex < state.dirtySlotCount; ++queueIndex) {
        if (state.dirtySlotQueue[queueIndex] == slotIndex) {
            return;
        }
    }
    if (state.dirtySlotCount < proceduralPbrSlotCapacity) {
        state.dirtySlotQueue[state.dirtySlotCount++] = slotIndex;
    }
}

[[nodiscard]] inline ProceduralPbrSlotAllocationResult touchOrAllocateProceduralPbrSlot(
    ProceduralPbrCacheState& state, const MaterialSurfaceRecipe& rawRecipe,
    std::uint32_t activeMatterClassMask = (1U << proceduralPbrMatterClassCount) - 1U) noexcept {
    const MaterialSurfaceRecipe recipe = sanitizeMaterialSurfaceRecipe(rawRecipe);
    const MaterialSurfaceRecipeKey key = quantizeMaterialSurfaceRecipeKey(recipe);
    ++state.accessSequence;

    const std::uint32_t existingSlot = findOccupiedProceduralPbrSlot(state, key);
    if (existingSlot < proceduralPbrSlotCapacity) {
        ProceduralPbrSlotEntry& entry = state.slots[existingSlot];
        entry.lastUsedSequence = state.accessSequence;
        ++state.cacheHitCount;
        if (!entry.bakedOnGpu && !entry.pendingSubmission) {
            enqueueProceduralPbrDirtySlot(state, existingSlot);
        }
        return ProceduralPbrSlotAllocationResult{
            .slotIndex = existingSlot,
            .cacheHit = true,
            .needsBake = !entry.bakedOnGpu && !entry.pendingSubmission,
            .evictedExisting = false,
        };
    }

    ++state.cacheMissCount;
    std::uint32_t chosenSlot = proceduralPbrInvalidSlotIndex;
    for (std::uint32_t slotIndex = 0U; slotIndex < proceduralPbrSlotCapacity; ++slotIndex) {
        if (!state.slots[slotIndex].occupied) {
            chosenSlot = slotIndex;
            break;
        }
    }

    bool evictedExisting = false;
    if (chosenSlot == proceduralPbrInvalidSlotIndex) {
        evictedExisting = true;
        std::uint32_t lowestProtectionTier = 3U;
        std::uint64_t oldestSequence = ~0ULL;
        for (std::uint32_t slotIndex = 0U; slotIndex < proceduralPbrSlotCapacity; ++slotIndex) {
            const std::uint32_t protectionTier =
                evaluateProceduralPbrSlotEvictionProtectionTier(state, slotIndex, activeMatterClassMask);
            const std::uint64_t candidateSequence = state.slots[slotIndex].lastUsedSequence;
            if (protectionTier < lowestProtectionTier ||
                (protectionTier == lowestProtectionTier && candidateSequence < oldestSequence)) {
                lowestProtectionTier = protectionTier;
                oldestSequence = candidateSequence;
                chosenSlot = slotIndex;
            }
        }
        for (std::uint32_t rowIndex = 0U; rowIndex < proceduralPbrMatterClassCount; ++rowIndex) {
            if (state.committedMatterClassSlots[rowIndex] == chosenSlot) {
                state.committedMatterClassSlots[rowIndex] = proceduralPbrInvalidSlotIndex;
            }
        }
        ++state.evictionCount;
    }

    ProceduralPbrSlotEntry& targetSlot = state.slots[chosenSlot];
    targetSlot.key = key;
    targetSlot.recipe = recipe;
    targetSlot.lastUsedSequence = state.accessSequence;
    ++targetSlot.generation;
    targetSlot.occupied = true;
    targetSlot.bakedOnGpu = false;
    targetSlot.pendingSubmission = false;
    enqueueProceduralPbrDirtySlot(state, chosenSlot);
    return ProceduralPbrSlotAllocationResult{
        .slotIndex = chosenSlot,
        .cacheHit = false,
        .needsBake = true,
        .evictedExisting = evictedExisting,
    };
}

inline void finalizeProceduralPbrPendingSubmissions(ProceduralPbrCacheState& state, bool wasSubmitted) noexcept {
    for (std::uint32_t slotIndex = 0U; slotIndex < proceduralPbrSlotCapacity; ++slotIndex) {
        ProceduralPbrSlotEntry& entry = state.slots[slotIndex];
        if (!entry.pendingSubmission) {
            continue;
        }
        if (wasSubmitted) {
            entry.bakedOnGpu = true;
            ++state.totalBakeCount;
        }
        entry.pendingSubmission = false;
    }
    if (wasSubmitted) {
        for (std::uint32_t rowIndex = 0U; rowIndex < proceduralPbrMatterClassCount; ++rowIndex) {
            const std::uint32_t pendingSlot = state.pendingPromotionSlots[rowIndex];
            if (pendingSlot < proceduralPbrSlotCapacity && state.slots[pendingSlot].occupied &&
                state.slots[pendingSlot].bakedOnGpu) {
                state.committedMatterClassSlots[rowIndex] = pendingSlot;
                state.committedMatterClassRecipes[rowIndex] = state.pendingPromotionRecipes[rowIndex];
            }
        }
    } else {
        state.dirtySlotCount = 0U;
    }
    state.pendingPromotionSlots.fill(proceduralPbrInvalidSlotIndex);
}

[[nodiscard]] inline ProceduralPbrCacheUniforms buildProceduralPbrCacheUniforms(
    const ProceduralPbrCacheState& state) noexcept {
    ProceduralPbrCacheUniforms uniforms{};
    uniforms.cacheStatusAndCounts = {0U, proceduralPbrSlotCapacity, proceduralPbrTileResolution,
                                     proceduralPbrMipLevelCount};
    uniforms.regionalMoistureAndReserved = {0.0f, 0.0f, 0.0f, 0.0f};

    const auto isSlotReadyForShading = [&](std::uint32_t slotIndex) noexcept {
        return slotIndex < proceduralPbrSlotCapacity && state.slots[slotIndex].occupied &&
               (state.slots[slotIndex].bakedOnGpu || state.slots[slotIndex].pendingSubmission);
    };

    std::uint32_t bakedMatterClassCount = 0U;
    for (std::uint32_t rowIndex = 0U; rowIndex < proceduralPbrUniformRowCapacity; ++rowIndex) {
        if (rowIndex >= proceduralPbrMatterClassCount) {
            uniforms.matterClassSlotAndScale[rowIndex] = {-1.0f, 0.25f, 0.25f, 0.36f};
            uniforms.matterClassOpticalModulation[rowIndex] = {0.14f, 0.18f, 0.0f, 0.0f};
            uniforms.matterClassMineralogyReferenceTint[rowIndex] = {0.25f, 0.25f, 0.25f, 0.84f};
            uniforms.matterClassSamplingControls[rowIndex] = {0.0f, 1.5f, 0.78f, 0.85f};
            continue;
        }
        const std::uint32_t pendingSlot = state.pendingPromotionSlots[rowIndex];
        const std::uint32_t committedSlot = state.committedMatterClassSlots[rowIndex];
        const bool pendingReady = isSlotReadyForShading(pendingSlot);
        const bool committedReady = isSlotReadyForShading(committedSlot);
        const std::uint32_t boundSlot =
            pendingReady ? pendingSlot : (committedReady ? committedSlot : proceduralPbrInvalidSlotIndex);
        const bool slotReady = boundSlot < proceduralPbrSlotCapacity;
        const MaterialSurfaceRecipe& recipe =
            slotReady ? state.slots[boundSlot].recipe : state.committedMatterClassRecipes[rowIndex];
        if (slotReady) {
            ++bakedMatterClassCount;
        }
        const float inverseTileSpan = 1.0f / std::max(recipe.tileWorldSpanMeters, 0.5f);
        const float beddingOrientationStrength = std::clamp(recipe.beddingFrequencyPerMeter * 0.55f, 0.0f, 1.0f);
        const float grainFineness = std::clamp(1.0f - (recipe.grainSizeMeters - 0.008f) / 0.11f, 0.0f, 1.0f);
        const float macroFeatureRetention = std::max(recipe.clastPackingStrength, recipe.polygonalShrinkageStrength);
        const float fineDetailFrequencyScale =
            std::clamp(1.0f + (0.36f * grainFineness + 0.18f * recipe.crystallineMosaicStrength) *
                                  (1.0f - 0.75f * macroFeatureRetention) * (1.0f - 0.55f * beddingOrientationStrength),
                       1.0f, 1.48f);
        const float horizontalReliefRetention =
            std::clamp(0.80f - 0.34f * beddingOrientationStrength + 0.16f * macroFeatureRetention, 0.44f, 0.96f);
        const float stochasticBlendContrast =
            std::clamp(0.78f + 0.18f * std::max(macroFeatureRetention, recipe.crystallineMosaicStrength), 0.75f, 0.98f);
        uniforms.matterClassSlotAndScale[rowIndex] = {
            slotReady ? static_cast<float>(boundSlot) : -1.0f,
            inverseTileSpan,
            recipe.porosity,
            recipe.reliefAmplitude,
        };
        uniforms.matterClassOpticalModulation[rowIndex] = {
            recipe.albedoContrastAmplitude,
            recipe.heightBlendContrast,
            recipe.organicLitterFraction,
            recipe.crystalSparkleStrength,
        };
        uniforms.matterClassMineralogyReferenceTint[rowIndex] = {
            recipe.mineralogyTint.r,
            recipe.mineralogyTint.g,
            recipe.mineralogyTint.b,
            recipe.surfaceRoughnessBase,
        };
        uniforms.matterClassSamplingControls[rowIndex] = {
            beddingOrientationStrength,
            fineDetailFrequencyScale,
            horizontalReliefRetention,
            stochasticBlendContrast,
        };
    }

    uniforms.cacheStatusAndCounts.x = bakedMatterClassCount > 0U ? 1U : 0U;
    return uniforms;
}

} // namespace derivean::render::proceduralPbrCache
