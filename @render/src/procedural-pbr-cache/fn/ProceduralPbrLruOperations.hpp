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
    state.activeMatterClassSlots.fill(proceduralPbrInvalidSlotIndex);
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
    ProceduralPbrCacheState& state, const MaterialSurfaceRecipe& rawRecipe) noexcept {
    const MaterialSurfaceRecipe recipe = sanitizeMaterialSurfaceRecipe(rawRecipe);
    const MaterialSurfaceRecipeKey key = quantizeMaterialSurfaceRecipeKey(recipe);
    ++state.accessSequence;

    for (std::uint32_t slotIndex = 0U; slotIndex < proceduralPbrSlotCapacity; ++slotIndex) {
        ProceduralPbrSlotEntry& entry = state.slots[slotIndex];
        if (entry.occupied && entry.key == key) {
            entry.lastUsedSequence = state.accessSequence;
            ++state.cacheHitCount;
            if (!entry.bakedOnGpu) {
                enqueueProceduralPbrDirtySlot(state, slotIndex);
            }
            return ProceduralPbrSlotAllocationResult{
                .slotIndex = slotIndex,
                .cacheHit = true,
                .needsBake = !entry.bakedOnGpu,
                .evictedExisting = false,
            };
        }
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
        chosenSlot = 0U;
        std::uint64_t oldestSequence = state.slots[0U].lastUsedSequence;
        for (std::uint32_t slotIndex = 1U; slotIndex < proceduralPbrSlotCapacity; ++slotIndex) {
            if (state.slots[slotIndex].lastUsedSequence < oldestSequence) {
                oldestSequence = state.slots[slotIndex].lastUsedSequence;
                chosenSlot = slotIndex;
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
        } else {
            enqueueProceduralPbrDirtySlot(state, slotIndex);
        }
        entry.pendingSubmission = false;
    }
}

[[nodiscard]] inline ProceduralPbrCacheUniforms buildProceduralPbrCacheUniforms(
    const ProceduralPbrCacheState& state) noexcept {
    ProceduralPbrCacheUniforms uniforms{};
    uniforms.cacheStatusAndCounts = {0U, proceduralPbrSlotCapacity, proceduralPbrTileResolution,
                                     proceduralPbrMipLevelCount};

    std::uint32_t bakedMatterClassCount = 0U;
    for (std::uint32_t rowIndex = 0U; rowIndex < proceduralPbrUniformRowCapacity; ++rowIndex) {
        if (rowIndex >= proceduralPbrMatterClassCount) {
            uniforms.matterClassSlotAndScale[rowIndex] = {-1.0f, 0.25f, 0.25f, 0.50f};
            uniforms.matterClassOpticalModulation[rowIndex] = {0.14f, 0.18f, 0.0f, 0.0f};
            uniforms.matterClassMineralogyReferenceTint[rowIndex] = {0.25f, 0.25f, 0.25f, 0.0f};
            continue;
        }
        const std::uint32_t slotIndex = state.activeMatterClassSlots[rowIndex];
        const bool slotReady = slotIndex < proceduralPbrSlotCapacity && state.slots[slotIndex].occupied &&
                               (state.slots[slotIndex].bakedOnGpu || state.slots[slotIndex].pendingSubmission);
        const MaterialSurfaceRecipe& recipe =
            slotReady ? state.slots[slotIndex].recipe : state.activeMatterClassRecipes[rowIndex];
        if (slotReady) {
            ++bakedMatterClassCount;
        }
        const float inverseTileSpan = 1.0f / std::max(recipe.tileWorldSpanMeters, 0.5f);
        uniforms.matterClassSlotAndScale[rowIndex] = {
            slotReady ? static_cast<float>(slotIndex) : -1.0f,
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
        if (rowIndex == 0U) {
            uniforms.regionalMoistureAndReserved = {recipe.moistureFraction, 0.0f, 0.0f, 0.0f};
        }
    }

    uniforms.cacheStatusAndCounts.x = bakedMatterClassCount > 0U ? 1U : 0U;
    return uniforms;
}

} // namespace derivean::render::proceduralPbrCache
