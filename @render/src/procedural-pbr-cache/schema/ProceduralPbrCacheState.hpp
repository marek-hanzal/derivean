#pragma once

#include "procedural-pbr-cache/constant/ProceduralPbrCacheConstants.hpp"
#include "procedural-pbr-cache/schema/MaterialSurfaceRecipe.hpp"
#include "procedural-pbr-cache/schema/MaterialSurfaceRecipeKey.hpp"

#include <array>
#include <cstdint>

namespace derivean::render::proceduralPbrCache {

struct ProceduralPbrSlotEntry {
    MaterialSurfaceRecipeKey key{};
    MaterialSurfaceRecipe recipe{};
    std::uint64_t lastUsedSequence = 0U;
    std::uint32_t generation = 0U;
    bool occupied = false;
    bool bakedOnGpu = false;
    bool pendingSubmission = false;
};

struct ProceduralPbrCacheState {
    std::array<ProceduralPbrSlotEntry, proceduralPbrSlotCapacity> slots{};
    std::array<std::uint32_t, proceduralPbrMatterClassCount> committedMatterClassSlots{};
    std::array<MaterialSurfaceRecipe, proceduralPbrMatterClassCount> committedMatterClassRecipes{};
    std::array<std::uint32_t, proceduralPbrMatterClassCount> pendingPromotionSlots{};
    std::array<MaterialSurfaceRecipe, proceduralPbrMatterClassCount> pendingPromotionRecipes{};
    std::array<std::uint32_t, proceduralPbrSlotCapacity> dirtySlotQueue{};
    std::uint32_t dirtySlotCount = 0U;
    std::uint32_t pendingProgressiveRowCount = 0U;
    std::uint64_t accessSequence = 0U;
    std::uint64_t cacheHitCount = 0U;
    std::uint64_t cacheMissCount = 0U;
    std::uint64_t evictionCount = 0U;
    std::uint64_t totalBakeCount = 0U;
};

} // namespace derivean::render::proceduralPbrCache
