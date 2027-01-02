#pragma once

#include "sparse-sdf/schema/GpuColumnContextCell.hpp"

#include <cstdint>

namespace derivean::terrain::sparseSdf {

// Hot per-dirty-cell scratch payload (224 bytes; down from 464 bytes) traversed sequentially during clipmap cell
// commit and envelope updates. Cold 240-byte GpuGeologicalStackRecipe payloads live in a parallel vector touched
// strictly for subaerial Band A cells with active recipes.
struct EvaluatedClipmapCellHotScratch {
    GpuColumnContextCell cell{};
    std::uint64_t recipeHash = 0U;
    float upwardMarginMeters = 2.0f;
    float downwardMarginMeters = 2.0f;
    std::int32_t cachedStratigraphyColumnIndex = -1;
    std::int32_t fallbackStratigraphyIndex = -1;
    bool skipRecipeAndStratigraphy = false;
    bool hasActiveRecipe = false;
};

static_assert(sizeof(EvaluatedClipmapCellHotScratch) == 224U);

} // namespace derivean::terrain::sparseSdf
