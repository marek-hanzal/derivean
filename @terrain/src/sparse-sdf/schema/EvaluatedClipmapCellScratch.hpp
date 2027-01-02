#pragma once

#include "sparse-sdf/schema/GpuColumnContextCell.hpp"
#include "sparse-sdf/schema/GpuGeologicalStackRecipe.hpp"

#include <cstdint>

namespace derivean::terrain::sparseSdf {

struct EvaluatedClipmapCellScratch {
    GpuColumnContextCell cell{};
    GpuGeologicalStackRecipe packedRecipe{};
    std::uint64_t recipeHash = 0U;
    float upwardMarginMeters = 2.0f;
    float downwardMarginMeters = 2.0f;
    std::int32_t cachedStratigraphyColumnIndex = -1;
    std::int32_t fallbackStratigraphyIndex = -1;
    bool skipRecipeAndStratigraphy = false;
    bool hasActiveRecipe = false;
};

} // namespace derivean::terrain::sparseSdf
