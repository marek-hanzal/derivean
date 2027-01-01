#pragma once

#include "sparse-sdf/schema/GpuColumnContextCell.hpp"
#include "sparse-sdf/schema/GpuGeologicalStackRecipe.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"

#include <cstddef>

namespace derivean::catalog {

// Matches Slang CatalogSpecimenGeologicalUniforms (800 bytes, 50 x 16B std140 aligned).
struct alignas(16) CatalogSpecimenGeologicalUniforms {
    terrain::sparseSdf::SparseSdfGridUniforms grid{};
    terrain::sparseSdf::GpuColumnContextCell columnContext{};
    terrain::sparseSdf::GpuGeologicalStackRecipe recipe{};
};

static_assert(sizeof(CatalogSpecimenGeologicalUniforms) == 800U && alignof(CatalogSpecimenGeologicalUniforms) == 16U);
static_assert(offsetof(CatalogSpecimenGeologicalUniforms, columnContext) == 384U);
static_assert(offsetof(CatalogSpecimenGeologicalUniforms, recipe) == 560U);

} // namespace derivean::catalog
