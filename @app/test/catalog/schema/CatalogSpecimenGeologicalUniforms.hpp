#pragma once

#include "sparse-sdf/schema/GpuColumnContextCell.hpp"
#include "sparse-sdf/schema/GpuGeologicalStackRecipe.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"

#include <cstddef>

namespace derivean::application::catalog {

// Matches Slang CatalogSpecimenGeologicalUniforms (768 bytes, 48 x 16B std140 aligned).
struct alignas(16) CatalogSpecimenGeologicalUniforms {
    render::sparseSdf::SparseSdfGridUniforms grid{};
    render::sparseSdf::GpuColumnContextCell columnContext{};
    render::sparseSdf::GpuGeologicalStackRecipe recipe{};
};

static_assert(sizeof(CatalogSpecimenGeologicalUniforms) == 768U && alignof(CatalogSpecimenGeologicalUniforms) == 16U);
static_assert(offsetof(CatalogSpecimenGeologicalUniforms, columnContext) == 352U);
static_assert(offsetof(CatalogSpecimenGeologicalUniforms, recipe) == 528U);

} // namespace derivean::application::catalog
