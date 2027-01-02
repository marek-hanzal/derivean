#pragma once

#include "fluid-continuum/constant/FluidContinuumConstants.hpp"
#include "fluid-continuum/schema/FluidMaterialPropertyRow.hpp"

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::engine::fluidContinuum {

// Fixed-capacity GPU-uploadable catalog of data-driven continuum fluid material rows (std140 layout).
struct alignas(16) FluidMaterialCatalog {
    std::array<FluidMaterialPropertyRow, maximumFluidMaterialRowCount> rows{};
    glm::uvec4 activeRowCountAndReserved{0U, 0U, 0U, 0U};
};

static_assert(sizeof(FluidMaterialCatalog) == (maximumFluidMaterialRowCount * 80U + 16U));
static_assert(alignof(FluidMaterialCatalog) == 16U);

} // namespace derivean::engine::fluidContinuum
