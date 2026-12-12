#pragma once

#include "magma/schema/MantleLayer.hpp"

#include <span>

namespace derivean::simulation::magma {

[[nodiscard]] inline std::span<const MaterialPortion> materialPortions(const MantleLayer& layer,
                                                                       std::size_t cellIndex) noexcept {
    const auto& cell = layer.cells[cellIndex];
    return std::span<const MaterialPortion>(layer.portions).subspan(cell.firstPortion, cell.portionCount);
}

} // namespace derivean::simulation::magma
