#pragma once

#include "granular-surface-fixture/schema/AxialCell.hpp"

namespace derivean::simulation::granularSurfaceLab {

[[nodiscard]] constexpr double axialCellEastMeters(AxialCell cell, double spacingMeters) noexcept {
    return spacingMeters * (cell.column + 0.5 * cell.row);
}

} // namespace derivean::simulation::granularSurfaceLab
