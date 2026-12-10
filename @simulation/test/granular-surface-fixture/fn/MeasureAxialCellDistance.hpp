#pragma once

#include "granular-surface-fixture/schema/AxialCell.hpp"

#include <algorithm>
#include <cstdlib>

namespace derivean::simulation::granularSurfaceLab {

[[nodiscard]] inline int axialCellDistance(AxialCell first, AxialCell second) noexcept {
    const int columnDifference = first.column - second.column;
    const int rowDifference = first.row - second.row;
    return std::max({std::abs(columnDifference), std::abs(rowDifference), std::abs(columnDifference + rowDifference)});
}

} // namespace derivean::simulation::granularSurfaceLab
