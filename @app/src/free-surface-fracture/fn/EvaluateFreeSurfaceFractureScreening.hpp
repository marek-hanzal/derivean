#pragma once

#include "free-surface-fracture/schema/FreeSurfaceFractureScreening.hpp"

#include <optional>
#include <span>

namespace derivean::application {

// Each interior stress sample belongs to the correspondingly indexed cell after the west end cell.
[[nodiscard]] std::optional<FreeSurfaceFractureScreening> evaluateFreeSurfaceFractureScreening(
    std::span<const double> upperStressPascals, std::span<const double> skinThicknessesMeters, double cellLengthMeters) noexcept;

} // namespace derivean::application
